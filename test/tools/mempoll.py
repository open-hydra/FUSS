#!/usr/bin/env python3
"""mempoll.py OUT HWMFILE CMD [ARGS...]: run CMD (the /usr/bin/time line of test/tools/memwrap.sh, which writes the
rank's peak resident set at exit into HWMFILE) and poll /proc/<pid>/status of the process CMD starts (the rank) about
four hundred times per second until it ends, reading VmHWM, VmRSS and RssShmem in one read each time. OUT gets one
line of key=value fields, sizes in KiB:

  lo, hi    the rank's PRIVATE resident peak (resident minus shared-memory pages, at one instant) lies in [lo, hi];
  width     hi - lo;
  shm       RssShmem at the last poll before it first fell (the MPI transport's shared pages, reported beside the
            private peak);
  fell      1 when RssShmem fell between two readings (a transport that unmaps its pages before the exit);
  fell_exit 1 when that fall was first seen by the exit reading (it then closes the last interval as any reading
            does), 0 when a poll before it saw it: the polls after a fall bound no peak, and the caller cannot judge
            the run;
  tail      how far VmHWM rose after that fall (with hwm_exit): above zero, the rank touched memory after the fall;
  polls, gap_ms   the number of polls and the longest interval between two of them;
  exit      1 when the rank was also read at its exit, before its memory went (a ptrace exit stop: PTRACE_SEIZE with
            PTRACE_O_TRACEEXIT, then detached), else 0;
  traced    1 when PTRACE_SEIZE took the rank, 0 where tracing it was refused: exit=0 with traced=1 is a traced
            rank whose exit stop was missed (its end seen by waitpid without that stop);
  hwm_exit  HWMFILE's value (ru_maxrss of the rank);
  thp       the THP_enabled value of the rank's first poll ("-" where the kernel has no such line);
  mmap, trim      MALLOC_MMAP_THRESHOLD_ and MALLOC_TRIM_THRESHOLD_ in the rank's environment ("-" when unset).

The bracket. Between two polls t_k < t_k+1 the resident set never exceeds VmHWM(t_k+1) and, until the shared part
first falls, the shared part never falls below RssShmem(t_k); so up to that fall the private peak is at most the
largest VmHWM(t_k+1) - RssShmem(t_k), the first interval opened with no shared pages, the last one closed by the
reading that sees the fall (or by hwm_exit when none does). After a fall the polls no longer bound the private set
(the shared pages it lost leave room under VmHWM): a fall seen before the exit reading makes the run one the caller
cannot judge (fell_exit = 0); tail and the polled lo still report a rise after it. Where VmHWM rose between two
polls before the fall, the resident set was VmHWM(t_k+1) at an instant of that interval, when the shared part was at
most RssShmem(t_k+1): the private peak is at least VmHWM(t_k+1) - RssShmem(t_k+1); and it is at least VmRSS -
RssShmem at every poll. A peak between two polls is thus caught by hi in any case and by lo up to the shared pages
mapped in that interval. The exit stop closes the last interval with a reading of its own: a peak in the run's last
milliseconds (its last output) is then placed as well as any other. CMD's exit status is the script's."""
import ctypes, os, re, signal, subprocess, sys, time

PERIOD = 0.0025        # s between polls (each poll a pread of the status file, ~0.1 ms)
FIELDS = re.compile(rb"^(VmHWM|VmRSS|RssShmem|THP_enabled):\s+(\d+)", re.M)
PTRACE_CONT, PTRACE_DETACH, PTRACE_SEIZE = 7, 17, 0x4206
TRACE_OPTIONS = 0x10 | 0x40           # PTRACE_O_TRACEEXEC (an exec stops, not a SIGTRAP) | PTRACE_O_TRACEEXIT
EVENT_EXIT, WALL = 6, 0x40000000
_libc = ctypes.CDLL(None, use_errno=True)
_libc.ptrace.restype = ctypes.c_long
_libc.ptrace.argtypes = [ctypes.c_long, ctypes.c_long, ctypes.c_void_p, ctypes.c_void_p]


def ptrace(request, pid, data=0):
    return _libc.ptrace(request, pid, None, ctypes.c_void_p(data))


def child_of(ppid):
    """The pid of a process whose parent is ppid, or None (the kernel's children lists are not always built in)."""
    for name in os.listdir("/proc"):
        if not name.isdigit():
            continue
        try:
            with open("/proc/%s/stat" % name, "rb") as fh:
                st = fh.read()
        except OSError:
            continue
        if int(st[st.rindex(b")") + 2:].split()[1]) == ppid:
            return int(name)
    return None


def env_of(pid):
    try:
        with open("/proc/%d/environ" % pid, "rb") as fh:
            env = dict(e.split(b"=", 1) for e in fh.read().split(b"\0") if b"=" in e)
    except OSError:
        return "-", "-"
    return tuple(env.get(k, b"-").decode() for k in (b"MALLOC_MMAP_THRESHOLD_", b"MALLOC_TRIM_THRESHOLD_"))


def main(argv):
    if len(argv) < 4:
        sys.stderr.write(__doc__)
        return 2
    out, hwmfile, cmd = argv[1], argv[2], argv[3:]
    proc = subprocess.Popen(cmd, close_fds=False)   # the descriptors the rank inherits (Intel MPI's PMI_FD) reach it
    rank = None

    def stop(signum, frame):
        for p in (rank, proc.pid):
            if p:
                try:
                    os.kill(p, signum)
                except OSError:
                    pass
    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)

    while rank is None and proc.poll() is None:
        rank = child_of(proc.pid)
        if rank is None:
            time.sleep(0.0005)
    polls, gap, last_t = 0, 0.0, None
    lo = hi = 0
    prev_hwm, prev_shm, fell, fell_exit, fall_hwm, tail, thp = None, 0, 0, 0, 0, 0, "-"
    mm = ("-", "-")
    traced = seized = at_exit = 0
    if rank is not None:
        try:
            fd = os.open("/proc/%d/status" % rank, os.O_RDONLY)
        except OSError:
            fd = None
        mm = env_of(rank)
        traced = seized = int(fd is not None and ptrace(PTRACE_SEIZE, rank, TRACE_OPTIONS) == 0)
        while fd is not None:
            if traced:                      # the rank's stops: its exit is read below, the others resumed at once
                try:
                    pid, st = os.waitpid(rank, os.WNOHANG | WALL)
                except ChildProcessError:
                    pid, st, traced = 0, 0, 0
                if pid == rank and os.WIFSTOPPED(st):
                    if st >> 16 == EVENT_EXIT:
                        at_exit = 1
                    elif st >> 16:
                        ptrace(PTRACE_CONT, rank)
                    else:
                        ptrace(PTRACE_CONT, rank, os.WSTOPSIG(st))   # a signal for the rank: delivered
                elif pid == rank:
                    traced = 0
            try:
                txt = os.pread(fd, 16384, 0)
            except OSError:
                break
            now = time.monotonic()
            v = dict((k.decode(), int(n)) for k, n in FIELDS.findall(txt))
            if "VmHWM" not in v:            # a zombie: its memory is gone
                break
            hwm, rss, shm = v["VmHWM"], v["VmRSS"], v.get("RssShmem", 0)
            if polls == 0:
                thp = str(v.get("THP_enabled", "-"))
            if last_t is not None:
                gap = max(gap, now - last_t)
            last_t = now
            polls += 1
            if fell:
                tail = max(tail, hwm - fall_hwm)
            elif shm < prev_shm:
                fell, fell_exit, fall_hwm = 1, at_exit, hwm     # at_exit: this is the exit reading
                hi = max(hi, hwm - prev_shm)
            else:
                hi = max(hi, hwm - prev_shm)
                if prev_hwm is not None and hwm > prev_hwm:
                    lo = max(lo, hwm - shm)
                prev_shm = shm
            lo = max(lo, rss - shm)
            prev_hwm = hwm
            if at_exit:                     # its memory read at the exit: let it go
                ptrace(PTRACE_DETACH, rank)
                break
            time.sleep(PERIOD)
        if fd is not None:
            os.close(fd)
    rc = proc.wait()
    hwm_exit = -1
    try:
        with open(hwmfile) as fh:
            nums = [ln.split()[0] for ln in fh.read().splitlines() if ln.strip() and ln.split()[0].isdigit()]
        hwm_exit = int(nums[-1])
    except (OSError, IndexError, ValueError):
        pass
    if hwm_exit >= 0:
        if fell:
            tail = max(tail, hwm_exit - fall_hwm)
        else:
            hi = max(hi, hwm_exit - prev_shm)
    with open(out, "w") as fh:
        fh.write("lo=%d hi=%d width=%d shm=%d fell=%d fell_exit=%d tail=%d polls=%d gap_ms=%.1f exit=%d traced=%d "
                 "hwm_exit=%d thp=%s mmap=%s trim=%s\n" % (lo, hi, hi - lo, prev_shm, fell, fell_exit, tail, polls,
                                                           1000.0 * gap, at_exit, seized, hwm_exit, thp, mm[0], mm[1]))
    return rc if rc >= 0 else 128 - rc


if __name__ == "__main__":
    sys.exit(main(sys.argv))
