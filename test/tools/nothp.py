#!/usr/bin/env python3
"""nothp.py CMD [ARGS...] | nothp.py --check | nothp.py --selftest: runs CMD with transparent huge pages off for it and every process it starts
(prctl PR_SET_THP_DISABLE, kept across fork and exec), after reading the setting back: prctl PR_GET_THP_DISABLE must
return 1 and /proc/self/status must say "THP_enabled: 0". Exit 77 (cannot measure here) when the call or the status line
does not exist (not Linux, or a kernel before 5.0); exit 1 when the call exists but the setting did not take. --check
prints the read-back and exits 0 when it took; --selftest runs the checks on simulated answers of the kernel (each
failure above, and success) and exits 0 when each gives its exit code. Used by test/run_memory_gate.sh: with huge pages a process's resident
set depends on whether the kernel had a free 2 MiB page at each fault, which no model of the arrays can know."""
import ctypes, ctypes.util, errno, os, sys

PR_SET_THP_DISABLE, PR_GET_THP_DISABLE = 41, 42
CANNOT, FAILED = 77, 1


def thp_line(text):
    """the THP_enabled line of a /proc/<pid>/status text, or None"""
    for line in text.splitlines():
        if line.startswith("THP_enabled:"):
            return " ".join(line.split())
    return None


def disable(prctl, status_text):
    """(exit code, message): set the flag through prctl(option, arg2..arg5), read it back, check the status text"""
    if prctl(PR_SET_THP_DISABLE, 1, 0, 0, 0) != 0:
        e = ctypes.get_errno()
        if e in (errno.EINVAL, errno.ENOSYS):
            return CANNOT, "nothp.py: cannot measure here: prctl(PR_SET_THP_DISABLE) unknown (errno %d)" % e
        return FAILED, "nothp.py: prctl(PR_SET_THP_DISABLE) failed (errno %d)" % e
    got = prctl(PR_GET_THP_DISABLE, 0, 0, 0, 0)
    if got != 1:
        return FAILED, "nothp.py: huge pages not off: prctl(PR_GET_THP_DISABLE) = %d after setting it" % got
    line = thp_line(status_text())
    if line is None:
        return CANNOT, "nothp.py: cannot measure here: no THP_enabled line in /proc/self/status"
    if line != "THP_enabled: 0":
        return FAILED, "nothp.py: huge pages not off: /proc/self/status says '%s'" % line
    return 0, "huge pages off: prctl(PR_GET_THP_DISABLE) = %d, %s" % (got, line)


def selftest():
    """the checks of disable() on simulated kernel answers: 0 when every case gives its exit code"""
    def fake(set_ret, get_ret, err=0):
        def prctl(option, *args):
            if option == PR_SET_THP_DISABLE:
                ctypes.set_errno(err)
                return set_ret
            return get_ret
        return prctl
    off, on, none = "THP_enabled:\t0\n", "THP_enabled:\t1\n", "Name:\tx\n"
    cases = [("the setting took", fake(0, 1), off, 0),
             ("prctl option unknown", fake(-1, 0, errno.EINVAL), off, CANNOT),
             ("prctl refused", fake(-1, 0, errno.EPERM), off, FAILED),
             ("read back 0", fake(0, 0), off, FAILED),
             ("status says 1", fake(0, 1), on, FAILED),
             ("no status line", fake(0, 1), none, CANNOT)]
    bad = 0
    for name, prctl, text, want in cases:
        code, msg = disable(prctl, lambda: text)
        bad += code != want
        print("  %-22s exit %2d (expected %2d)  %s" % (name, code, want, msg))
    return 1 if bad else 0


def main(argv):
    if len(argv) < 2:
        sys.stderr.write("usage: nothp.py CMD [ARGS...] | nothp.py --check | nothp.py --selftest\n"); return FAILED
    if argv[1] == "--selftest":
        return selftest()
    if not sys.platform.startswith("linux"):
        sys.stderr.write("nothp.py: cannot measure here: not Linux\n"); return CANNOT
    libc = ctypes.CDLL(ctypes.util.find_library("c") or None, use_errno=True)
    libc.prctl.argtypes = [ctypes.c_int, ctypes.c_ulong, ctypes.c_ulong, ctypes.c_ulong, ctypes.c_ulong]
    def status():
        with open("/proc/self/status") as f:
            return f.read()
    code, msg = disable(libc.prctl, status)
    if code != 0:
        sys.stderr.write(msg + "\n"); return code
    if argv[1] == "--check":
        print(msg); return 0
    os.execvp(argv[1], argv[1:])


if __name__ == "__main__":
    sys.exit(main(sys.argv))
