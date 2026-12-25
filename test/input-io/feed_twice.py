#!/usr/bin/env python3
"""feed_twice.py <pipe> <pid> <first file> <second file>

Serve a named pipe to a process that opens it twice and reads it to its end each time: the first file to its first
reading, the second file to the second one. FUSS reads INPUT/bc.txt so (it counts the records, then stores them): a
test that needs the file to change between the two readings puts a pipe in its place and runs this script beside the
solver, whose process number it is given.

How the two readings are told apart, without a race:
  1. the pipe is opened for writing once the process has it open for reading (a pipe without a reader refuses);
  2. the first file, which must be longer than the pipe's buffer, is written whole: the write can end only after the
     process has read all of it but at most one buffer, so its first open is complete; then the pipe is closed, and
     the process meets the end of the file;
  3. the script waits until no file descriptor of the process (/proc/<pid>/fd) names the pipe: the first reading is
     closed. The process cannot have gone further than waiting in its second open, which needs a writer;
  4. the pipe is opened for writing again (the second open of the process) and the second file is written.
A reader that stops before the end of a file (FUSS on an error) closes the pipe: the write ends there.

Exit status 0 when both files were served; otherwise a message and 1 (the process ended, or 60 s passed, before one
of its two readings). Linux only (/proc).
"""
import errno
import fcntl
import os
import sys
import time

DEADLINE = 60.0     # seconds for the whole exchange
F_GETPIPE_SZ = getattr(fcntl, 'F_GETPIPE_SZ', 1032)


def alive(pid):
    return os.path.isdir('/proc/%d' % pid)


def holds(pid, path):
    """Whether a file descriptor of the process names the pipe."""
    d = '/proc/%d/fd' % pid
    try:
        names = os.listdir(d)
    except OSError:
        return False
    for n in names:
        try:
            if os.readlink(os.path.join(d, n)) == path:
                return True
        except OSError:
            pass
    return False


def open_for_reader(path, pid, t_end, which):
    """The pipe, opened for writing once a reader has it open; its writes block."""
    while True:
        try:
            fd = os.open(path, os.O_WRONLY | os.O_NONBLOCK)
            break
        except OSError as e:
            if e.errno != errno.ENXIO:
                raise
        if not alive(pid):
            sys.exit('feed_twice: the process ended before its %s reading of %s' % (which, path))
        if time.monotonic() > t_end:
            sys.exit('feed_twice: no %s reading of %s within %g s' % (which, path, DEADLINE))
        time.sleep(0.002)
    fcntl.fcntl(fd, fcntl.F_SETFL, fcntl.fcntl(fd, fcntl.F_GETFL) & ~os.O_NONBLOCK)
    return fd


def write_all(fd, data):
    """Write the data; False if the reader closed the pipe before the end."""
    n = 0
    try:
        while n < len(data):
            n += os.write(fd, data[n:])
    except BrokenPipeError:
        return False
    return True


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    path, pid = os.path.realpath(sys.argv[1]), int(sys.argv[2])
    with open(sys.argv[3], 'rb') as f:
        first = f.read()
    with open(sys.argv[4], 'rb') as f:
        second = f.read()
    if not os.path.isdir('/proc/self/fd'):
        sys.exit('feed_twice: no /proc on this system')
    t_end = time.monotonic() + DEADLINE

    fd = open_for_reader(path, pid, t_end, 'first')
    size = fcntl.fcntl(fd, F_GETPIPE_SZ)
    if len(first) <= size:
        os.close(fd)
        sys.exit('feed_twice: the first file (%d bytes) must be longer than the buffer of the pipe (%d bytes)'
                 % (len(first), size))
    whole = write_all(fd, first)
    os.close(fd)
    while holds(pid, path):
        if time.monotonic() > t_end:
            sys.exit('feed_twice: the first reading of %s is still open after %g s' % (path, DEADLINE))
        time.sleep(0.002)

    fd = open_for_reader(path, pid, t_end, 'second')
    whole2 = write_all(fd, second)
    os.close(fd)
    print('feed_twice: first file %d bytes (%s), second file %d bytes (%s)'
          % (len(first), 'written whole' if whole else 'the reader closed before its end',
             len(second), 'written whole' if whole2 else 'the reader closed before its end'))


if __name__ == '__main__':
    main()
