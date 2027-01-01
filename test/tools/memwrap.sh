#!/bin/bash
# memwrap.sh OUTDIR EXE [ARGS...]: one process (an MPI rank under Intel MPI's mpirun, or a serial run) under
# /usr/bin/time, polled by test/tools/mempoll.py; OUTDIR/hwm.<rank> gets the process's peak resident set at exit
# (ru_maxrss = VmHWM, KiB), OUTDIR/pm.<rank> the bracket of its private resident peak (resident minus shared-memory
# pages) and the shared pages, OUTDIR/thp.<rank> the THP_enabled line of its /proc/<pid>/status as the launcher
# handed it over (the process keeps it across the exec; "none" when the kernel has no such line). OUTDIR must exist.
# Used by test/run_memory_gate.sh.
r=${PMI_RANK:-0}
grep '^THP_enabled:' /proc/$$/status > "$1/thp.$r" 2>/dev/null || echo none > "$1/thp.$r"
exec python3 -I "$(dirname "$0")/mempoll.py" "$1/pm.$r" "$1/hwm.$r" /usr/bin/time -f %M -o "$1/hwm.$r" "${@:2}"
