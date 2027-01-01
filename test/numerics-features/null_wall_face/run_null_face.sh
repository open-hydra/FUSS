#!/bin/bash
# run_null_face.sh <null_wall_face dir> <work dir> <FUSS binary>
# NullWallFace: a block of 2 x 2 x 2 cells with a wall on each of its six faces and a null face on one cell of each
# (null_face.py case), run with glibc's fill of new blocks on (MALLOC_PERTURB_=165: malloc hands out every block filled
# with the byte 0x5a) and its per-thread cache off (glibc.malloc.tcache_count=0: the cache hands a block out without the
# fill), so that a wall value the solver leaves unwritten is written 0.17838867517321418E+128. In OUTPUT/wall.tec, on each
# face, the null face's cell must hold Tw = 0 and qw = 0 (each its own check: the two values of a wall without ablation;
# the seven of an ablating wall are not seen here) and the three other cells their wall's temperature; then no value of
# the file may be the fill or NaN, a net for a value left unwritten elsewhere (a wall's qw, the node coordinates)
# (null_face.py check). Every check that fails is printed.
# The pin is specific to glibc's allocator: blocks of 32 and 64 bytes (64 B is a face's wall values here, 2 x 4 doubles,
# a size the per-thread cache serves), each malloc'd, zeroed, freed and malloc'd again under the same settings, must come
# filled, else this check cannot see a value left unwritten and exits 77 (Not Run): an allocator that keeps its cache on
# hands the zeroed block back unfilled. A solver linked with another allocator would pass it without the fill. It does
# not see a finite wrong value outside the checks, the run on several ranks (root's wall output after the gathers), or
# the wall values a coupler writes.
set -u
src=$(cd "$1" && pwd); work=$2; bin=$3
export OMP_NUM_THREADS=1 KMP_STACKSIZE=100M
ulimit -s unlimited 2>/dev/null
FILL="MALLOC_PERTURB_=165 GLIBC_TUNABLES=glibc.malloc.tcache_count=0"
probe=$(env $FILL python3 -I -c '
import ctypes
libc = ctypes.CDLL(None)
libc.malloc.restype = ctypes.c_void_p; libc.malloc.argtypes = [ctypes.c_size_t]; libc.free.argtypes = [ctypes.c_void_p]
ok = True
for n in (32, 64) * 4:
    p = libc.malloc(n); ctypes.memset(p, 0, n); libc.free(p); q = libc.malloc(n)
    ok = ok and bool(q) and set(ctypes.string_at(q, n)) == {0x5a}
print("filled" if ok else "not filled")' 2>&1)
[ "$probe" = filled ] || { echo "SKIP: a block malloc'd, zeroed, freed and malloc'd again with $FILL is $probe: the allocator does not fill"; exit 77; }
rm -rf "$work"; mkdir -p "$work"
python3 -I "$src/null_face.py" case "$work/case" || { echo "FAIL: null_face.py case"; exit 1; }
(cd "$work/case" && env $FILL "$bin" > run.log 2>&1) || { echo "FAIL: solver exit status $?"; tail -n 5 "$work/case/run.log"; exit 1; }
python3 -I "$src/null_face.py" check "$work/case/OUTPUT/wall.tec" || exit 1
echo PASS
