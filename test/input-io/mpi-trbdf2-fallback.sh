#!/bin/bash
# MPITrbdf2Fallback: the fallback of time-scheme = tr-bdf2 to backward Euler, decided per set of blocks joined by 101
# faces, across MPI ranks. The deck of the groups gate's second leg: three blocks of 64 x 2 x 1 cells, blocks 1 and 2
# joined by a 101 face (one set), block 3 alone; block 1's wall pressure drops to p0/2, so on the first step blocks 1
# and 2 fall back and block 3 keeps its tr-bdf2 step (block 2's own stage pressures stay inside the gas table: it falls
# back only as a member of block 1's set). One rank, two ranks (block 1 on rank 1, blocks 2 and 3 on rank 0: the set
# that falls back is split across the ranks, and the rank that decides it is not the root) and three ranks (block 1
# on rank 2, block 2 on rank 1, block 3 on rank 0) write the same files, byte for byte, darcy.txt included (its
# set and fallback columns). 20 steps.
#   usage: mpi-trbdf2-fallback.sh <FUSS binary> <work folder>
BIN=$(readlink -f "$1"); WORK=$(readlink -m "$2"); source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
T=$(cd "$HERE/.." && pwd); base="$WORK/base"
rm -rf "$base"
if ! python3 "$T/pyrolysis/tools/make_exact_case.py" "$base" --kind kinetic_slab --tables "$T/pyrolysis/exact/tables" \
       --vnn 0.0625 --F 0 --nblocks 3 --face1 303 --pw 50662.5,101325,101325 --join 1-2 --ncells 64 --tend 8.5 \
       > "$WORK/generate.log" 2>&1; then
  case_result generate 1 "the deck could not be written ($WORK/generate.log)"; finish
fi
sed -i 's/^\[FUSS-Darcy\][[:space:]]*$/[FUSS-Darcy]\ntime-scheme = tr-bdf2/' "$base/input.ini"
setkey "$base" iter-threshold 20

mk() {  # mk <name> [rank of block 1, 2, 3]: a copy of the deck; with ranks, a decomposition map
  rm -rf "${WORK:?}/$1"; cp -r "$base" "$WORK/$1"; rm -rf "$WORK/$1/OUTPUT"; mkdir -p "$WORK/$1/OUTPUT"
  if [[ $# -gt 1 ]]; then
    python3 "$HERE/write_map.py" "$WORK/$1/INPUT/ic.tec" "$WORK/$1/INPUT/decomposition.map" "${@:2}"
    setkey "$WORK/$1" decomposition-map decomposition.map FUSS-IO
  fi
}
ran() {  # ran <name>: exit 0, no error line, the tr-bdf2 step taken; else a FAIL line and the end
  local w="$WORK/$1"
  if [[ $(code "$w") != 0 ]] || grep -q '\[ERROR\]' "$w/run.log" || ! grep -Eq 'time-scheme +tr-bdf2' "$w/run.log"; then
    case_result "$1" 1 "exit $(code "$w"), an error line or no tr-bdf2 step ($w/run.log)"; finish
  fi
}
mk one; run "$WORK/one"; ran one
mk ranks2 1 0 0; run "$WORK/ranks2" 2; ran ranks2
mk ranks3 2 1 0; run "$WORK/ranks3" 3; ran ranks3

# the partitions the maps ask for were taken
if grep -q 'MPI partition read from' "$WORK/ranks2/run.log" && grep -q 'MPI partition read from' "$WORK/ranks3/run.log"; then
  case_result maps 0 "block 1 on rank 1 of 2 and on rank 2 of 3"
else
  case_result maps 1 "a decomposition map was not read"
fi
# the run falls back where it should: on step 1, blocks 1 and 2 (one set) fall back and block 3 (another set) does not;
# darcy.txt: iter time block ... comp fallback (columns 1, 3, 9, 10)
f=$(awk '!/^#/ && $1 == 1 {printf "%s:%s:%s ", $3, $9, $10}' "$WORK/one/OUTPUT/darcy.txt")
if [[ $f == "1:1:1 2:1:1 3:2:0 " ]]; then
  case_result fallback 0 "step 1, block:set:fallback $f"
else
  case_result fallback 1 "step 1, block:set:fallback '$f' (want '1:1:1 2:1:1 3:2:0 ')"
fi
n=$(ndiff "$WORK/one" "$WORK/ranks2"); case_result two-ranks $((n != 0)) "$n differing files against one rank"
n=$(ndiff "$WORK/one" "$WORK/ranks3"); case_result three-ranks $((n != 0)) "$n differing files against one rank"
finish
