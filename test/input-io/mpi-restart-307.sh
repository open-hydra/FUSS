#!/bin/bash
# MPIRestart307: the exchange history of a 307 face under time-scheme = tr-bdf2 (the last two exchange pressures and their
# times, which the root gathers from the rank that owns the face and writes to bc306-state.dat) across MPI ranks. The
# slab of the moving-wall restart gate (face 1 a 307 face, its wall pressure from the test-only coupled-env-file) cut into
# two blocks of 8 x 2 x 1 cells: 2N steps on one rank and on two, the 307 face's block on rank 0 (the default partition)
# and on rank 1 (a decomposition map), give the same files byte for byte, energy-budget.txt included; on two ranks with
# the face on rank 1, N steps and a restart that runs N more give the files of the 2N straight steps, energy-budget.txt
# on its state columns (its heat and mass totals count from the start of each run, as its header says), and its gas
# outflow total restarts at 0 and ends at the straight run's increase over the restarted steps, within the round-off
# bound of budget_restart.py. N = 10.
#   usage: mpi-restart-307.sh <FUSS binary> <work folder>
BIN=$(readlink -f "$1"); WORK=$(readlink -m "$2"); source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
T=$(cd "$HERE/.." && pwd); N=10; base="$WORK/base"
rm -rf "$WORK/slab" "$base"
if ! { python3 "$T/pyrolysis/tools/make_exact_case.py" "$WORK/slab" --kind kinetic_slab --tables "$T/pyrolysis/exact/tables" \
         --vnn 0.0625 --F 0 --face1 307 --tend 30 && python3 "$T/tools/split_blocks.py" "$WORK/slab" 2 1 "$base"; } \
       > "$WORK/generate.log" 2>&1; then
  case_result generate 1 "the slab could not be written or split ($WORK/generate.log)"; finish
fi
sed -i 's/^\[FUSS-Darcy\][[:space:]]*$/[FUSS-Darcy]\ntime-scheme = tr-bdf2/' "$base/input.ini"

mk() {  # mk <name> <iterations> [map]: a copy of the two-block slab; with map, block 1 (the 307 face) on rank 1
  rm -rf "${WORK:?}/$1"; cp -r "$base" "$WORK/$1"; rm -rf "$WORK/$1/OUTPUT"; mkdir -p "$WORK/$1/OUTPUT"
  setkey "$WORK/$1" iter-threshold "$2"
  if [[ -n ${3:-} ]]; then
    python3 "$HERE/write_map.py" "$WORK/$1/INPUT/ic.tec" "$WORK/$1/INPUT/decomposition.map" 1 0
    setkey "$WORK/$1" decomposition-map decomposition.map FUSS-IO
  fi
}
ran() {  # ran <name> <log>: exit 0, no error line, the tr-bdf2 step taken; else a FAIL line and the end
  local w="$WORK/$1"
  [[ $2 == run.log ]] || cp "$w/run.log" "$w/$2"
  if [[ $(code "$w") != 0 ]] || grep -q '\[ERROR\]' "$w/$2" || ! grep -Eq 'time-scheme +tr-bdf2' "$w/$2"; then
    case_result "$1" 1 "exit $(code "$w"), an error line or no tr-bdf2 step ($w/$2)"; finish
  fi
}
mk one $((2 * N)); run "$WORK/one"; ran one run.log
mk rank0 $((2 * N)); run "$WORK/rank0" 2; ran rank0 run.log
mk rank1 $((2 * N)) map; run "$WORK/rank1" 2; ran rank1 run.log
mk restart $N map; run "$WORK/restart" 2; ran restart run1.log
cp "$WORK/restart/OUTPUT/bc306-state.dat" "$WORK/restart/leg1_bc306-state.dat"
setkey "$WORK/restart" newrun false; run "$WORK/restart" 2; ran restart run2.log

# the partition the map asks for was taken, and the history the first leg wrote carries information: two exchange values
# (nwh 2) that differ
if grep -q 'MPI partition read from' "$WORK/rank1/run.log" && grep -q 'MPI partition read from' "$WORK/restart/run1.log"; then
  case_result map 0 "block 1 (the 307 face) on rank 1"
else
  case_result map 1 "the decomposition map was not read"
fi
h=$(awk '!/^#/ && NF == 15 {n++; if ($11 == 2 && $12 != $13) g++} END {printf "%d %d", n, g}' \
      "$WORK/restart/leg1_bc306-state.dat")
if [[ $h == "2 2" ]]; then case_result history 0 "2 rows of the first leg's state hold two different pressures"
else case_result history 1 "rows, rows with two different pressures: $h (want 2 2)"; fi
n=$(ndiff "$WORK/one" "$WORK/rank0"); case_result face-on-rank-0 $((n != 0)) "$n differing files against one rank"
n=$(ndiff "$WORK/one" "$WORK/rank1"); case_result face-on-rank-1 $((n != 0)) "$n differing files against one rank"
# the restart: every file but energy-budget.txt byte for byte; that one's t, E_tot, M_s and M_g at every time of either run
ndiff "$WORK/rank1" "$WORK/restart" > /dev/null 2> "$WORK/restart-differs.txt"
n=$(grep -vc 'energy-budget.txt$' "$WORK/restart-differs.txt")
b=$(awk 'FNR == 1 {f++} /^#/ {next} f == 1 {a[$1] = $2 " " $3 " " $8; next}
         {if (!($1 in a) || a[$1] != $2 " " $3 " " $8) bad++; seen[$1] = 1}
         END {for (t in a) if (!(t in seen)) bad++; print bad + 0}' \
      "$WORK/rank1/OUTPUT/energy-budget.txt" "$WORK/restart/OUTPUT/energy-budget.txt")
case_result restart-2-ranks $((n != 0 || b != 0)) \
  "$n differing files besides energy-budget.txt, $b times of energy-budget.txt whose state differs, against the straight run"
python3 "$HERE/budget_restart.py" "$WORK/rank1" "$WORK/restart" > "$WORK/budget.log" 2>&1
case_result restart-budget $? "$(tail -1 "$WORK/budget.log")"
finish
