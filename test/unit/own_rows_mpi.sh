#!/bin/bash
# OwnRowsLostMPI, OwnTableRowsLostMPI: the stops of keep_own_values and keep_own_rows on three ranks, where rank 1 alone
# finds a record without its row (own_rows_check lostone | lostrowone: the blocks given to the ranks a second time, rank 1
# gaining a block) and ranks 0 and 2 find nothing. Every rank must stop: exit code 1 within the time limit (a rank left
# waiting in a stop that the others never reach ends the run at the limit, exit code 124), the STOP line of each of the
# three ranks, the line of rank 1 naming the record, and no line of a rank that went on.
#   usage: own_rows_mpi.sh <own_rows_check> <work folder> values|rows
# Prints a line per check (OK/FAIL); exits non-zero if any failed. OWN_ROWS_MPI_LIMIT: the time limit in seconds (60).
set -u
bin=$(readlink -f "$1"); work=$(readlink -m "$2"); which=$3
export OMP_NUM_THREADS=1 I_MPI_PIN=off
limit=${OWN_ROWS_MPI_LIMIT:-60}
fail=0
ok()  { echo "OK    $*"; }
bad() { echo "FAIL  $*"; fail=1; }

case $which in
  values) mode=lostone
          stop='keep_own_values: a record of this rank has no row of values'
          rec='keep_own_values: bc\.txt record 5 \(type 306, block 3\) has no row of values \(rank 1\)' ;;
  rows)   mode=lostrowone
          stop='keep_own_rows: a wall or a connection of this rank has no row'
          rec='keep_own_rows: bc\.txt record 10 \(type 101, block 3\) has no row of its table \(rank 1\)' ;;
  *)      echo "usage: own_rows_mpi.sh <own_rows_check> <work folder> values|rows"; exit 2 ;;
esac

mkdir -p "$work"
( cd "$work" && timeout -k 10 "$limit" mpirun -np 3 "$bin" "$mode" > run.log 2>&1; echo $? > exit.code )
c=$(cat "$work/exit.code")
if [[ $c == 1 ]]; then ok "$which: exit code 1"
elif [[ $c == 124 || $c == 137 ]]; then bad "$which: the time limit of $limit s expired (exit code $c): a rank waits in the stop ($work/run.log)"
else bad "$which: exit code $c, expected 1 ($work/run.log)"; fi
for r in 0 1 2; do
  if grep -qE "\[RANK +$r\] STOP: $stop" "$work/run.log"; then ok "$which: the STOP line of rank $r"
  else bad "$which: no STOP line of rank $r"; fi
done
if grep -qE "$rec" "$work/run.log"; then ok "$which: rank 1 names the record"; else bad "$which: no line of rank 1 naming the record"; fi
if grep -q 'OwnRows: FAIL' "$work/run.log"; then bad "$which: $(grep -m1 'OwnRows: FAIL' "$work/run.log")"; else ok "$which: no rank went on"; fi

[[ $fail -eq 0 ]] && echo "PASS" || echo "FAIL"
exit $fail
