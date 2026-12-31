#!/bin/bash
# EntryValuesMPI: entry_values_check on three ranks (the exchange of entry values with a selection of receiving
# blocks): exit code 0 within the time limit (a rank pair that posts on one side only leaves a rank waiting: exit
# code 124 at the limit), the PASS line of each of the three ranks and no FAIL line.
#   usage: entry_values_mpi.sh <entry_values_check> <work folder>
# Prints a line per check (OK/FAIL); exits non-zero if any failed. ENTRY_VALUES_MPI_LIMIT: the time limit in seconds (60).
set -u
bin=$(readlink -f "$1"); work=$(readlink -m "$2")
export OMP_NUM_THREADS=1 I_MPI_PIN=off
limit=${ENTRY_VALUES_MPI_LIMIT:-60}
fail=0
ok()  { echo "OK    $*"; }
bad() { echo "FAIL  $*"; fail=1; }

mkdir -p "$work"
( cd "$work" && timeout -k 10 "$limit" mpirun -np 3 "$bin" > run.log 2>&1; echo $? > exit.code )
c=$(cat "$work/exit.code")
if [[ $c == 0 ]]; then ok "exit code 0"
elif [[ $c == 124 || $c == 137 ]]; then bad "the time limit of $limit s expired (exit code $c): a rank waits for a message ($work/run.log)"
else bad "exit code $c, expected 0 ($work/run.log)"; fi
for r in 0 1 2; do
  if grep -qE "EntryValues: PASS \(rank $r of 3," "$work/run.log"; then ok "the PASS line of rank $r"
  else bad "no PASS line of rank $r"; fi
done
if grep -q 'EntryValues: FAIL' "$work/run.log"; then bad "$(grep -m1 'EntryValues: FAIL' "$work/run.log")"; else ok "no FAIL line"; fi

[[ $fail -eq 0 ]] && echo "PASS" || echo "FAIL"
exit $fail
