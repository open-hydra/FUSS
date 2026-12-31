#!/bin/bash
# RemapAuditStopMPI: the stop of the pyrolysis remap's block audits on three ranks, rank 1 alone finding a block that
# does not balance and ranks 0 and 2 none, twice: through the audit itself (remap_audit_check auditone) and through the
# stop given each rank's verdict (remap_audit_check handoff). Every rank must stop: exit code 1 within the time limit
# (a rank left waiting in a collective call that the others never reach ends the run at the limit, exit code 124), the
# STOP line of each of the three ranks, the line of rank 1 naming the block, and no line of a rank that went on.
#   usage: remap_audit_mpi.sh <remap_audit_check> <work folder>
# Prints a line per check (OK/FAIL); exits non-zero if any failed. REMAP_AUDIT_MPI_LIMIT: the time limit in seconds (60).
set -u
bin=$(readlink -f "$1"); work=$(readlink -m "$2")
export OMP_NUM_THREADS=1 I_MPI_PIN=off
limit=${REMAP_AUDIT_MPI_LIMIT:-60}
fail=0
ok()  { echo "OK    $*"; }
bad() { echo "FAIL  $*"; fail=1; }
stop='pyrolysis remap: a block failed its conservation audit or a cell has no temperature in its table'
rec='remap conservation: the energy remapped in block 1 does not balance its block-boundary sweeps \(rank 1\)'

for mode in auditone handoff; do
  w="$work/$mode"
  mkdir -p "$w"
  ( cd "$w" && timeout -k 10 "$limit" mpirun -np 3 "$bin" "$mode" > run.log 2>&1; echo $? > exit.code )
  c=$(cat "$w/exit.code")
  if [[ $c == 1 ]]; then ok "$mode: exit code 1"
  elif [[ $c == 124 || $c == 137 ]]; then bad "$mode: the time limit of $limit s expired (exit code $c): a rank waits in a collective call ($w/run.log)"
  else bad "$mode: exit code $c, expected 1 ($w/run.log)"; fi
  for r in 0 1 2; do
    if grep -qE "\[RANK +$r\] STOP: $stop" "$w/run.log"; then ok "$mode: the STOP line of rank $r"
    else bad "$mode: no STOP line of rank $r"; fi
  done
  if grep -qE "$rec" "$w/run.log"; then ok "$mode: rank 1 names the block"; else bad "$mode: no line of rank 1 naming the block"; fi
  if grep -q 'RemapAudit: FAIL' "$w/run.log"; then bad "$mode: $(grep -m1 'RemapAudit: FAIL' "$w/run.log")"; else ok "$mode: no rank went on"; fi
done

[[ $fail -eq 0 ]] && echo "PASS" || echo "FAIL"
exit $fail
