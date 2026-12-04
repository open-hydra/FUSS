#!/bin/bash
# SharedStep: shared_step_check in a copy of transient/oscillating_Rod (a wall temperature that follows a time table), once
# for each time-scheme: the step a coupler drives stage by stage is Explicit_Step's.
#   usage: shared_step.sh <shared_step_check binary> <case folder> <work folder>
set -u
bin=$1; case_dir=$(cd "$2" && pwd); work=$3
export OMP_NUM_THREADS=1 KMP_STACKSIZE=100M
ulimit -s unlimited 2>/dev/null || true
fail=0
for scheme in euler RK2 RK3; do
  w="$work/$scheme"
  rm -rf "$w"; mkdir -p "$w"; cp -rL "$case_dir/." "$w/"; rm -rf "$w/OUTPUT"; mkdir -p "$w/OUTPUT"
  sed -E "s/^time-scheme[[:space:]]*=.*/time-scheme = $scheme/" "$w/input.ini" > "$w/input.tmp" && mv "$w/input.tmp" "$w/input.ini"
  echo "== time-scheme = $scheme"
  (cd "$w" && "$bin" > run.log 2>&1); st=$?
  grep -E '^   (OK|FAIL) ' "$w/run.log"
  if [[ $st -ne 0 ]]; then echo "FAIL: $scheme (exit $st, $w/run.log)"; tail -n 5 "$w/run.log"; fail=1; fi
done
exit $fail
