#!/bin/bash
# SharedStep, SharedStepFeatures, SharedStepMPI: Explicit_Step and the step a coupler drives stage by stage
# (Shared_Step_Begin/_Stage/_End) on copies of test cases, ONE PATH PER PROCESS (the module state of pyrolysis, Darcy and
# the ablating walls belongs to the process): shared_step_check explicit in one copy, shared in another with the explicit
# run's dtglobals (dt.bin); every step's state (state.bin, one per rank) and every file of OUTPUT/ must be the same.
#   usage: shared_step.sh <shared_step_check> <FUSS test/ folder> <work folder> <FUSS binary> conduction|features|mpi
#   SHARED_STEP_SELFTEST=1: the reds (Begin without the hook on the type-2 new run must differ; the
#   shared step refuses a run that is not time-accurate) instead of the legs
# Prints a line per check (OK/FAIL and the explicit run's own checks); exits non-zero if any failed.
set -u
bin=$1; T=$(cd "$2" && pwd); work=$3; fuss=$4; which=$5
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} KMP_STACKSIZE=100M
ulimit -s unlimited 2>/dev/null || true
fail=0
ok()  { echo "OK    $*"; }
bad() { echo "FAIL  $*"; fail=1; }

# setkey <input.ini> <section> <key> <value>: the key of that section only (a key of the same name in another section, as
# [FUSS-Darcy] time-scheme, is left alone); added at the section's top when absent
setkey() { python3 - "$@" <<'PY'
import io, re, sys
p, sec, key, val = sys.argv[1:5]
lines = io.open(p, encoding="utf-8").read().split("\n")
head = re.compile(r"\s*\[([^\]]+)\]")
keyre = re.compile(r"\s*%s\s*=" % re.escape(key))
out, cur, done, at = [], None, False, None
for l in lines:
    m = head.match(l)
    if m:
        cur = m.group(1).strip()
        out.append(l)
        if cur == sec:
            at = len(out)            # where the key goes if the section lacks it
        continue
    if cur == sec and keyre.match(l):
        out.append("%s = %s" % (key, val))
        done = True
        continue
    out.append(l)
if not done:
    if at is None:
        out += ["", "[%s]" % sec, "%s = %s" % (key, val)]
    else:
        out.insert(at, "%s = %s" % (key, val))
io.open(p, "w", encoding="utf-8").write("\n".join(out))
PY
}

copy_case() {  # copy_case <case dir> <dest>; KEEP_OUTPUT=1 keeps the source's OUTPUT/ (a restart reads it)
  rm -rf "$2"; mkdir -p "$2"; cp -rL "$1/." "$2/"; rm -f "$2/run.log" "$2/exit.code"
  [[ ${KEEP_OUTPUT:-0} = 1 ]] || { rm -rf "$2/OUTPUT"; mkdir -p "$2/OUTPUT"; }
}

# leg <name> <case (relative to test/, or absolute)> <scheme> <nstep> <ranks> [section:key=value ...]
leg() {
  local name=$1 case=$2 scheme=$3 nstep=$4 np=$5; shift 5
  local w="$work/$name" e s kv sec kvv src="$T/$case"
  [[ $case = /* ]] && src=$case
  e="$w/explicit"; s="$w/shared"
  copy_case "$src" "$e"
  setkey "$e/input.ini" FUSS-Numerics time-scheme "$scheme"
  for kv in "$@"; do sec=${kv%%:*}; kvv=${kv#*:}; setkey "$e/input.ini" "$sec" "${kvv%%=*}" "${kvv#*=}"; done
  copy_case "$e" "$s"
  run_check "$e" explicit "$nstep" "$np" || { bad "$name: the explicit run (exit $(cat "$e/exit.code"), $e/run.log)"; return; }
  grep -E '^   (OK|FAIL|--) ' "$e/run.log" | sed "s|^|      $name explicit:|"
  cp "$e/dt.bin" "$s/"
  run_check "$s" shared "$nstep" "$np" || { bad "$name: the shared run (exit $(cat "$s/exit.code"), $s/run.log)"; return; }
  compare "$name" "$e" "$s"
}

run_check() {  # run_check <dir> <mode> <nstep> <ranks> [options]
  local d=$1 m=$2 n=$3 np=$4; shift 4
  if [[ $np -gt 1 ]]; then (cd "$d" && mpirun -np "$np" "$bin" "$m" "$n" "$@" > run.log 2>&1); echo $? > "$d/exit.code"
  else (cd "$d" && "$bin" "$m" "$n" "$@" > run.log 2>&1); echo $? > "$d/exit.code"; fi
  [[ $(cat "$d/exit.code") -eq 0 ]]
}

compare() {  # compare <name> <explicit dir> <shared dir>
  local name=$1 e=$2 s=$3 f diffs=0
  for f in "$e"/state*.bin; do
    if cmp -s "$f" "$s/$(basename "$f")"; then :; else bad "$name: $(basename "$f") differs (cmp: $(cmp "$f" "$s/$(basename "$f")" 2>&1 | head -1))"; diffs=1; fi
  done
  if diff -r -q "$e/OUTPUT" "$s/OUTPUT" > "$s/output.diff" 2>&1; then :; else
    bad "$name: OUTPUT/ differs: $(head -3 "$s/output.diff" | tr '\n' ' ')"; diffs=1; fi
  [[ $diffs -eq 0 ]] && ok "$name: state after every step and OUTPUT/ byte-identical ($(ls "$e"/state*.bin | wc -l) state file(s), $(ls "$e/OUTPUT" | wc -l) output files)"
}

nonvacuous() {  # the legs exercise what they name: the explicit runs' evidence lines (shared_step_check, not counted there)
  local l
  for l in type1-RK3:reactions type2-new-RK3:"provisional pass" type2-restart:"stored solution" \
           306-static:"wall temperature" 306-receding:"mesh moved" translation:"mesh moved" prescribed:"mesh moved" \
           307:"exchange values"; do
    if grep -q "OK   .*${l#*:}" "$work/${l%%:*}/explicit/run.log" 2>/dev/null; then ok "not vacuous: ${l%%:*} (${l#*:})"
    else bad "not vacuous: ${l%%:*} (${l#*:}) not seen"; fi
  done
}

if [[ ${SHARED_STEP_SELFTEST:-0} = 1 ]]; then
  # Begin without the hook: the provisional pass of a new type-2 run then calls none, the record differs
  w="$work/selftest-hook"; e="$w/explicit"; s="$w/shared"
  copy_case "$T/pyrolysis/darcy/heated0d_type2" "$e"; setkey "$e/input.ini" FUSS-Numerics time-scheme RK3; copy_case "$e" "$s"
  run_check "$e" explicit 2 1 && cp "$e/dt.bin" "$s/" && run_check "$s" shared 2 1 --no-begin-hook
  if cmp -s "$e/state.bin" "$s/state.bin"; then bad "selftest: Begin without the hook leaves state.bin identical"
  else ok "selftest: Begin without the hook makes state.bin differ (the hook count of the provisional pass)"; fi
  # a run that is neither time-accurate nor under a time-accurate coupler: the shared step stops
  w="$work/selftest-steady"; e="$w/explicit"; s="$w/shared"
  copy_case "$T/transient/oscillating_Rod" "$e"; copy_case "$e" "$s"
  run_check "$e" explicit 1 1; cp "$e/dt.bin" "$s/" 2>/dev/null
  setkey "$s/input.ini" FUSS-Numerics time-accurate false
  run_check "$s" shared 1 1
  if [[ $(cat "$s/exit.code") -eq 1 ]] && grep -q 'is a step of physical time' "$s/run.log"; then
    ok "selftest: the shared step refuses a run that is not time-accurate (exit 1, its text)"
  else bad "selftest: no refusal of a run that is not time-accurate (exit $(cat "$s/exit.code"))"; fi
  exit $fail
fi

case $which in
  conduction)
    for sc in euler RK2 RK3; do leg "conduction-$sc" transient/oscillating_Rod "$sc" 4 1; done ;;
  features)
    for sc in RK2 RK3; do
      leg "type1-$sc"     pyrolysis/ATC1                 "$sc" 4 1
      leg "type2-new-$sc" pyrolysis/darcy/heated0d_type2 "$sc" 4 1
    done
    # type2-restart: 4 steps of the FUSS solver from the deck (its solution written at step 4), then newrun = false
    # in the same folder, as test/run_restart_gate.sh restarts: both paths 4 steps more from that solution
    r="$work/type2-restart-src"; copy_case "$T/pyrolysis/darcy/heated0d_type2" "$r"
    setkey "$r/input.ini" FUSS-Numerics time-scheme RK3; setkey "$r/input.ini" FUSS-Parameters iter-threshold 4
    setkey "$r/input.ini" FUSS-IO sol-diter 4
    if (cd "$r" && "$fuss" > run.log 2>&1); then
      setkey "$r/input.ini" FUSS-Parameters newrun false
      setkey "$r/input.ini" FUSS-Parameters iter-threshold 100000000
      KEEP_OUTPUT=1 leg type2-restart "$r" RK3 4 1
    else bad "type2-restart: the preparing run of the solver ($r/run.log)"; fi
    leg 306-static   pyrolysis/ablation/ATC21              RK3 4 1
    leg 306-receding pyrolysis/ablation/receding_front/t2  RK3 6 1
    leg translation  moving-mesh/receding/N040             RK3 4 1
    leg prescribed   moving-mesh/conservation              RK3 4 1
    leg 307          pyrolysis/ablation/coupled307/run307  RK3 4 1
    nonvacuous ;;
  mpi)
    leg mpi-atc22-4blk pyrolysis/ablation/atc22_4blk RK3 4 2 ;;
  *) echo "usage: shared_step.sh <check> <test/> <work> <FUSS> conduction|features|mpi"; exit 2 ;;
esac
exit $fail
