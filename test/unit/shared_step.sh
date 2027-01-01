#!/bin/bash
# SharedStep, SharedStepFeatures, SharedStepMPI: Explicit_Step and the step a coupler drives stage by stage
# (Shared_Step_Begin/_Stage/_End) on copies of test cases, ONE PATH PER PROCESS (the module state of pyrolysis, Darcy and
# the ablating walls belongs to the process): shared_step_check explicit in one copy, shared in another with the explicit
# run's dtglobals (dt.bin); every step's state (state.bin, one per rank) and every file of OUTPUT/ must be the same.
#   usage: shared_step.sh <shared_step_check> <FUSS test/ folder> <work folder> <FUSS binary> conduction|features|mpi
#   SHARED_STEP_SELFTEST=1: the reds (Begin without the hook on the type-2 new run must differ; the
#   shared step refuses a run that is not time-accurate; each order guard and the stage-index range stop their misuse
#   mode; the replay refuses a deck with coupled-env-file) instead of the legs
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
  run_check "$s" shared "$nstep" "$np" ${shared_args[@]+"${shared_args[@]}"} || { bad "$name: the shared run (exit $(cat "$s/exit.code"), $s/run.log)"; return; }
  compare "$name" "$e" "$s"
}

# shared_args: extra options of the shared run (the retry legs)
shared_args=()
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

clamps() {  # clamps <seb.txt> <leg>: the leg's B' pressure lookup clamped (column 18 of seb.txt: its clamp count)
  if [[ -f $1 ]] && awk '!/^#/ && $18 + 0 > 0 { n++ } END { exit !(n > 0) }' "$1"; then
    ok "not vacuous: $2 (its B' pressure lookup clamped)"
  else bad "not vacuous: $2 (no pressure clamp count above 0 in $1)"; fi
}

warned_once() {  # warned_once <leg> <wall type>: each run of the leg printed the capped-Newton warning exactly once
  local r k
  for r in explicit shared; do
    k=$(grep -c "\[WARNING\] wall BC $2: the wall temperature did not converge" "$work/$1/$r/run.log" 2>/dev/null)
    if [[ $k = 1 ]]; then ok "$1 $r: the capped-Newton warning printed once"
    else bad "$1 $r: the capped-Newton warning printed ${k:-0} times, not once"; fi
  done
}

twins() {  # twins <backward-euler leg> <tr-bdf2 leg>: the key took effect (the explicit runs' states differ on a rank)
  local f g n=0 d=0 miss=0
  for f in "$work/$1/explicit"/state*.bin; do
    [[ -f $f ]] || continue; n=$((n+1)); g="$work/$2/explicit/$(basename "$f")"
    if [[ ! -f $g ]]; then miss=1; elif ! cmp -s "$f" "$g"; then d=1; fi
  done
  if [[ $n -gt 0 && $miss -eq 0 && $d -eq 1 ]]; then ok "not vacuous: $2 (its state is not $1's)"
  else bad "not vacuous: $2 (its state is $1's, or a run is missing)"; fi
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
  # the order guards of the shared step's calls (shared_step_check misuse <which>), one run each: exit 1 and the text
  # of the guard the mode reaches
  for l in retry-closed:"Shared_Step_Stage_Retry: this stage is not open" \
           update-closed:"Shared_Step_Stage_Update: this stage is not open" \
           open-twice:"Shared_Step_Stage_Open: a stage is open" \
           retry-other-stage:"Shared_Step_Stage_Retry: this stage is not open" \
           stage-open:"Shared_Step_Stage: a stage is open" \
           begin-open:"Shared_Step_Begin: a stage is open" \
           end-open:"Shared_Step_End: a stage is open" \
           stage-range:"Shared_Step_Stage: stage index 4 outside 1 .. 3" \
           open-range:"Shared_Step_Stage_Open: stage index 4 outside 1 .. 3" \
           retry-zero:"Shared_Step_Stage_Retry: stage index 0 outside 1 .. 3" \
           update-zero:"Shared_Step_Stage_Update: stage index 0 outside 1 .. 3"; do
    w=${l%%:*}; txt=${l#*:}
    m="$work/selftest-misuse-$w"; copy_case "$T/transient/oscillating_Rod" "$m"
    (cd "$m" && "$bin" misuse "$w" > run.log 2>&1); echo $? > "$m/exit.code"
    if [[ $(cat "$m/exit.code") -eq 1 ]] && grep -qF "$txt" "$m/run.log"; then ok "selftest: misuse $w stops (exit 1, its guard)"
    else bad "selftest: misuse $w does not stop at its guard (exit $(cat "$m/exit.code"); wanted 1 and: $txt)"; fi
  done
  # the replay takes every stage's values from its dump: a deck whose 307 faces read the TEST ONLY table is refused
  m="$work/selftest-replay-envfile"; copy_case "$T/pyrolysis/ablation/coupled307/run307" "$m"
  (cd "$m" && "$bin" replay no-such-dump.dat > run.log 2>&1); echo $? > "$m/exit.code"
  if [[ $(cat "$m/exit.code") -eq 1 ]] && grep -qF "the deck sets [FUSS-Ablation] coupled-env-file" "$m/run.log"; then
    ok "selftest: the replay refuses a deck with coupled-env-file (exit 1, its text)"
  else bad "selftest: the replay does not refuse a deck with coupled-env-file (exit $(cat "$m/exit.code"))"; fi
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
    leg type2-new-trbdf2 pyrolysis/darcy/heated0d_type2    RK3 4 1 FUSS-Darcy:time-scheme=tr-bdf2
    leg 307-trbdf2       pyrolysis/ablation/coupled307/run307 RK3 4 1 FUSS-Darcy:time-scheme=tr-bdf2
    twins type2-new-RK3 type2-new-trbdf2; twins 307 307-trbdf2
    nonvacuous ;;
  mpi)
    leg mpi-atc22-4blk pyrolysis/ablation/atc22_4blk RK3 4 2
    shared_args=(--retries=2 --perturb)
    # atc22_4blk has 306 faces only: its retries run at the values they opened with; the coupled wall of run307_4blk
    # (its 307 faces on block 4, rank 1; rank 0 holds none) retries at changed values, under both pressure schemes
    leg mpi-retry-atc22-4blk pyrolysis/ablation/atc22_4blk RK3 4 2
    leg mpi-retry-307-4blk pyrolysis/ablation/coupled307/run307_4blk RK3 4 2
    leg mpi-retry-307-4blk-trbdf2 pyrolysis/ablation/coupled307/run307_4blk RK3 4 2 FUSS-Darcy:time-scheme=tr-bdf2
    twins mpi-retry-307-4blk mpi-retry-307-4blk-trbdf2 ;;
  retry)
    # each stage opened (perturbed exchange values on a 307 face), retried with the true ones, updated:
    # state and outputs those of Explicit_Step, as the shared step's
    shared_args=(--retries=0)
    leg retry0-conduction transient/oscillating_Rod RK3 4 1
    leg retry0-307 pyrolysis/ablation/coupled307/run307 RK3 4 1
    shared_args=(--retries=2 --perturb)
    leg retry-conduction transient/oscillating_Rod RK3 4 1
    leg retry-type1 pyrolysis/ATC1 RK3 4 1
    leg retry-type1-306 pyrolysis/ablation/atc2off_306_static RK3 4 1
    leg retry-type2-new pyrolysis/darcy/heated0d_type2 RK3 4 1
    leg retry-306-receding pyrolysis/ablation/receding_front/t2 RK3 6 1
    leg retry-307 pyrolysis/ablation/coupled307/run307 RK3 4 1
    leg retry-307-trbdf2 pyrolysis/ablation/coupled307/run307 RK3 4 1 FUSS-Darcy:time-scheme=tr-bdf2
    twins retry-307 retry-307-trbdf2
    # a static 306 wall whose B' pressure lookup clamps at every evaluation (p_w 3.0e5 Pa, above the table's pressures,
    # as the guard demo of the clamped lookup): the clamp counts a retry puts back
    c="$work/retry-306-clamp-src"; copy_case "$T/pyrolysis/ablation/demo_base_pyro" "$c"
    printf '%s\n' "// t p_w rhoeUeCH0 h_r q_rad chem hconv T_edge" "0.0 3.0e5 0.1 2.0e6 0.0 1.0 0.0 300.0" \
      "1.0e6 3.0e5 0.1 2.0e6 0.0 1.0 0.0 300.0" > "$c/INPUT/env_demo.dat"
    leg retry-306-clamp "$c" RK3 4 1
    clamps "$work/retry-306-clamp/explicit/OUTPUT/seb.txt" retry-306-clamp
    # a radiating wall (304, T_ref = 1e6 K) whose Newton solve reaches its cap at every evaluation, as the guard demo of
    # the capped solve: the cap count, in the state record, a retry puts back; its warning is printed once per run
    c="$work/retry-304-cap-src"; copy_case "$T/steady-state/radiative_Rod" "$c"
    awk 'r { print "    0.980000E+00,    0.100000E+07,"; r = 0; next } { print } NF == 6 && $5 == 2 && $6 == 304 { r = 1 }' \
      "$T/steady-state/radiative_Rod/INPUT/bc.txt" > "$c/INPUT/bc.txt"
    leg retry-304-cap "$c" RK3 3 1 FUSS-Numerics:time-accurate=true FUSS-Numerics:vnn=5e-13
    warned_once retry-304-cap 304
    shared_args=(--retries=1 --perturb)
    leg retry1-307 pyrolysis/ablation/coupled307/run307 RK2 4 1
    # no leg retries at changed values with type-1 pyrolysis (the tree has no 307 deck of that closure; its restore is
    # retry-type1-306's, at unchanged values), nor with a 307 wall on a static block beside a receding one. A 307 face
    # runs at lambda = 0 (set-up), so its beta is 1 at every evaluation and its restore changes nothing there: the
    # restore is pinned on 306 walls
    ;;
  *) echo "usage: shared_step.sh <check> <test/> <work> <FUSS> conduction|features|mpi|retry"; exit 2 ;;
esac
exit $fail
