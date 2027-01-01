#!/bin/bash
#===============================================================================
#         FILE: test/run_memory_gate.sh
#        USAGE: ./test/run_memory_gate.sh -b FUSS_MPI_BINARY [-w WORKDIR] [-g] [-B STATE] [-S STATE]
#                                         [-M MORPH_TREE]
#  DESCRIPTION: The peak memory of every MPI rank against the array model of
#               test/tools/memmodel.py (Intel MPI, OMP_NUM_THREADS=1).
#
#               Cases (generated in WORKDIR by test/tools/gen_memory_case.py,
#               split 4 x 4 by test/tools/split_blocks.py): gate2d (legacy
#               400 x 400 x 1), gatet2 (type-2 pyrolysis 400 x 400 x 1), gate3d
#               (legacy 64 x 64 x 64), gater2 (gatet2 with its top face an
#               ablating wall 306 whose blocks recede), and their floor twins
#               tw2d, twt2, tw3d, twr2 (16 x 16 x 1, 16 x 16 x 1, 16 x 16 x 16,
#               16 x 16 x 1: the same keys, tables
#               and block count, a few MiB of arrays that the model computes).
#               The files must have the sizes memmodel.py --files computes (the
#               model counts the buffer of their reads). Each case runs once at 1
#               and at 8 ranks (more runs are added, below), each
#               twin three times at each; never at 2 ranks (Intel MPI's 2-rank
#               floor is far above the others).
#
#               The measurement. Every rank runs under test/tools/memwrap.sh:
#               /usr/bin/time (VmHWM at exit), polled by test/tools/mempoll.py,
#               which reads the rank's VmHWM, VmRSS and RssShmem together a few
#               hundred times a second, and once more at its exit (a ptrace
#               exit stop, before its memory goes), and brackets its PRIVATE
#               resident peak (resident minus shared-memory pages at one
#               instant; its header derives the bracket). The shared pages are
#               those of Intel MPI's
#               shared-memory transport: they grow with the size of the messages
#               (a small twin does not have them) and are printed beside each
#               leg, not graded. Every run is made
#               - with transparent huge pages off (test/tools/nothp.py): with
#                 them a rank's resident set depends on whether the kernel had a
#                 free 2 MiB page at each fault (the 2-D twin at 1 rank, four runs
#                 each: VmHWM 50344 to 56504 KiB with them, 24412 to 24460 KiB
#                 without), and the model counts 4 KiB pages. nothp.py
#                 --selftest (its checks on simulated kernel answers), then
#                 nothp.py --check (the setting read back); every rank of every
#                 run must report "THP_enabled: 0" as the launcher handed it over
#                 (memwrap.sh). Where the setting does not exist the gate cannot
#                 measure: exit 77;
#               - with glibc's two allocator thresholds fixed at 64 KiB
#                 (MALLOC_MMAP_THRESHOLD_, MALLOC_TRIM_THRESHOLD_; every rank's
#                 environment read back by mempoll.py): a block of 64 KiB or more
#                 is a mapping of its own, returned at its free, and the free top
#                 of the heap is returned once above 64 KiB. With the defaults the
#                 mapping threshold rises at each free of a mapped block, up to
#                 32 MiB (mallopt(3)), the blocks allocated after that come from
#                 the heap, and what they free stays resident: a rank's peak then
#                 depends on the order of its frees, not only on what it holds.
#                 Fixed, the private peak is the bytes the rank holds, which the
#                 model counts.
#
#               Per case X, N and class (root = rank 0, other = the largest of
#               ranks 1..N-1), at the state of the code that
#               test/memory-bounds.txt names (its code-state line):
#                 P   = [lo, hi], the bracket of the class's private peak (MiB):
#                       each rank's minimum over the case's judged runs, of the
#                       lower and of the upper end apart (one run unless runs
#                       were added, below); other: the largest lo and the largest
#                       hi of its ranks' minima;
#                 F   = the floor of binary + MPI: the twin's private peak of
#                       the class (the median of its three runs, of the lower and
#                       of the upper end apart: F_lo, F_hi) minus the model's live
#                       bytes of the twin;
#                 tol = g(X) + s(N) + U: g(X) 4 KiB per block of 64 to 192 KiB
#                       the model counts for X (such a block is mapped, its last
#                       page partly used, or carved from the heap's top: the model
#                       counts its bytes; a larger block it counts in pages),
#                       s(N) the largest spread (max - min) of a twin's private
#                       peak (the upper end) over its three runs at N, any twin,
#                       either class, U = 4 MiB for what the model does not list
#                       (its header). A twin whose three runs spread by more than
#                       U / 4 = 1 MiB cannot give the floor: its highest run is
#                       made again (a spread above it comes from an upward jump:
#                       two high runs of three are made again in turn), and the twin
#                       FAILS if it still spreads by more (the spreads measured so
#                       far, 0.04 to 0.49 MiB, are a sample, not this limit);
#               PASS when P lies whole in [F_lo + live - tol, F_hi + live + tol]
#               (a value below fails too: the model then counts an array the
#               code no longer holds). A leg the instrument cannot place well
#               enough is not judged: its bracket wider than tol / 4 (the place
#               of the peak then open by more than a quarter of what the model
#               may miss), or a rank whose shared pages fell before its exit
#               reading (the polls bound no peak after the fall; a fall first
#               seen at the exit reading closes the last interval as any reading
#               does), or whose resident set rose after its shared pages fell
#               (mempoll.py, tail). A twin run not judged is made again, twice
#               at most, and a twin still not judged FAILS; a case run not
#               judged is left out of the minima of the legs it cannot place, a
#               case run is added when a leg has no judged run (below), and a
#               leg with no judged run FAILS as not judged. A run left out for
#               its width alone still bounds its peak: wholly below the band it
#               FAILS its leg on the lower edge, named (as below the band, not
#               as not judged, when it is the leg's only run), and no run is
#               added for that leg. Each leg names how its ranks were read: at
#               their exit, or polled only where tracing was refused or a traced
#               rank's exit stop was missed, named apart (the rank then graded
#               on its polled bracket, wider by what the last interval held),
#               and whether their shared pages fell. A twin run made again keeps
#               the earlier one's folder beside it (<folder>.prev1, .prev2), not
#               graded. The committed bounds must be the model of this tree: a
#               line of any state more than 0.05 MiB from memmodel.py --bounds
#               is a FAIL. Then every OUTPUT file of the 8-rank runs must be
#               byte-identical to the 1-rank run's, with the rules of
#               test/run_mpi_gate.sh.
#
#               Case runs added. Between runs of one binary a rank's private
#               peak varies by a few tenths of a MiB either way, and in a rare
#               run root's jumps upward by 1.6 to 3.6 MiB: one anonymous
#               mapping, not one of the solver's arrays (its owner is not named
#               by the kernel's maps: a pool of the MPI library or of the
#               runtime), whose high-water mark at root depends on timing (it
#               rises while root receives the blocks of the other ranks). Huge
#               pages are off in every run, the jumped runs too, and a probe
#               with messages of these sizes (run with huge pages on: what it
#               shows does not depend on the page size) shows them waiting at
#               their sender, not queued at root. Each rate with its round and
#               its definition of a jump, on the type-2 case's root at 8 ranks
#               unless named. Gate runs of three earlier waves: 1 in 6 runs of
#               the final state (107.3 MiB against a median of 103.7, while the
#               host's one-minute load rose from 11.5 to 29.6 on its 24 cores,
#               another user's sweep running), a window chosen after that run; 1
#               in 37 runs of every state. A study of the last three commits, a
#               jump being a residual lo - F_lo - live above +2.0 MiB: on the
#               build host with 0 to 8 of its 24 cores busy before each run, 1
#               in 90 (0 in 60 of the final state; the one, +2.33 MiB, of its
#               parent state, where one more run stands apart at +1.80, under
#               the line); on a second host of 48 cores at a one-minute load of
#               35 to 38, 0 in 90; on the build host loaded by four busy
#               processes, 0 in 90. Seven gates of the final state on the build
#               host, at a one-minute load of 5.5 to 12.6, a jump being more
#               than 2 MiB above the lowest run without the plant of the same
#               case and N over the seven gates: 0 in 41 case runs without the
#               plant, every case. Pooled, the seven gates left out (their
#               definition is another): 1 in 96 runs of the final state (the
#               earlier six with the study's 90 runs of the last commit; 1 in
#               186 with its 180 runs of the final state), 2 in 307 runs of
#               every state. The rate on a saturated host is not measured: of
#               the rounds above only the earlier waves' run with the jump saw
#               one (its load above), and no series of the study saturated its
#               host. The twins: 1 jumped run in 54 in the study (+2.50 MiB
#               above its condition's median, on the second host; the type-2
#               case's twin alone), 1 in 127 runs of every twin in the seven
#               gates (a run more than 2 MiB above the lowest of its twin's
#               other runs in the same gate; +2.61 MiB above the median of the
#               three). A twin's floor is the median of its three runs, which
#               one jumped run does not move, and the spread check makes that
#               run again: the highest of the three, since a spread above 1 MiB
#               comes from an upward jump, the scatter staying far below it; two
#               jumped runs of three are made again in turn; three of three
#               (about 6 in a million at 1 in 54) show no spread and lift the
#               floor by a jump's size, which hides a growth of that size and
#               can fail a case below its band.
#
#               The rule. A case leg is graded on each rank's minimum over the
#               case's judged runs (a run whose bracket the leg cannot judge,
#               above, is left out of that leg), and a case run is added while
#               some rank of a judged leg lies above the upper edge of the
#               binary's own state (a bracket across the edge too) or a leg has
#               no judged run: one run to start, runs 2 and 3 added
#               (<case>.m<N>.2, .3), at most 3 for both reasons together; after
#               each added run every leg of that case and N is graded again on
#               both edges. A rank below the lower edge adds no run: more runs
#               can only lower a minimum, and a case below its band is the sign
#               that the model counts an array the code no longer holds. Once a
#               leg's minima lie inside, no run is added for it: more runs
#               cannot lift them above the band again. In a selftest the runs
#               are graded against the later state as they are: its
#               predicted-RED legs add no run, and a leg with runs added is
#               judged on its minima. Each leg prints its runs ("runs: 1", or
#               each added run's reason: the rank above the band and by how
#               much, or the class not judged and why), the runs left out of it,
#               and with more than one run each rank's bracket per run (its
#               folder named) and the minima graded; the gate's last lines count
#               the legs graded on more than one case run ("case runs repeated:
#               k of 12 legs", 0 when none), the runs added by reason and the
#               twin runs made again: a rising count says the noise changed.
#               What the rule cannot see: a real growth present in some runs
#               only (an allocation on a timing-dependent path), graded away by
#               the minima unless it is in every run of the leg, the counts its
#               only trace; a real deficit no larger than a jump, in a leg whose
#               run jumped (the jump lifts it into the band); a growth smaller
#               than the leg's upper margin, as without the rule; the floor
#               lifted by three jumped twin runs of three (above). A false
#               failure needs a jump above the leg's upper margin in each of its
#               three runs: none seen so far would have failed once.
#
#               The rule's self-check (test/tools/memgate_rule_check.sh) runs
#               first, on stand-in runs that copy prepared poller files in place
#               of the solver (FUSS_MEMGATE_STANDIN=DIR, the self-check's own
#               setting, refused with any other binary), each outcome written in
#               it before the runs: one high case run passes on 2 runs with the
#               minima printed; 5 MiB at root in every run fails after 3; a case
#               5 MiB below its band fails with no run added; rank 0 high in one
#               run and rank 3 in the next pass, as do three ranks of the class
#               other high in turn (each rank's own minimum), and one rank high
#               in every run fails; in a selftest the predicted-RED legs add no
#               run, and a leg with a high run is judged RED on its minima; a
#               case never judged fails as not judged after 3 runs, and a high
#               run whose added runs cannot be judged fails on the high one; a
#               bracket across the upper edge adds a run; a run not judged in
#               one class is left out of that class only; a run left out for its
#               width wholly below the band fails its leg and adds no run for
#               it, alone or beside a judged run inside, while one whose shared
#               pages fell or that reaches across the lower edge adds a run; a
#               class whose two ends come from two ranks adds a run when the
#               upper one lies above the edge; a run not judged gets a run
#               added; a run not judged, then two high runs, fails with no
#               fourth run; one high twin run is made again, two are made again
#               in turn, a twin whose run stays high fails; a twin run not
#               judged is made again; three high twin runs fail on the lower
#               edge; the stand-in setting with another binary is refused. The
#               gate measures nothing unless each goes as predicted.
#
#               The states are those the model evaluates, in the order of the
#               work that makes each rank hold only what it needs (each holds the
#               reductions of the ones before it): memmodel.py --states lists
#               them and its header describes each. Each state is made of
#               items, one per commit (memmodel.py ITEMS): a tree between two
#               states names its state and the items of the next one it holds,
#               STATE+ITEM+..., and is graded on the model of those items.
#
#               Selftest (FUSS_MEMGATE_SELFTEST=1, or -S STATE): the same runs
#               graded against a later state: the previous binary must fail the
#               bounds of the next state that removes more than the tolerance
#               can hide. By default that state is the first one after the
#               binary's with a leg whose margin live(binary's state) - live(that
#               state) exceeds 2 tol; every such leg must lie above that state's
#               band (the lower end of its bracket above the band's upper end: a
#               leg below the band, or across an edge, is a miss), every leg must
#               pass the binary's own state, and the script exits 0 only then
#               (a run that fails every band cannot look RED). A RED leg whose
#               margin is within 1.5 x 2 tol is marked fragile: such a leg is
#               never the only evidence of a commit's reduction. -B STATE names the state the binary is in
#               (default: the code-state of test/memory-bounds.txt), so that a
#               commit's gate can show its parent's binary failing its new
#               bounds.
#               -g grades the runs an earlier invocation left in WORKDIR (no run,
#               no run made again or added, no byte comparison). -M names the MORPH tree
#               the binary was built with (MORPH_PATH; lib/MORPH by default):
#               the model sizes MORPH's types from its src/lib/base, as the
#               test TypeSizes does.
#===============================================================================
set -u

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
WORK="${TMPDIR:-/tmp}/fuss-memory-gate.$$"
BIN=""
GRADE_ONLY=0
BINSTATE=""
TARGET=""
while test $# -gt 0; do
  case $1 in
    -w | --work) WORK=$2; shift 2 ;;
    -b | --binary) BIN=$2; shift 2 ;;
    -g | --grade-only) GRADE_ONLY=1; shift ;;
    -B | --binary-state) BINSTATE=$2; shift 2 ;;
    -S | --selftest-state) TARGET=$2; shift 2 ;;
    -M | --morph) export FUSS_MORPH_TREE=$2; shift 2 ;;
    -h | --help) echo "usage: $0 -b FUSS_MPI_BINARY [-w WORKDIR] [-g] [-B STATE] [-S STATE] [-M MORPH_TREE]"; exit 1 ;;
    *) echo "unknown option: $1" >&2; exit 1 ;;
  esac
done
[ -n "$BIN" ] || { echo "needs -b FUSS_MPI_BINARY"; exit 1; }
STANDIN=${FUSS_MEMGATE_STANDIN:-}   # the rule's self-check: prepared poller files in place of the runs
[ -z "$STANDIN" ] || [ "$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN")" = "$ROOT/test/tools/memgate_rule_check.sh" ] ||
  { echo "FUSS_MEMGATE_STANDIN is the rule self-check's own setting; refused with a binary ($BIN)"; exit 1; }
[ -n "${I_MPI_ROOT:-}" ] || [ -n "$STANDIN" ] || { echo "needs I_MPI_ROOT (the Intel MPI of the mpi preset)"; exit 1; }
MPIRUN="${I_MPI_ROOT:-}/bin/mpirun"
[ "${FUSS_MEMGATE_SELFTEST:-0}" = 1 ] && [ -z "$TARGET" ] && TARGET=next
BOUNDS="$ROOT/test/memory-bounds.txt"
STATES=$(python3 -I "$ROOT/test/tools/memmodel.py" --states) || { echo "memmodel.py --states failed"; exit 1; }
STATE=$(sed -n 's/^# code-state = \([a-z+-]*\)$/\1/p' "$BOUNDS")
[ -n "$STATE" ] || { echo "no '# code-state = NAME' line in $BOUNDS"; exit 1; }
[ -n "$BINSTATE" ] || BINSTATE=$STATE
for s in "$STATE" "$BINSTATE" ${TARGET:+$TARGET}; do   # STATE+ITEM...: its state here, its items in memmodel.py
  [ "$s" = next ] || echo " $STATES " | grep -q " ${s%%+*} " || { echo "unknown state '$s' (the model's: $STATES)"; exit 1; }
done
for s in "$BINSTATE" ${TARGET:+$TARGET}; do   # the rows of a state between two states are those of its own tree only
  case "$s" in *+*) [ "$s" = "$STATE" ] || { echo "state $s: a state between two states has rows in its own tree only (this tree: $STATE)"; exit 1; } ;; esac
done
THRESHOLD=65536   # MALLOC_MMAP_THRESHOLD_ and MALLOC_TRIM_THRESHOLD_ of every run (the model's FIXED_THR)

mkdir -p "$WORK" || exit 1
EXE="$WORK/.bin/FUSS-mpi"
if [ "$GRADE_ONLY" = 0 ]; then
  if [ ! -f "$BIN" ] || [ ! -x "$BIN" ]; then echo "no FUSS executable at $BIN"; exit 1; fi
  mkdir -p "$WORK/.bin" && cp "$BIN" "$EXE" || exit 1
fi
[ -x "$EXE" ] || { echo "no binary in $WORK/.bin (grade only needs an earlier run)"; exit 1; }

THPSELF=$(python3 -I "$ROOT/test/tools/nothp.py" --selftest 2>&1) ||
  { echo "  FAIL  test/tools/nothp.py --selftest:"; echo "$THPSELF"; exit 1; }
if [ -z "$STANDIN" ]; then
  RULE=$(bash "$ROOT/test/tools/memgate_rule_check.sh" "$WORK/rule-check" 2>&1) ||
    { echo "  FAIL  test/tools/memgate_rule_check.sh (the rerun rule on stand-in runs):"; echo "$RULE"; exit 1; }
fi
if [ -n "$STANDIN" ]; then
  THP="stand-in runs ($STANDIN): no measurement"
elif [ "$GRADE_ONLY" = 0 ]; then
  THP=$(python3 -I "$ROOT/test/tools/nothp.py" --check 2>&1); rc=$?
  case $rc in
    0) ;;
    77) echo "$THP"; echo "the memory gate cannot measure on this host (huge pages cannot be turned off)"; exit 77 ;;
    *) echo "  FAIL  $THP"; exit 1 ;;
  esac
fi

echo "FUSS memory gate: every rank's private peak against the array model"
echo "  binary   : $EXE ($(md5sum "$EXE" | cut -c1-8))"
echo "  morph    : ${FUSS_MORPH_TREE:-$ROOT/lib/MORPH} (the types of its src/lib/base)"
echo "  state    : $STATE (the binary's: $BINSTATE)${TARGET:+; selftest against state $TARGET}"
echo "  work dir : $WORK"
[ "$GRADE_ONLY" = 0 ] && echo "  pages    : $THP (nothp.py --check)"
[ -z "$STANDIN" ] && echo "$RULE" | sed -n 's/^/  rule     : /p'
echo "  allocator: MALLOC_MMAP_THRESHOLD_ = MALLOC_TRIM_THRESHOLD_ = $THRESHOLD (every rank's environment checked)"
echo

# --- the cases: generated, split 4 x 4 ----------------------------------------
declare -A SPEC=([gate2d]="legacy 400 400 1" [gatet2]="type2 400 400 1" [gate3d]="legacy 64 64 64"
                 [tw2d]="legacy 16 16 1" [twt2]="type2 16 16 1" [tw3d]="legacy 16 16 16"
                 [gater2]="receding 400 400 1" [twr2]="receding 16 16 1")
CASES=(gate2d gatet2 gate3d gater2)
TWINS=(tw2d twt2 tw3d twr2)
fail=0
run_one() {  # run_one <case> <N> <tag>: one run of the case under memwrap, its files in runs/<case>.m<N>.<tag>/mem
  local c=$1 n=$2 t=$3 d="$WORK/runs/$1.m$2.$3" rc k=1 m=1 s
  if [ -d "$d" ]; then while [ -e "$d.prev$k" ]; do k=$((k+1)); done; mv "$d" "$d.prev$k"; m=$((k+1)); fi   # made again: the earlier kept
  mkdir -p "$d/OUTPUT" "$d/mem"
  if [ -n "$STANDIN" ]; then   # the m-th making of this run: its prepared files, else the case's default ones
    s="$STANDIN/$c.m$n.$t.$m"; [ -d "$s" ] || s="$STANDIN/$c.m$n.default"
    cp "$s"/* "$d/mem/" || { echo "  FAIL  $c at $n rank(s), run $t: no stand-in files ($s)"; return 1; }
    rank_checks "$d" "$n" "$c at $n rank(s), run $t" || exit 1
    return 0
  fi
  cp -r "$WORK/cases/$c/INPUT" "$WORK/cases/$c/input.ini" "$d/" || return 1
  ( cd "$d" && ulimit -s unlimited && export OMP_NUM_THREADS=1 KMP_STACKSIZE=100M &&
    export MALLOC_MMAP_THRESHOLD_=$THRESHOLD MALLOC_TRIM_THRESHOLD_=$THRESHOLD &&
    timeout 900 python3 -I "$ROOT/test/tools/nothp.py" "$MPIRUN" -np "$n" --map-by socket --bind-to socket \
      "$ROOT/test/tools/memwrap.sh" mem "$EXE" ) \
    > "$d/run.log" 2>&1
  rc=$?
  if [ $rc -ne 0 ] || grep -q "\[ERROR\]" "$d/run.log" || [ "$(ls "$d/mem"/hwm.* 2>/dev/null | wc -l)" != "$n" ] ||
     [ "$(ls "$d/mem"/pm.* 2>/dev/null | wc -l)" != "$n" ]; then
    echo "  FAIL  $c at $n rank(s), run $t: exit $rc$([ $rc -eq 124 ] && echo ', timed out') (see $d/run.log)"
    return 1
  fi
  rank_checks "$d" "$n" "$c at $n rank(s), run $t" || exit 1
}
rank_checks() {  # rank_checks <run dir> <N> <label>: every rank ran with huge pages off and the allocator's thresholds
  local r line pm
  for r in $(seq 0 $(($2 - 1))); do
    line=$(tr -s ' \t' ' ' < "$1/mem/thp.$r" 2>/dev/null)
    if [ "$line" != "THP_enabled: 0" ]; then
      echo "  FAIL  $3: rank $r reports '${line:-no thp.$r file}', not 'THP_enabled: 0': huge pages were not off for it"
      return 1
    fi
    pm=$(cat "$1/mem/pm.$r" 2>/dev/null)
    case " $pm " in
      *" mmap=$THRESHOLD trim=$THRESHOLD "*) ;;
      *) echo "  FAIL  $3: rank $r ran with '$(echo "$pm" | grep -o 'mmap=[^ ]* trim=[^ ]*')', not mmap=$THRESHOLD" \
              "trim=$THRESHOLD (MALLOC_MMAP_THRESHOLD_, MALLOC_TRIM_THRESHOLD_)"; return 1 ;;
    esac
  done
  [ -n "${THP_SHOWN:-}" ] || { echo "  pages    : $3, rank 0 as launched: $(tr -s ' \t' ' ' < "$1/mem/thp.0") (every rank of every run checked)"; THP_SHOWN=1; }
}
if [ "$GRADE_ONLY" = 0 ]; then
  rm -rf "$WORK/one" "$WORK/cases" "$WORK/runs"; mkdir -p "$WORK/one" "$WORK/cases" "$WORK/runs"
  [ -n "$STANDIN" ] || for c in "${TWINS[@]}" "${CASES[@]}"; do
    # shellcheck disable=SC2086
    python3 -I "$ROOT/test/tools/gen_memory_case.py" ${SPEC[$c]} "$WORK/one/$c" > "$WORK/one/$c.log" 2>&1 &&
      python3 -I "$ROOT/test/tools/split_blocks.py" "$WORK/one/$c" 4 4 "$WORK/cases/$c" >> "$WORK/one/$c.log" 2>&1 ||
      { echo "  FAIL  cannot generate $c (see $WORK/one/$c.log)"; exit 1; }
  done
  if [ -z "$STANDIN" ]; then
    python3 -I "$ROOT/test/tools/memmodel.py" --files > "$WORK/files.model" || { echo "  FAIL  memmodel.py --files"; exit 1; }
    while read -r c _ ic _ bc; do
      got="$(stat -c %s "$WORK/cases/$c/INPUT/ic.tec") $(stat -c %s "$WORK/cases/$c/INPUT/bc.txt")"
      [ "$got" = "$ic $bc" ] ||
        { echo "  FAIL  $c: ic.tec and bc.txt hold $got bytes, the model's read buffers count $ic $bc"; exit 1; }
    done < "$WORK/files.model"
    echo "  files    : the case files have the sizes the model counts (memmodel.py --files)"
  fi
  for c in "${TWINS[@]}"; do
    for n in 1 8; do for t in 1 2 3; do run_one "$c" "$n" "$t" || fail=$((fail+1)); done; done
  done
  for c in "${CASES[@]}"; do
    for n in 1 8; do run_one "$c" "$n" 1 || fail=$((fail+1)); done
  done
  [ "$fail" -eq 0 ] || { echo; echo "$fail run(s) FAILED"; exit 1; }
else
  # grading earlier runs: they too must have run with huge pages off and the allocator's thresholds on every rank
  for d in "$WORK"/runs/*.m[18].*; do
    case $d in *.prev[0-9]*) continue ;; esac      # the earlier making of a run made again: kept, not graded
    n=${d##*.m}; n=${n%%.*}
    rank_checks "$d" "$n" "$(basename "$d")" || exit 1
  done
fi

# --- the grading ---------------------------------------------------------------
python3 -I "$ROOT/test/tools/memmodel.py" --bounds "$STATE" > "$WORK/bounds.model" || { echo "  FAIL  memmodel.py --bounds"; exit 1; }
python3 -I "$ROOT/test/tools/memmodel.py" --gate "$STATE" > "$WORK/legs.model" || { echo "  FAIL  memmodel.py --gate"; exit 1; }
grade() {  # grade <mode>: rerun (the runs that cannot be judged), more (the case runs to add) or final (the verdicts)
python3 -I - "$1" "$WORK" "$BOUNDS" "$BINSTATE" "${TARGET:-}" "$STATES" <<'PY'
import os, sys, statistics
mode, work, bounds_file, binstate, target = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
ORDER = sys.argv[6].split()                          # the model's states, in order
for x in sorted({binstate, target} - {""}):         # a state between two (this tree's): after its state
    if "+" in x: ORDER.insert(ORDER.index(x.split("+")[0]) + 1, x)
MiB, U, PAGE = 1024.0, 4.0, 4.0 / 1024.0            # KiB -> MiB; U in MiB; a 4 KiB page in MiB
CASES = ("gate2d", "gatet2", "gate3d", "gater2")
TWIN = {"gate2d": "tw2d", "gatet2": "twt2", "gate3d": "tw3d", "gater2": "twr2"}
JUDGE = 0.25                                         # a bracket wider than JUDGE x tol is not judged
SCAP = U / 4                                         # a twin whose three runs spread more cannot give the floor

def bounds(path):
    out = {}
    for l in open(path):
        if l.startswith("#") or not l.strip(): continue
        c, n, cl, live, s = l.split()
        out[(c, int(n), cl, s)] = float(live)
    return out
committed, model = bounds(bounds_file), bounds(os.path.join(work, "bounds.model"))
legs = {}
for l in open(os.path.join(work, "legs.model")):
    c, n, cl, s, live, nmm = l.split()
    legs[(c, int(n), cl, s)] = (float(live), int(nmm))
states = [s for s in ORDER if any(k[3] == s for k in committed)]

def ranks(c, n, t):
    """per rank the fields of mempoll.py (sizes in MiB)"""
    out = []
    for r in range(n):
        f = dict(kv.split("=", 1) for kv in open(os.path.join(work, "runs", "%s.m%d.%s" % (c, n, t), "mem",
                                                              "pm.%d" % r)).read().split())
        fell = int(f["fell"])
        # where the fall was first seen: read only after a fall (the files of a poller without the field have fell=0
        # in every run made with this gate); a fall without it cannot be placed
        if fell and "fell_exit" not in f:
            sys.exit("pm.%d of %s.m%d.%s: the shared pages fell, and the file does not say where (no fell_exit): a "
                     "poller older than this script" % (r, c, n, t))
        fell_exit = int(f["fell_exit"]) if fell else 0
        # a rank not read at its exit: traced= tells a rank not traced from one whose exit stop was missed
        if not int(f["exit"]) and "traced" not in f:
            sys.exit("pm.%d of %s.m%d.%s: the rank was not read at its exit, and the file does not say whether it was "
                     "traced (no traced): a poller older than this script" % (r, c, n, t))
        out.append(dict(rank=r, lo=int(f["lo"]) / MiB, hi=int(f["hi"]) / MiB, shm=int(f["shm"]) / MiB,
                        tail=int(f["tail"]) / MiB, polls=int(f["polls"]), gap=float(f["gap_ms"]),
                        exit=int(f["exit"]), traced=int(f.get("traced", 1)), fell=fell, fell_exit=fell_exit))
    return out
def ctags(c, n):
    """the case's runs at N: 1, then 2 and 3 when added (runs/<case>.m<N>.<tag>, the reason of an added run in its
    file cause); a twin's runs are 1, 2, 3, a twin run made again leaving its earlier makings beside it (<run>.prev1,
    .prev2), not graded"""
    return sorted(int(x.rsplit(".", 1)[1]) for x in os.listdir(os.path.join(work, "runs"))
                  if x.startswith("%s.m%d." % (c, n)) and x.rsplit(".", 1)[1].isdigit())
def remade(c, n, t):
    """how many times the twin run was made again: the earlier makings it left"""
    p = "%s.m%d.%d.prev" % (c, n, t)
    return sum(1 for x in os.listdir(os.path.join(work, "runs")) if x.startswith(p) and x[len(p):].isdigit())
BUDGET = 2                   # case runs added per case and N, for a leg above its band or with no judged run
def extra(c, n):
    """the case's runs at N beyond its first"""
    return len(ctags(c, n)) - 1
def cause(c, n, t):
    """why an added case run was made (written when it was added)"""
    p = os.path.join(work, "runs", "%s.m%d.%d" % (c, n, t), "cause")
    return open(p).read().strip() if os.path.exists(p) else "(no reason recorded)"
def why_not_whole(r):
    """why a rank's bracket cannot place its peak ("" when it can)"""
    if r["fell"] and not r["fell_exit"]:
        return "rank %d's shared pages fell before its exit reading (the polls bound no peak after that)" % r["rank"]
    if r["tail"] > 0:
        return "rank %d's resident set rose after its shared pages fell" % r["rank"]
    if r["lo"] > r["hi"]:
        return "rank %d's private set at a poll lies above its bracket's upper end" % r["rank"]
    return ""
def cls(c, n, t, cl):
    """the class's bracket [lo, hi], its shared pages, whether every rank of it can be placed (why not), the ranks
    not read at their exit (polled only: graded on the polled bracket) and those whose shared pages fell"""
    rs = ranks(c, n, t); rs = rs[:1] if cl == "root" else rs[1:]
    why = [w for w in (why_not_whole(r) for r in rs) if w]
    return dict(lo=max(r["lo"] for r in rs), hi=max(r["hi"] for r in rs), shm=max(r["shm"] for r in rs),
                whole=not why, why="; ".join(why), gap=max(r["gap"] for r in rs), n=len(rs),
                untraced=[r["rank"] for r in rs if not r["exit"] and not r["traced"]],
                missed=[r["rank"] for r in rs if not r["exit"] and r["traced"]], fell=[r["rank"] for r in rs if r["fell"]])
def ccls(c, n, cl, tl):
    """the class over the case's runs the tolerance tl can judge: each rank's minimum over them, of the lower and of
    the upper end apart (the runs scatter a little either way and jump only upward), then root = rank 0, other = the
    largest of ranks 1..N-1; the rank and run that gave the class's ends; every run's class (cls), judged or not, for
    the notes. With no judged run the minima are over every run, the leg not judged."""
    tags = ctags(c, n); per = dict((t, ranks(c, n, t)) for t in tags)
    runs = dict((t, cls(c, n, t, cl)) for t in tags)
    ok = [t for t in tags if judged(runs[t], tl)]
    use = ok or tags
    rs = [0] if cl == "root" else list(range(1, n))
    mins = []
    for r in rs:
        tlo = min(use, key=lambda t: (per[t][r]["lo"], t)); thi = min(use, key=lambda t: (per[t][r]["hi"], t))
        mins.append((per[tlo][r]["lo"], r, tlo, per[thi][r]["hi"], thi))
    lo = max(mins, key=lambda x: (x[0], -x[1])); hi = max(mins, key=lambda x: (x[3], -x[1]))
    rl = [runs[t] for t in tags]
    return dict(lo=lo[0], hi=hi[3], lo_from=(lo[1], lo[2]), hi_from=(hi[1], hi[4]), mins=mins, per=per, rs=rs,
                runs=runs, tags=tags, ok=ok, judged=bool(ok), shm=max(m["shm"] for m in rl),
                gap=max(m["gap"] for m in rl), n=rl[0]["n"],
                untraced=sorted(set(r for m in rl for r in m["untraced"])),
                missed=sorted(set(r for m in rl for r in m["missed"])), fell=sorted(set(r for m in rl for r in m["fell"])))
def runs_text(c, n, m):
    """the leg's case runs, in words: "runs: 1", or each added run's reason; the runs left out of this leg (not
    judged here); the twin's runs made again"""
    t = "runs: %d" % len(m["tags"])
    if len(m["tags"]) > 1:
        t += " (" + "; ".join("run %d: %s" % (x, cause(c, n, x)) for x in m["tags"][1:]) + ")"
    out = [x for x in m["tags"] if x not in m["ok"]] if m["ok"] else []
    if out:
        t += "; left out, not judged here: run(s) %s" % ", ".join(str(x) for x in out)
    return t + "; twin runs made again %d" % sum(remade(TWIN[c], n, x) for x in (1, 2, 3))
def per_run(c, n, m, tl):
    """with more than one case run: each rank's bracket per run (its folder named), then the minima graded"""
    out = []
    for t in m["tags"]:
        rr = m["per"][t]
        out.append("        run %d (runs/%s.m%d.%d)%s: %s" % (t, c, n, t, "" if t in m["ok"] else
                   ", NOT JUDGED here (%s)" % nj_why(m["runs"][t], tl),
                   ", ".join("rank %d [%.2f, %.2f]" % (r, rr[r]["lo"], rr[r]["hi"]) for r in m["rs"])))
    out.append("        graded, each rank's minima over run(s) %s: %s" % (", ".join(str(t) for t in (m["ok"] or m["tags"])),
               ", ".join("rank %d [%.2f, %.2f] (lower end from run %d, upper from run %d)" % (r, lo, hi, tlo, thi)
                         for (lo, r, tlo, hi, thi) in m["mins"])))
    return out
def reading(m):
    """the leg's instrument, in words: every rank read at its exit, or the ranks polled only; the shared pages' fall"""
    parts = ([("not traced: rank(s) %s" % ", ".join(str(r) for r in m["untraced"]))] if m["untraced"] else []) + \
            ([("traced, exit stop missed: rank(s) %s" % ", ".join(str(r) for r in m["missed"]))] if m["missed"] else [])
    t = "read at exit: %s" % ("all %d" % m["n"] if not parts else "; ".join(parts) + ", graded on the polled bracket")
    return t + ("; shared pages fell: rank(s) %s" % ", ".join(str(r) for r in m["fell"]) if m["fell"] else
                "; shared pages fell: none")

def line(ok, text):
    print("  %s  %s" % ("PASS" if ok else "FAIL", text))
    return 0 if ok else 1

# the floor and the noise, from the twins (each twin's model in the binary's state)
F, spread, twinruns, tspread = {}, {}, {}, {}
for c in CASES:
    tw = TWIN[c]
    for n in (1, 8):
        for cl in (("root",) if n == 1 else ("root", "other")):
            runs = [cls(tw, n, t, cl) for t in (1, 2, 3)]
            twinruns[(c, n, cl)] = runs
            tspread[(c, n, cl)] = max(r["hi"] for r in runs) - min(r["hi"] for r in runs)
            spread[n] = max(spread.get(n, 0.0), tspread[(c, n, cl)])
            live = legs[(tw, n, cl, binstate)][0]
            F[(c, n, cl)] = (statistics.median(r["lo"] for r in runs) - live,
                             statistics.median(r["hi"] for r in runs) - live)
CLASSES = sorted(F)          # (case, N, class)

def tol(k, s): return PAGE * legs[k + (s,)][1] + spread[k[1]] + U
def judged(m, t): return m["whole"] and m["hi"] - m["lo"] <= JUDGE * t
def nj_why(m, t):
    """why one run's class bracket is not judged: wider than the tolerance allows, or a rank it cannot place"""
    return ("bracket %.2f MiB wide, tol/4 %.2f" % (m["hi"] - m["lo"], JUDGE * t)) if m["whole"] else m["why"]

if mode == "rerun":          # the twin runs that cannot be judged, or that spread too far, each made again twice at most
    seen = set()
    for k in CLASSES:
        c, n, cl = k; t = tol(k, binstate)
        for case, tag, m in [(TWIN[c], i + 1, r) for i, r in enumerate(twinruns[k])]:
            if not judged(m, t) and (case, n, tag) not in seen and remade(case, n, tag) < 2:
                seen.add((case, n, tag))
                print("%s %d %d %d %s" % (case, n, tag, remade(case, n, tag) + 1, nj_why(m, t)))
        if tspread[k] > SCAP:    # the twin's highest run (the first of equal ones): such a spread is an upward jump
            runs = twinruns[k]
            i = max(range(3), key=lambda i: (runs[i]["hi"], -i))
            if (TWIN[c], n, i + 1) not in seen and remade(TWIN[c], n, i + 1) < 2:
                seen.add((TWIN[c], n, i + 1))
                print("%s %d %d %d the twin's three runs spread by %.3f MiB at %s (more than U/4 = %.3f): the highest of the "
                      "three" % (TWIN[c], n, i + 1, remade(TWIN[c], n, i + 1) + 1, tspread[k], cl, SCAP))
    sys.exit(0)

def band(s):
    """every leg against state s's band: (ok, the class over the case's runs, band's lower and upper edge, judged)"""
    res = {}
    for k in CLASSES:
        c, n, cl = k
        m = ccls(c, n, cl, tol(k, binstate)); t = tol(k, s); live = committed[k + (s,)]
        a, b = F[k][0] + live - t, F[k][1] + live + t
        # a run left out for its width alone still bounds its peak: wholly below the band it is a deficit
        m["low"] = [x for x in m["tags"] if x not in m["ok"] and m["runs"][x]["whole"] and m["runs"][x]["hi"] < a]
        j = m["judged"]; ok = j and not m["low"] and a <= m["lo"] and m["hi"] <= b
        res[k] = (ok, m, a, b, j)
    return res
if mode == "more":           # a case run added while a leg of it has no judged run or lies above its own state's band
    res = band(binstate)
    for c in CASES:
        for n in (1, 8):
            if extra(c, n) >= BUDGET: continue
            up, nj = [], []
            for k in [k for k in CLASSES if k[:2] == (c, n)]:
                ok, m, a, b, j = res[k]
                if m["low"]: continue    # a run below the band fails the leg: no run can lift it
                if not j:
                    nj.append("%s not judged in run(s) %s (%s)" % (k[2], ", ".join(str(t) for t in m["tags"]),
                              "; ".join(nj_why(m["runs"][t], tol(k, binstate)) for t in m["tags"])))
                elif m["hi"] > b:
                    up.append("rank %d (%s) above the band by %.2f MiB on its minimum over run(s) %s" % (
                        m["hi_from"][0], k[2], m["hi"] - b, ", ".join(str(t) for t in m["ok"])))
            if up or nj:
                print("%s %d %d %s" % (c, n, len(ctags(c, n)) + 1, "; ".join(up + nj)))
    sys.exit(0)

tstate = None
def red_legs(s): return [k for k in CLASSES if committed[k + (binstate,)] - committed[k + (s,)] > 2 * tol(k, s)]
if target == "next":
    for s in states[states.index(binstate) + 1:]:
        if red_legs(s):
            tstate = s; break
    if tstate is None:
        print("  SELFTEST FAIL: no state after %s has a leg the gate can resolve" % binstate); sys.exit(1)
elif target != "":
    tstate = target

# the committed bounds against the model of this tree, in every state of the model (a stale line of a state not graded
# here fails too: every bound of the file is the model's)
bad = 0
for s in ORDER:
    keys = sorted(k for k in model if k[3] == s)
    drift = [k for k in keys if k not in committed or abs(committed[k] - model[k]) > 0.05]
    drift += [k for k in committed if k[3] == s and k not in model]
    bad += line(bool(keys) and not drift, "the committed bounds of state %s are the model of this tree (%d legs%s)"
                % (s, len(keys), "" if not drift else "; differ: " + ", ".join("%s N=%d %s" % k[:3] for k in drift[:4])))
print("  floor F (MiB, [F_lo, F_hi]): " + ", ".join("%s N=%d %s [%.1f, %.1f]" % (k + F[k]) for k in CLASSES))
print("  spread s(N) of the twins (MiB; each twin's at most U/4 = %.2f): " % SCAP
      + ", ".join("N=%d %.2f" % (n, spread[n]) for n in sorted(spread)))
nj = 0
for k in CLASSES:
    for i, r in enumerate(twinruns[k]):
        if not judged(r, tol(k, binstate)):
            nj += line(False, "%s N=%d %s twin run %d: not judged (bracket [%.2f, %.2f]%s)" % (TWIN[k[0]], k[1], k[2], i + 1,
                       r["lo"], r["hi"], "" if r["whole"] else ": " + r["why"]))
    if tspread[k] > SCAP:
        nj += line(False, "%s N=%d %s: the twin's three runs spread by %.3f MiB, more than U/4 = %.3f MiB: the floor "
                   "cannot be measured" % (TWIN[k[0]], k[1], k[2], tspread[k], SCAP))
bad += nj

def grade(s, show):
    res = band(s)
    for k in CLASSES:
        c, n, cl = k
        ok, m, a, b, j = res[k]; t = tol(k, s); live = committed[k + (s,)]
        if show:
            tw = twinruns[k]
            line(ok, "%s N=%d %-5s private [%.1f, %.1f] MiB (width %.2f) in [%.1f, %.1f]%s (F [%.1f, %.1f], tol %.1f = "
                 "g %.1f + s %.2f + U %.1f, model %.1f, state %s; shared %.1f MiB, twin's %.1f; %s; %s)"
                 % (c, n, cl, m["lo"], m["hi"], m["hi"] - m["lo"], a, b, ("" if j or m["low"] else
                    ": NOT JUDGED (no run of the leg can be judged: %s)" % "; ".join(
                        "run %d %s" % (x, nj_why(m["runs"][x], tol(k, binstate))) for x in m["tags"])) + "".join(
                    ": run %d below the band (not judged for its width, its upper end below the edge)" % x
                    for x in m["low"]),
                    F[k][0], F[k][1], t, PAGE * legs[k + (s,)][1], spread[n], U, live, s, m["shm"],
                    statistics.median(r["shm"] for r in tw), reading(m), runs_text(c, n, m)))
            if len(m["tags"]) > 1:
                for l in per_run(c, n, m, tol(k, binstate)): print(l)
    return res

cur = grade(binstate, True)
own = sum(1 for v in cur.values() if not v[0])
multi = sum(1 for k in CLASSES if len(cur[k][1]["tags"]) > 1)
added = [cause(c, n, t) for c in CASES for n in (1, 8) for t in ctags(c, n)[1:]]
above = sum(1 for x in added if "above the band" in x)
counts = ("case runs repeated: %d of %d legs (runs added: %d above the band, %d for a run not judged); twin runs made "
          "again: %d" % (multi, len(CLASSES), above, len(added) - above,
                         sum(remade(TWIN[c], n, t) for c in CASES for n in (1, 8) for t in (1, 2, 3))))
print("  " + counts)
open(os.path.join(work, "counts.txt"), "w").write(counts + "\n")
if tstate is None:
    bad += own
    sys.exit(1 if bad else 0)

# selftest: the same runs against a later state; the legs whose margin exceeds 2 tol must lie above its band there,
# and the runs must pass their own state (a run that fails every band would otherwise look RED)
red = red_legs(tstate)
print("  (the lines above grade state %s: each must pass for the selftest too)" % binstate)
print("  selftest against state %s: %d leg(s) predicted RED (margin live(%s) - live(%s) > 2 tol): %s"
      % (tstate, len(red), binstate, tstate, ", ".join("%s N=%d %s" % k for k in red)))
res = grade(tstate, False)
miss, nfrag = 0, 0
for k in CLASSES:
    ok, m, a, b, j = res[k]
    mg = committed[k + (binstate,)] - committed[k + (tstate,)]
    if k in red:            # predicted above the band: the binary holds what the later state frees
        if not j: tag = "NOT JUDGED (predicted RED)"
        elif m["lo"] > b: tag = "RED as predicted (above the band)"
        elif m["hi"] < a: tag = "BELOW the band (predicted above it)"
        elif ok: tag = "NOT RED (in the band; predicted above it)"
        else: tag = "NOT RED (across the band's %s edge; predicted above it)" % ("upper" if m["hi"] > b else "lower")
        if mg < 1.5 * 2 * tol(k, tstate):
            tag += ", fragile (margin within 1.5 x 2 tol)"
            nfrag += 1
        miss += not (j and m["lo"] > b)
    else:
        tag = "fails (not predicted)" if not ok else "passes"
    print("  SELFTEST  %s N=%d %-5s private [%.1f, %.1f] MiB vs state %s [%.1f, %.1f] (margin %.1f, 2 tol %.1f): %s"
          % (k + (m["lo"], m["hi"], tstate, a, b, mg, 2 * tol(k, tstate), tag)))
if miss or not red or bad or own:
    print("  SELFTEST FAIL: %d of %d predicted RED leg(s) not above the band%s%s" % (miss, len(red),
          "; %d leg(s) fail the binary's own state %s" % (own, binstate) if own else "",
          "; the committed bounds are not the model of this tree, or a twin cannot give the floor" if bad else ""))
    sys.exit(1)
print("  SELFTEST PASS: %d legs RED as predicted%s" % (len(red), "" if nfrag < len(red) else
      "; every one fragile: not by itself the evidence of the reduction"))
sys.exit(0)
PY
}
# the twin runs the instrument could not place well enough, or that spread too far, are made again, each twice at
# most (the count read from the earlier makings they left); then a case run is added while a leg of it has no judged
# run or lies above its own state's upper edge, 3 runs of a case at N at most; every new run is graded with the others
if [ "$GRADE_ONLY" = 0 ]; then
  while :; do
    while :; do
      grade rerun > "$WORK/rerun.list" || { echo "  FAIL  the grading could not read the runs"; exit 1; }
      [ -s "$WORK/rerun.list" ] || break
      while read -r c n t m why; do
        echo "  again    : $c at $n rank(s), run $t ($why), time $m of 2"
        run_one "$c" "$n" "$t" || { echo; echo "run FAILED"; exit 1; }
      done < "$WORK/rerun.list"
    done
    grade more > "$WORK/more.list" || { echo "  FAIL  the grading could not read the runs"; exit 1; }
    [ -s "$WORK/more.list" ] || break
    while read -r c n t why; do
      echo "  more     : $c at $n rank(s), case run $t ($why)"
      run_one "$c" "$n" "$t" || { echo; echo "run FAILED"; exit 1; }
      printf '%s\n' "$why" > "$WORK/runs/$c.m$n.$t/cause" || exit 1
    done < "$WORK/more.list"
  done
fi
rm -f "$WORK/counts.txt"
grade final
grc=$?
[ -n "$TARGET" ] && exit $grc
[ $grc -eq 0 ] || fail=$((fail+1))
counts=$(cat "$WORK/counts.txt" 2>/dev/null) || counts="(no count: the grading stopped before the legs)"
if [ "$GRADE_ONLY" = 1 ] || [ -n "$STANDIN" ]; then   # the byte comparison makes runs of its own: not with -g nor stand-ins
  echo; echo "$counts"
  [ "$fail" -eq 0 ] && { echo "memory gate passed (${STANDIN:+stand-in runs, }grading only)"; exit 0; }
  echo "memory gate FAILED (${STANDIN:+stand-in runs, }grading only)"; exit 1
fi

# --- byte identity: the 8-rank outputs against the 1-rank outputs -------------------------------------
if bash "$ROOT/test/run_mpi_gate.sh" -b "$EXE" -w "$WORK/bytes" -c "$WORK/cases/gate2d:8" -c "$WORK/cases/gatet2:8" \
     -c "$WORK/cases/gate3d:8" -c "$WORK/cases/gater2:8" > "$WORK/bytes.log" 2>&1; then
  grep -E "PASS|FAIL" "$WORK/bytes.log" | grep -v "MPI tags"
else
  grep -E "PASS|FAIL" "$WORK/bytes.log" | grep -v "MPI tags"
  echo "  FAIL  the 8-rank outputs differ from the 1-rank ones (see $WORK/bytes.log)"
  fail=$((fail+1))
fi

echo
echo "$counts"
if [ "$fail" -eq 0 ]; then
  echo "memory gate passed"
else
  echo "memory gate FAILED"
  exit 1
fi
