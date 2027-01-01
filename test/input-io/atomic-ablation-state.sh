#!/bin/bash
# AtomicAblationState: the restart state of the ablating walls, OUTPUT/bc306-state.dat, rewritten whole at every output,
# follows atomic-output as the field, wall and diagnostic files do (AtomicOutput): written under the temporary name
# bc306-state.part.dat and renamed over the old file with true (synced first) and nosync, in place with false. Base case:
# pyrolysis/ablation/demo_base (one receding 306 face row, 5 steps, one output at the end). A folder at the temporary
# name makes a write through it fail.
#   clean-start: a temporary file of the state that a stopped run left (bc306-state.part.dat, bc306-state.dat.part) is
#     removed at the start of a run, before its input is checked; other files of OUTPUT/ stay. Fails without the stem
#     bc306-state in Clean_Output_Parts.
#   through-temporary-<true|nosync>: with a folder at OUTPUT/bc306-state.part.dat the write of the state stops the run
#     (exit 1, " [ERROR] ablating wall: cannot open OUTPUT/bc306-state.part.dat"), and no state file is left.
#     in-place-false: the same folder, atomic-output = false: the run ends with exit 0 and the state file written.
#     Fail when the mode is ignored (every value written in place, or every value through the temporary name).
#   same-bytes: runs with true, nosync and false give the same bc306-state.dat byte for byte, and no temporary file is
#     left. Fails when the rename is skipped (no state file under its name, the temporary file left).
#   A restart from a state written with true (the default) is what Gate_Restart checks (run_restart_gate.sh: the
#   ablating-wall cases seb_closure, ATC22, coupled307/run307, the face state of bc306-state.dat column by column).
#   usage: atomic-ablation-state.sh <FUSS binary> <work folder>
BIN=$(readlink -f "$1"); WORK=$(readlink -m "$2"); source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

STATE=OUTPUT/bc306-state.dat
PART=OUTPUT/bc306-state.part.dat
base() { prep pyrolysis/ablation/demo_base "$WORK/$1"; }

# leftovers removed at the start, before the input is checked
LEFT=(bc306-state.part.dat bc306-state.dat.part)
KEEP=(bc306-state.dat bc306-notes.txt other.part.dat)
d="$WORK/clean-start"; base clean-start
for f in "${LEFT[@]}" "${KEEP[@]}"; do echo x > "$d/OUTPUT/$f"; done
setkey "$d" ini-error maybe FUSS-IO; run "$d"
left=0; for f in "${LEFT[@]}"; do [[ -e $d/OUTPUT/$f ]] && left=$((left + 1)); done
kept=0; for f in "${KEEP[@]}"; do [[ -e $d/OUTPUT/$f ]] && kept=$((kept + 1)); done
if [[ $(code "$d") == 1 ]] && grep -q 'ini-error must be one of' "$d/run.log" && [[ $left == 0 && $kept == ${#KEEP[@]} ]]
then case_result clean-start 0 "a run stopped at its input check removed ${#LEFT[@]} temporary files of the state, kept $kept others"
else case_result clean-start 1 "exit $(code "$d"), $left of ${#LEFT[@]} temporary files left, $kept of ${#KEEP[@]} others kept"; fi

# a folder at the temporary name: true and nosync write through it (the run stops), false writes in place
for mode in true nosync false; do
  d="$WORK/blocked-$mode"; base "blocked-$mode"; setkey "$d" atomic-output "$mode" FUSS-IO; mkdir "$d/$PART"; run "$d"
  if [[ $mode == false ]]; then
    if [[ $(code "$d") == 0 && -f $d/$STATE ]]; then case_result in-place-false 0 "exit 0 past the folder, the state written"
    else case_result in-place-false 1 "exit $(code "$d"), state file $([[ -f $d/$STATE ]] && echo written || echo missing)"; fi
  else
    if [[ $(code "$d") == 1 && ! -e $d/$STATE ]] \
       && grep -qxF " [ERROR] ablating wall: cannot open $PART" "$d/run.log"; then
      case_result "through-temporary-$mode" 0 "exit 1 at the write of the state, through $PART"
    else
      case_result "through-temporary-$mode" 1 "exit $(code "$d"), state file $([[ -e $d/$STATE ]] && echo present || echo absent), $(grep -m1 'ablating wall' "$d/run.log")"
    fi
  fi
done

# the same bytes whatever the mode, no temporary file left
ok=1; detail=""
for mode in true nosync false; do
  d="$WORK/bytes-$mode"; base "bytes-$mode"; setkey "$d" atomic-output "$mode" FUSS-IO; run "$d"
  [[ $(code "$d") == 0 && -f $d/$STATE && ! -e $d/$PART ]] || { ok=0; detail="$detail $mode: exit $(code "$d"), state $([[ -f $d/$STATE ]] && echo present || echo absent), temporary $([[ -e $d/$PART ]] && echo left || echo absent);"; }
done
for mode in nosync false; do
  cmp -s "$WORK/bytes-true/$STATE" "$WORK/bytes-$mode/$STATE" || { ok=0; detail="$detail $mode differs from true;"; }
done
if [[ $ok == 1 ]]; then case_result same-bytes 0 "true, nosync, false: one bc306-state.dat ($(wc -l < "$WORK/bytes-true/$STATE") lines), no temporary file"
else case_result same-bytes 1 "${detail# }"; fi

finish
