#!/bin/bash
# AtomicOutput: the field, wall and diagnostic outputs replace the previous files only with complete ones (atomic-output of
# [FUSS-IO]): ORION writes each output under a temporary name (field.part.tec for field.tec, field.part.vtm for field.vtm) and
# renames it over the old file; true syncs it first, nosync does not, false writes in place. Base case: temperature_Plate
# (60 x 40, steady, walls), 5 iterations. A folder at the temporary name of an output makes it unwritable.
#   unwritable-<format>: after a run of 5 iterations, a run of 7 with folders at the three temporary names prints for each
#     output " [WARNING] OUTPUT/<name>.<tec|vtm> was not written (status <n>): disk full, quota or permission?" (the whole
#     line), ends with exit code 0
#     at iteration 7, and leaves the files of the first run byte for byte, no file more (Tecplot ASCII, vtk raw: the .vtm and
#     the block files it lists; the block files of the new set are removed);
#   nosync: the same with atomic-output = nosync writes through the temporary names too: the three warnings;
#   in-place-<format>: with atomic-output = false the outputs are written past the folders, no warning, the bytes of the
#     default in an empty OUTPUT/;
#   default-*: FUSS_atomic_default (hydra sets it before the set-up) is the value of a run whose input.ini does not hold
#     atomic-output, and the key of input.ini wins over it (the driver unit/atomic_default_check.f90);
#   reread-*: a reading of input.ini during the run (the driver again) keeps the value of FUSS_atomic_default where the
#     file has no key, and takes the key of the file read again;
#   clean-start: the temporary files that a stopped run left in OUTPUT/ (field, wall, diagnostic, every level and number, every
#     format) are removed at the start of a run, before its input is checked: a run stopped by an error of input.ini removes
#     them and leaves the other files;
#   clean-end: temporary names that appear during a vtk run (made by a mkdir put first on the PATH, which FUSS calls before
#     each vtk output) are removed at the normal end of the run;
#   refused: atomic-output = yes stops the run at set-up with exit code 1, the message of the registry, no solution.
#   usage: atomic-output.sh <FUSS binary> <work folder> <atomic_default_check binary>
BIN=$(readlink -f "$1"); WORK=$(readlink -m "$2"); DRIVER=$(readlink -m "$3"); source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

plate() { prep steady-state/temperature_Plate "$WORK/$1"; setkey "$WORK/$1" iter-threshold "${2:-5}"; }
# outputs <dir>: the output files of OUTPUT/ with their md5, the residual history (rewritten by every run) left out
outputs() { (cd "$1/OUTPUT" && find . -type f ! -name residual-history.dat | LC_ALL=C sort | xargs -r md5sum); }
temporary() { echo "$1/OUTPUT/field.part.$2 $1/OUTPUT/wall.part.$2 $1/OUTPUT/diagnostic.part.$2"; }
WARNING_RE=' \[WARNING\] [^ ]+ was not written \(status [1-9][0-9]*\): disk full, quota or permission\?$'
# nwarn <log>: the warnings of a failed output; nwarn3 <log> <extension>: 1 when the three outputs each have theirs, the
# whole line naming its file (OUTPUT/field.tec, OUTPUT/wall.tec, OUTPUT/diagnostic.tec for the extension tec)
nwarn() { grep -cE "$WARNING_RE" "$1"; }
nwarn3() {
  local o
  for o in field wall diagnostic; do
    grep -qxE " \[WARNING\] OUTPUT/$o\.$2 was not written \(status [1-9][0-9]*\): disk full, quota or permission\?" "$1" \
      || { echo 0; return; }
  done
  echo 1
}
last_iteration() { awk 'NF > 0 && $1 ~ /^[0-9]+$/ {n = $1} END {print n + 0}' "$1/OUTPUT/residual-history.dat"; }

# unwritable outputs: the warning, the run goes on, the previous files stay
for fmt in "tecplot ascii" "vtk raw"; do
  tag=${fmt// /-}; ext=tec; [[ $fmt == vtk* ]] && ext=vtm; d="$WORK/unwritable-$tag"
  plate "unwritable-$tag"; setkey "$d" sol-format "$fmt" FUSS-IO
  run "$d"; cp "$d/run.log" "$d/first.log"; c1=$(code "$d"); w1=$(nwarn "$d/first.log")
  outputs "$d" > "$d/before.md5"
  mkdir $(temporary "$d" $ext)
  setkey "$d" iter-threshold 7; run "$d"; c2=$(code "$d")
  n=$(nwarn "$d/run.log"); all=$(nwarn3 "$d/run.log" $ext); last=$(last_iteration "$d")
  outputs "$d" | cmp -s - "$d/before.md5" && kept=1 || kept=0
  if [[ $c1 == 0 && $w1 == 0 && $c2 == 0 && $n == 3 && $all == 1 && $last == 7 && $kept == 1 ]]; then
    case_result "unwritable-$tag" 0 "3 warnings naming OUTPUT/<output>.$ext, exit 0 at iteration 7, the $(wc -l < "$d/before.md5") files of the first run kept"
  else
    case_result "unwritable-$tag" 1 "exit $c1/$c2, warnings $w1/$n (each output named OUTPUT/<output>.$ext: $all; $(grep -m1 'was not written' "$d/run.log")), last iteration $last, files kept $kept"
  fi
done

# nosync: through the temporary names
d="$WORK/nosync"; plate nosync; setkey "$d" atomic-output nosync FUSS-IO; mkdir $(temporary "$d" tec); run "$d"
n=$(nwarn "$d/run.log"); all=$(nwarn3 "$d/run.log" tec)
if [[ $(code "$d") == 0 && $n == 3 && $all == 1 ]]; then case_result nosync 0 "3 warnings naming OUTPUT/<output>.tec"
else case_result nosync 1 "exit $(code "$d"), $n warnings (each output named OUTPUT/<output>.tec: $all)"; fi

# atomic-output = false: in place, the bytes of the default
for fmt in "tecplot ascii" "vtk raw"; do
  tag=${fmt// /-}; ext=tec; [[ $fmt == vtk* ]] && ext=vtm; r="$WORK/reference-$tag"; d="$WORK/in-place-$tag"
  plate "reference-$tag"; setkey "$r" sol-format "$fmt" FUSS-IO; run "$r"
  plate "in-place-$tag"; setkey "$d" sol-format "$fmt" FUSS-IO; setkey "$d" atomic-output false FUSS-IO
  mkdir $(temporary "$d" $ext); run "$d"
  outputs "$r" > "$r/reference.md5"
  outputs "$d" | cmp -s - "$r/reference.md5" && same=1 || same=0
  n=$(nwarn "$d/run.log")
  if [[ $(code "$r") == 0 && $(code "$d") == 0 && $n == 0 && $same == 1 && -s $r/reference.md5 ]]; then
    case_result "in-place-$tag" 0 "no warning, the $(wc -l < "$r/reference.md5") files of the default byte for byte"
  else case_result "in-place-$tag" 1 "exit $(code "$r")/$(code "$d"), $n warnings, same files $same"; fi
done

# the default of the program that runs FUSS
default_case() {  # default_case <name> <FUSS_atomic_default> <atomic-output of input.ini or -> <expected>
  local d="$WORK/$1" got
  plate "$1"; [[ $3 != - ]] && setkey "$d" atomic-output "$3" FUSS-IO
  got=$(cd "$d" && "$DRIVER" "$2" 2>&1 | awk '$1 == "atomic-output" {print $2}')
  if [[ $got == "$4" ]]; then case_result "$1" 0 "default $2, key $3: $got"
  else case_result "$1" 1 "default $2, key $3: '$got', expected $4 ($DRIVER)"; fi
}
default_case default-false  false  -      false
default_case default-nosync nosync -      nosync
default_case default-key    false  true   true
default_case default-key2   true   nosync nosync

# a reading of input.ini during the run: the first reading without the key, the second with the key or without it
reread_case() {  # reread_case <name> <FUSS_atomic_default> <atomic-output of the file read again or -> <expected>
  local d="$WORK/$1" out first again
  plate "$1"; [[ $3 != - ]] && setkey "$d" atomic-output "$3" FUSS-IO
  cp "$d/input.ini" "$d/second.ini"; delkey "$d" atomic-output
  out=$(cd "$d" && "$DRIVER" "$2" second.ini 2>&1)
  first=$(awk '$1 == "atomic-output" {print $2}' <<< "$out"); again=$(awk '$1 == "atomic-output-reread" {print $2}' <<< "$out")
  if [[ $first == "$2" && $again == "$4" ]]; then case_result "$1" 0 "default $2, read again with key $3: $again"
  else case_result "$1" 1 "default $2, read again with key $3: '$first' then '$again', expected $2 then $4 ($DRIVER)"; fi
}
reread_case reread-nokey nosync -     nosync
reread_case reread-key   nosync false false

# leftovers removed at the start, before the input is checked
LEFT=(field.part.tec field.part.vtm field3.part.vtm field-level2.part.szplt field-prolongated.part.tec wall.part.tec
      wall-level2.part.vtm diagnostic.part.szplt diagnostic4.part.tec)
KEEP=(field.tec field.tec.part2 fieldnotes.txt other.part.tec vtk/fieldBlock1.vts)
d="$WORK/clean-start"; plate clean-start; mkdir -p "$d/OUTPUT/vtk"
for f in "${LEFT[@]}" "${KEEP[@]}"; do echo x > "$d/OUTPUT/$f"; done
setkey "$d" ini-error maybe FUSS-IO; run "$d"
left=0; for f in "${LEFT[@]}"; do [[ -e $d/OUTPUT/$f ]] && left=$((left + 1)); done
kept=0; for f in "${KEEP[@]}"; do [[ -e $d/OUTPUT/$f ]] && kept=$((kept + 1)); done
if [[ $(code "$d") == 1 ]] && grep -q 'ini-error must be one of' "$d/run.log" && [[ $left == 0 && $kept == ${#KEEP[@]} ]]; then
  case_result clean-start 0 "a run stopped at its input check removed ${#LEFT[@]} temporary files, kept $kept others"
else case_result clean-start 1 "exit $(code "$d"), $left of ${#LEFT[@]} temporary files left, $kept of ${#KEEP[@]} others kept"; fi

# leftovers removed at the end: a mkdir first on the PATH makes temporary names during the run
d="$WORK/clean-end"; plate clean-end; setkey "$d" sol-format "vtk raw" FUSS-IO
real_mkdir=$(command -v mkdir); mkdir -p "$WORK/shim"; rm -f "$WORK/shim/calls"
cat > "$WORK/shim/mkdir" <<EOS
#!/bin/sh
"$real_mkdir" "\$@" || exit \$?
touch OUTPUT/field9.part.vtm OUTPUT/wall9.part.tec OUTPUT/diagnostic9.part.vtm
echo called >> "$WORK/shim/calls"
EOS
chmod +x "$WORK/shim/mkdir"
PATH="$WORK/shim:$PATH" run "$d"
calls=$(cat "$WORK/shim/calls" 2>/dev/null | wc -l)
left=$(ls "$d"/OUTPUT/field9.part.vtm "$d"/OUTPUT/wall9.part.tec "$d"/OUTPUT/diagnostic9.part.vtm 2>/dev/null | wc -l)
if [[ $(code "$d") == 0 && $calls -ge 1 && $left == 0 ]]; then
  case_result clean-end 0 "3 temporary files made during the run ($calls mkdir calls) removed at its end"
else case_result clean-end 1 "exit $(code "$d"), $calls mkdir calls, $left of 3 temporary files left"; fi

# a value that is not allowed
d="$WORK/refused"; plate refused; setkey "$d" atomic-output yes FUSS-IO; run "$d"
expect_stop refused "$d" '\[ERROR\] atomic-output must be one of: true, nosync, false'

finish
