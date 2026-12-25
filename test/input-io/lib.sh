#!/bin/bash
# Helpers of the input-io tests (input checks, stops, restart, decomposition map). Source it from a test script:
#   BIN=<FUSS binary>   WORK=<work folder>   FUSS_CASES=<folder with steady-state/, transient/, numerics-features/>
# The test cases are copied (cp -rL) into WORK; the source tree is never written. One thread, one core.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CASES="${FUSS_CASES:-$(cd "$HERE/.." && pwd)}"
export OMP_NUM_THREADS=1 KMP_STACKSIZE=100M MPLBACKEND=Agg LC_ALL=C.UTF-8 LANG=C.UTF-8 PYTHONIOENCODING=utf-8 I_MPI_PIN=off
ulimit -s unlimited 2>/dev/null || true
NFAIL=0

# prep <case> <dir>: a copy of the case (path relative to test/) with an empty OUTPUT
prep() {
  rm -rf "$2"; mkdir -p "$2"; cp -rL "$CASES/$1/." "$2/"; rm -rf "$2/OUTPUT" "$2/bin"; mkdir -p "$2/OUTPUT"
}

# setkey <dir> <key> <value> [section]: replace a key of input.ini, or add it under the section (default FUSS-Parameters)
setkey() {
  local w=$1 k=$2 v=$3 s=${4:-FUSS-Parameters}
  if grep -qE "^$k[[:space:]]*=" "$w/input.ini"; then sed -i -E "s|^$k[[:space:]]*=.*|$k = $v|" "$w/input.ini"
  else sed -i -E "s|^\[$s\]|[$s]\n$k = $v|" "$w/input.ini"; fi
}

# delkey <dir> <key>: remove a key of input.ini
delkey() { sed -i -E "/^$2[[:space:]]*=/d" "$1/input.ini"; }

# run <dir> [ranks]: run the binary in the folder (mpirun for more than one rank); status in <dir>/exit.code, log in run.log
run() {
  local w=$1 np=${2:-1}
  if [[ $np -gt 1 ]]; then (cd "$w" && mpirun -np "$np" "$BIN" > run.log 2>&1); echo $? > "$w/exit.code"
  else (cd "$w" && "$BIN" > run.log 2>&1); echo $? > "$w/exit.code"; fi
  return 0
}
code() { cat "$1/exit.code"; }

# Report: CASE <name> PASS|FAIL <detail>; the test fails if one case does
case_result() { # case_result <name> <0 pass | 1 fail> <detail>
  if [[ $2 -eq 0 ]]; then echo "CASE $1 PASS $3"; else echo "CASE $1 FAIL $3"; NFAIL=$((NFAIL+1)); fi
}

# expect_stop <name> <dir> <regex>: the run in <dir> ended with exit code 1, the log matches the regex, and no solution was written
expect_stop() {
  local n=$1 w=$2 re=$3 c; c=$(code "$w")
  if [[ $c != 1 ]]; then case_result "$n" 1 "exit code $c, expected 1 ($w/run.log)"; return; fi
  if ! grep -qE -- "$re" "$w/run.log"; then case_result "$n" 1 "message '$re' not in $w/run.log"; return; fi
  if ls "$w"/OUTPUT/field* > /dev/null 2>&1; then case_result "$n" 1 "a solution was written"; return; fi
  case_result "$n" 0 "exit 1, '$re'"
}

# expect_ok <name> <dir>: exit code 0
expect_ok() { local c; c=$(code "$2"); if [[ $c == 0 ]]; then case_result "$1" 0 "exit 0"; else case_result "$1" 1 "exit code $c ($2/run.log)"; fi; }

# ndiff <dirA> <dirB>: number of files of OUTPUT that differ between the two runs, or are in one only (prints the names). The
# block files of a vtk output take in turn two sets of names, vtk/<block>.vts and vtk/<block>.b.vts (ORION writes the set that
# the .vtm does not list), so two runs that wrote an output a different number of times end on different sets: <block>.b.vts
# is compared as <block>.vts, and a .vtm without the set (a DataSet of the second set, file="vtk/fieldBlock1.b.vts" with the
# name of its block, name="Block1", the end of the name of the file, as file="vtk/fieldBlock1.vts"; another name is compared
# as written). A run that holds both sets of a block counts one difference.
_outputs() { (cd "$1" && find . -type f | LC_ALL=C sort) | awk '{n = $0; sub(/\.b\.vts$/, ".vts", n); print n "\t" $0}'; }
_vtm_free() { sed -E '/<DataSet/s/file="([^"]*)([^"/]+)\.b\.vts"[[:space:]]+name="\2"/file="\1\2.vts"/g' "$1"; }
_same() { if [[ $1 == *.vtm ]]; then cmp -s <(_vtm_free "$1") <(_vtm_free "$2"); else cmp -s "$1" "$2"; fi; }
ndiff() {
  local a=$1/OUTPUT b=$2/OUTPUT n=0 name f
  local -A A B
  while IFS=$'\t' read -r name f; do
    [[ -n ${A[$name]+x} ]] && { n=$((n+1)); echo "  both sets of block files in $a: $name" >&2; }; A[$name]=$f
  done < <(_outputs "$a")
  while IFS=$'\t' read -r name f; do
    [[ -n ${B[$name]+x} ]] && { n=$((n+1)); echo "  both sets of block files in $b: $name" >&2; }; B[$name]=$f
  done < <(_outputs "$b")
  while read -r name; do
    [[ -n $name ]] || continue
    if [[ -z ${B[$name]+x} ]] || ! _same "$a/${A[$name]}" "$b/${B[$name]}"; then n=$((n+1)); echo "  differs: $name" >&2; fi
  done < <(printf '%s\n' "${!A[@]}" | LC_ALL=C sort)
  while read -r name; do
    [[ -n $name ]] || continue
    [[ -n ${A[$name]+x} ]] || { n=$((n+1)); echo "  only in $b: $name" >&2; }
  done < <(printf '%s\n' "${!B[@]}" | LC_ALL=C sort)
  echo $n
}

finish() { if [[ $NFAIL -gt 0 ]]; then echo "FAIL: $NFAIL case(s)"; exit 1; fi; echo "PASS"; exit 0; }

mkdir -p "$WORK"
