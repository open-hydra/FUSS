#!/bin/bash
# FullDisk: a disk that is full, what is lost and when the run stops. A solution that cannot be written is a warning and the run
# goes on; the third in a row stops it. A row of residual-history.dat or of a probe file that cannot be written is lost with a
# warning, and the file keeps whole rows only. Base case: temperature_Plate (60 x 40, steady, walls), two probes for the rows;
# a folder at the temporary name of the field makes it unwritable.
#   three-in-a-row: a run of 20 iterations with an output every 2 stops at iteration 6 with exit code 1 and a message; the field
#     of the run before stays;
#   two-and-the-end: outputs at 3 and 6 and the end at 8, none written: the run ends normally;
#   counted-in-a-row: every third of the outputs of a run (vtk) is written (a mkdir put first on the PATH, which FUSS calls
#     before each vtk output, makes and removes the folder): the run goes to its end;
#   rows-*: with the size of the files limited, once the run has written its first rows, to 1000 bytes above them, the run goes
#     to its end; the file holds the first rows of a run without the limit, whole, with one warning and the number of the rows
#     lost;
#   driver: the same rows when the space comes back, byte for byte (unit/rows_check.f90).
#   usage: full-disk.sh <FUSS binary> <work folder> <rows_check binary>
BIN=$(readlink -f "$1"); WORK=$(readlink -m "$2"); DRIVER=$(readlink -m "$3"); source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"

# plate <name> <iterations> <sol-diter> <sol-format>
plate() {
  local d="$WORK/$1"
  prep steady-state/temperature_Plate "$d"; setkey "$d" iter-threshold "$2"; setkey "$d" res-threshold 1e-300
  setkey "$d" sol-diter "$3" FUSS-IO; setkey "$d" sol-format "$4" FUSS-IO; setkey "$d" res-diter 1 FUSS-IO
}
last_iteration() { awk 'NF > 0 && $1 ~ /^[0-9]+$/ {n = $1} END {print n + 0}' "$1/OUTPUT/residual-history.dat"; }
count() { grep -cE "$1" "$2"; }
FIELD=' \[WARNING\] OUTPUT/field\.(tec|vtm) was not written'
STOP='STOP: 3 solution outputs in a row were not written'

d="$WORK/three-in-a-row"; plate three-in-a-row 2 1000 "tecplot ascii"; run "$d"; c1=$(code "$d")
before=$(md5sum < "$d/OUTPUT/field.tec"); mkdir "$d/OUTPUT/field.part.tec"
setkey "$d" iter-threshold 20; setkey "$d" sol-diter 2 FUSS-IO; run "$d"; c2=$(code "$d")
n=$(count "$FIELD" "$d/run.log"); last=$(last_iteration "$d"); [[ $(md5sum < "$d/OUTPUT/field.tec") == "$before" ]] && kept=1 || kept=0
if [[ $c1 == 0 && $c2 == 1 && $n == 3 && $last == 6 && $kept == 1 ]] && grep -q "$STOP" "$d/run.log"; then
  case_result three-in-a-row 0 "stopped at iteration 6 with exit 1, 3 warnings, the field of the run before kept"
else case_result three-in-a-row 1 "exit $c1/$c2, $n warnings, last iteration $last, field kept $kept (expected 0/1, 3, 6, 1)"; fi

d="$WORK/two-and-the-end"; plate two-and-the-end 8 3 "tecplot ascii"; mkdir "$d/OUTPUT/field.part.tec"; run "$d"
n=$(count "$FIELD" "$d/run.log"); last=$(last_iteration "$d")
if [[ $(code "$d") == 0 && $n == 3 && $last == 8 ]] && ! grep -q 'STOP:' "$d/run.log"; then
  case_result two-and-the-end 0 "exit 0 at iteration 8, 3 warnings"
else case_result two-and-the-end 1 "exit $(code "$d"), $n warnings, last iteration $last (expected 0, 3, 8)"; fi

# three mkdir calls an output: the field, the wall and the diagnostic
d="$WORK/counted-in-a-row"; plate counted-in-a-row 12 1 "vtk raw"; real_mkdir=$(command -v mkdir)
mkdir -p "$WORK/shim-full"; rm -f "$WORK/shim-full/calls"
cat > "$WORK/shim-full/mkdir" <<EOS
#!/bin/sh
"$real_mkdir" "\$@" || exit \$?
echo call >> "$WORK/shim-full/calls"
n=\$(wc -l < "$WORK/shim-full/calls")
if [ \$(( ((n - 1) / 3 + 1) % 3 )) -eq 0 ]; then rmdir OUTPUT/field.part.vtm 2>/dev/null
else "$real_mkdir" -p OUTPUT/field.part.vtm; fi
exit 0
EOS
chmod +x "$WORK/shim-full/mkdir"
PATH="$WORK/shim-full:$PATH" run "$d"
n=$(count "$FIELD" "$d/run.log"); last=$(last_iteration "$d"); calls=$(wc -l < "$WORK/shim-full/calls")
if [[ $(code "$d") == 0 && $n == 8 && $last == 12 && $calls == 36 ]]; then
  case_result counted-in-a-row 0 "8 of 12 solutions not written, never 3 in a row: exit 0 at iteration 12"
else case_result counted-in-a-row 1 "exit $(code "$d"), $n warnings, last iteration $last, $calls mkdir calls (expected 0, 8, 12, 36)"; fi

# rows: a run without the limit, then one with it. The log goes through a pipe, which has no size limit; the signal of the limit
# is held back, or it would end the run
for r in rows-whole rows; do
  d="$WORK/$r"; plate "$r" 400 1000 "tecplot ascii"
  printf '\n[FUSS-Probes]\nprobe1 = mid\n\n[mid]\nvariables = T\nditer = 1\nindex-position = 1 30 20 1\n' >> "$d/input.ini"
done
run "$WORK/rows-whole"
(cd "$WORK/rows" && python3 -B - "$BIN" OUTPUT/residual-history.dat OUTPUT/mid.txt > run.log 2>&1 <<'EOP'
import os, resource, signal, subprocess, sys, time
# <solver> <file of rows> ...: the limit comes when the files have their first rows, 1000 bytes above the longest of them: an
# MPI library makes files of its own when it starts. The run is held while it is set.
def mask():
    signal.pthread_sigmask(signal.SIG_BLOCK, [signal.SIGXFSZ])
exe, files = sys.argv[1], sys.argv[2:]
size = lambda f: os.path.getsize(f) if os.path.isfile(f) else 0
p = subprocess.Popen([exe], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, preexec_fn=mask)
while not all(size(f) > 0 for f in files) and not os.path.isfile('OUTPUT/field.tec'):
    if p.poll() is not None:
        sys.exit('the run ended before its first rows:\n' + p.communicate()[0].decode(errors='replace')[-600:])
    time.sleep(0.001)
p.send_signal(signal.SIGSTOP)
if not os.WIFSTOPPED(os.waitpid(p.pid, os.WUNTRACED)[1]):
    sys.exit('the run ended before the limit was set')
resource.prlimit(p.pid, resource.RLIMIT_FSIZE, (max(size(f) for f in files) + 1000, resource.getrlimit(resource.RLIMIT_FSIZE)[1]))
p.send_signal(signal.SIGCONT)
sys.stdout.write(p.communicate()[0].decode(errors='replace'))
sys.exit(p.returncode if p.returncode >= 0 else 128 - p.returncode)
EOP
echo $? > exit.code)
for f in residual-history.dat mid.txt; do
  a="$WORK/rows-whole/OUTPUT/$f"; b="$WORK/rows/OUTPUT/$f"; size=$(cat "$b" 2>/dev/null | wc -c); all=$(wc -c < "$a")
  head -c "$size" "$a" | cmp -s - "$b" && [[ $(tail -c 1 "$b" | od -An -c | tr -d ' ') == '\n' ]] && whole=1 || whole=0
  w=$(count " \[WARNING\] a row of OUTPUT/$f was not written \(status [1-9][0-9]*\)" "$WORK/rows/run.log")
  l=$(count " \[WARNING\] [1-9][0-9]* row\(s\) of OUTPUT/$f lost" "$WORK/rows/run.log")
  if [[ $(code "$WORK/rows-whole") == 0 && $(code "$WORK/rows") == 0 && $size -gt 0 && $size -lt $all && $whole == 1 && $w == 1 && $l == 1 ]]; then
    case_result "rows-$f" 0 "exit 0, the first $(wc -l < "$b") of $(wc -l < "$a") lines whole, one warning, the number of the rows lost"
  else case_result "rows-$f" 1 "exit $(code "$WORK/rows-whole")/$(code "$WORK/rows"), $size of $all bytes, whole $whole, $w warnings, $l numbers of rows lost"; fi
done

mkdir -p "$WORK/driver/OUTPUT"; (cd "$WORK/driver" && "$DRIVER" 2>&1 | cat > run.log; echo ${PIPESTATUS[0]} > exit.code)   # a pipe: the driver limits the size of its files
n=$(count '^PASS' "$WORK/driver/run.log")
if [[ $(code "$WORK/driver") == 0 && $n == 19 ]]; then case_result driver 0 "$n checks"
else case_result driver 1 "exit $(code "$WORK/driver"), $n of 19 checks pass ($WORK/driver/run.log)"; fi

finish
