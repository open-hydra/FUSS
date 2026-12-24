#!/bin/bash
# run_mirror.sh <mirror dir> <work dir> <FUSS binary> [--mpi N]
# MirrorLeftHanded: a deck and its mirror image give the same output files but the sign of the mirrored coordinate's
# tokens. mirror_deck.py negates one axis as text in MESH/mesh.tec and INPUT/ic.tec, every zone (a left-handed block),
# and mirrors the deck's [FUSS-MeshMotion] law with it, or refuses the deck; mirror_compare.py compares the two decks'
# INPUT and MESH folders before the runs and the two OUTPUT folders after them, token by token, and requires the
# mirrored axis to flip in every file that holds it, and every non-zero token of the axis and of the gas velocity's
# component along it to flip (a side that is a copy of the other fails, and so does a token, a zone or a block left
# unmirrored). Decks: moving-mesh/freestream mirrored in z, moving-mesh/receding/N080 mirrored in x, and the two
# periodic receding decks, moving-mesh/periodic/receding and pyrolysis/ablation/periodic_receding (two blocks each, a
# sector about the x axis, receding by nodeshift), mirrored in z; with z the ablation deck's gas velocity flips its z
# component, u_pg_3. Both sides are made from the committed deck, so the test depends on no generator and on no
# Python or libm (a generator rerun elsewhere writes some values one unit in the last place apart). With --mpi N both
# sides of the two periodic decks run on N ranks, and the report of every run must show that each rank owns a block.
# At the end, planted copies of the free stream's outputs show the comparison refusing a copy, a file left
# unmirrored, a changed text line, a NaN on both sides, a NaN inside a text token and a file of text only, and
# accepting a file whose text holds words such as L-inf and nan.dat; planted copies of moving-mesh/periodic/receding's
# outputs show it refusing one block's zone left unmirrored and a single non-zero z token kept; planted copies of the
# ablation deck's outputs show it refusing a gas velocity u_pg_3 that kept its sign; planted run reports show the
# ownership check refusing a rank that owns no block (an idle third rank; both blocks on one of two ranks) and
# accepting two ranks that exchange with each other whatever the balance (very unequal blocks).
set -u
src=$(cd "$1" && pwd); work=$2; bin=$3; shift 3
np=1
[[ ${1:-} == --mpi ]] && np=$2
root=$(cd "$src/../../.." && pwd)
export OMP_NUM_THREADS=1 KMP_STACKSIZE=100M
ulimit -s unlimited 2>/dev/null
rm -rf "$work"; mkdir -p "$work"

owns_all() {  # owns_all <run.log> <ranks>: every rank owns a block, by either of two proofs from rank 0's report.
  # (a) the balance, ideal / largest load: a rank without a block leaves every cell on ranks-1 ranks and caps it at
  # (ranks-1)/ranks of ideal, so a printed balance above that by more than its rounding (0.05) proves that no rank
  # idles; it cannot tell very unequal blocks (on 2 ranks, blocks a > b both owned print 50 (1 + b/a) %).
  # (b) the ghost schedule (Mod_GhostExchange): rank 0 sends to, or receives from, a rank only across a connection
  # between a block it owns and a block that rank owns; ranks-1 partner ranks prove that rank 0 and every other rank
  # own a block, whatever the blocks' sizes (the decks' two blocks are connected).
  python3 - "$1" "$2" <<'PY'
import re, sys
log, np = sys.argv[1], int(sys.argv[2])
text = open(log, errors="replace").read()
m = re.findall(r"FUSS MPI partition: (\d+) blocks over (\d+) ranks, balance\s*([0-9.]+)% of ideal", text)
if len(m) != 1:
    sys.exit("%s: %d partition reports, one expected" % (log, len(m)))
nb, nr, bal = int(m[0][0]), int(m[0][1]), float(m[0][2])
if nr != np:
    sys.exit("%s: the partition report has %d ranks, %d launched" % (log, nr, np))
g = re.findall(r"Ghost schedule: (\d+) send ranks, (\d+) recv ranks", text)
partners = max(int(g[0][0]), int(g[0][1])) if len(g) == 1 else -1
proofs = []
if bal > 100.0 * (np - 1) / np + 0.05:
    proofs.append("balance %.1f%% > %.2f%%" % (bal, 100.0 * (np - 1) / np + 0.05))
if np > 1 and partners == np - 1:
    proofs.append("rank 0 exchanges with %d ranks" % partners)
if not proofs:
    sys.exit("%s: balance %.1f%% of ideal, %d blocks over %d ranks, rank 0 exchanges with %s ranks: a rank may own no "
             "block" % (log, bal, nb, nr, partners if partners >= 0 else "an unknown number of"))
print("%s: %d blocks over %d ranks: every rank owns a block (%s)" % (log, nb, nr, "; ".join(proofs)))
PY
}
run() {  # run <dir> <ranks>
  (cd "$1" && if [[ $2 -gt 1 ]]; then mpirun -np $2 "$bin"; else "$bin"; fi) > "$1/run.log" 2>&1 \
    || { echo "FAIL: $1: solver exit status $?"; tail -n 5 "$1/run.log"; exit 1; }
  if [[ $2 -gt 1 ]]; then owns_all "$1/run.log" $2 || { echo "FAIL: $1: a rank without a block"; exit 1; }; fi
}
deck_check() {  # deck_check <original deck> <mirrored deck> <axis> <deck>: INPUT and MESH the same but the axis
  local sub
  for sub in INPUT MESH; do
    python3 "$src/mirror_compare.py" "$1/$sub" "$2/$sub" --flip=$3 --axis=$3 --every --text=phase.txt,pyrolysis.dat \
      > "$work/${4//\//_}-deck-$sub.log" \
      || { echo "FAIL: $4: the mirrored deck is not the original mirrored in $3 ($sub)"
           cat "$work/${4//\//_}-deck-$sub.log"; exit 1; }
  done
}
output_check() {  # output_check <original deck> <mirrored deck> <flip list> <axis> <deck>
  python3 "$src/mirror_compare.py" "$1/OUTPUT" "$2/OUTPUT" --flip=$3 --axis=$4 --every \
    || { echo "FAIL: $5: the mirror image differs"; exit 1; }
}

for spec in moving-mesh/freestream:z moving-mesh/receding/N080:x; do
  deck=${spec%%:*}; ax=${spec##*:}; name=${deck//\//_}
  d="$work/$name-right"; m="$work/$name-mirror"
  for side in "$d" "$m"; do
    mkdir -p "$side/OUTPUT"
    cp -r "$root/test/$deck/INPUT" "$root/test/$deck/MESH" "$root/test/$deck/input.ini" "$side/"
  done
  python3 "$src/mirror_deck.py" "$m" --axis $ax --check || { echo "FAIL: $deck: mirror_deck.py refused the deck"; exit 1; }
  deck_check "$d" "$m" $ax $deck
  run "$d" 1
  run "$m" 1
  output_check "$d" "$m" $ax $ax $deck
done

# the two periodic decks, mirrored in z as the others are: input.ini and INPUT/bc.txt kept (mirror_deck.py's header)
for spec in moving-mesh/periodic/receding:z pyrolysis/ablation/periodic_receding:z,u_pg_3; do
  deck=${spec%%:*}; flip=${spec##*:}; name=${deck//\//_}
  d="$work/$name-right"; m="$work/$name-mirror"
  for side in "$d" "$m"; do
    mkdir -p "$side/OUTPUT"
    cp -r "$root/test/$deck/INPUT" "$root/test/$deck/MESH" "$root/test/$deck/input.ini" "$side/"
  done
  python3 "$src/mirror_deck.py" "$m" --axis z --check \
    || { echo "FAIL: $deck: mirror_deck.py refused the deck"; exit 1; }
  deck_check "$d" "$m" z $deck
  for side in "$d" "$m"; do
    run "$side" $np
  done
  output_check "$d" "$m" $flip z $deck
done
[[ $np -gt 1 ]] && echo "the two periodic decks ran on $np ranks, both sides"

# The comparison's own refusals, each on planted copies of the free stream's output folders: one failure, its own
fs="$work/moving-mesh_freestream"
refuse() {  # refuse <plant> <expected text> <mirror_compare.py arguments>
  local what=$1 text=$2; shift 2
  python3 "$src/mirror_compare.py" "$@" > "$work/refuse.log" && { echo "FAIL: planted $what: not refused"; exit 1; }
  grep -q "^RESULT FAIL (1)" "$work/refuse.log" && grep -qF "$text" "$work/refuse.log" \
    || { echo "FAIL: planted $what: not refused for that reason alone"; cat "$work/refuse.log"; exit 1; }
  echo "planted $what: refused, \"$text\""
}
plant() {  # plant <name>: fresh copies of both output folders in $work/plant-<name>/{a,b}
  rm -rf "$work/plant-$1"; mkdir -p "$work/plant-$1"
  cp -r "$fs-right/OUTPUT" "$work/plant-$1/a"; cp -r "$fs-mirror/OUTPUT" "$work/plant-$1/b"
}
refuse "copy" "no token of z flipped in any file" "$fs-right/OUTPUT" "$fs-right/OUTPUT" --flip=z --axis=z
plant one; cp "$fs-right/OUTPUT/wall.tec" "$work/plant-one/b/wall.tec"
refuse "unmirrored file" "wall.tec: holds z but no token of z flipped" "$work/plant-one/a" "$work/plant-one/b" \
  --flip=z --axis=z --every
plant text
python3 -c 'import re, sys
p = sys.argv[1]; L = open(p).read().split("\n")
k = [i for i, l in enumerate(L) if l.startswith("DATASETAUXDATA")][-1]
m = list(re.finditer(r"\d", L[k]))[-1]
L[k] = L[k][:m.start()] + str((int(m.group()) + 1) % 10) + L[k][m.end():]
open(p, "w").write("\n".join(L))' "$work/plant-text/b/field.tec"
refuse "text line" "field.tec: 1 text lines differ" "$work/plant-text/a" "$work/plant-text/b" --flip=z --axis=z --every
plant nan
for f in "$work/plant-nan/a/residual-history.dat" "$work/plant-nan/b/residual-history.dat"; do
  python3 -c 'import sys
p = sys.argv[1]; L = open(p).read().split("\n"); t = L[0].split(); t[-1] = "NaN"; L[0] = "  ".join(t)
open(p, "w").write("\n".join(L))' "$f"
done
refuse "NaN on both sides" "residual-history.dat: a NaN or an infinity in the original and the mirrored file" \
  "$work/plant-nan/a" "$work/plant-nan/b" --flip=z --axis=z --every
plant words
for s in a b; do printf 'TITLE = "text only"\nno number here\n' > "$work/plant-words/$s/notes.txt"; done
refuse "text only" "notes.txt: no data token" "$work/plant-words/a" "$work/plant-words/b" --flip=z --axis=z --every
plant nanword
for s in a b; do printf 'DATASETAUXDATA Note="nan"\n' >> "$work/plant-nanword/$s/field.tec"; done
refuse "NaN inside a text token" "field.tec: a NaN or an infinity in the original and the mirrored file" \
  "$work/plant-nanword/a" "$work/plant-nanword/b" --flip=z --axis=z --every
pr="$work/moving-mesh_periodic_receding"   # two blocks: field.tec holds two zones
rm -rf "$work/plant-zone"; mkdir -p "$work/plant-zone"
cp -r "$pr-right/OUTPUT" "$work/plant-zone/a"; cp -r "$pr-mirror/OUTPUT" "$work/plant-zone/b"
python3 -c 'import sys
A = open(sys.argv[1]).read().split("\n"); B = open(sys.argv[2]).read().split("\n")
z = [i for i, l in enumerate(A) if l.lstrip().upper().startswith("ZONE")]
assert len(A) == len(B) and len(z) >= 2
def data(l):
    try:
        return len([float(t) for t in l.split()]) > 0
    except ValueError:
        return False
for i in range(z[1], z[2] if len(z) > 2 else len(A)):
    if data(A[i]):
        B[i] = A[i]
open(sys.argv[2], "w").write("\n".join(B))' "$work/plant-zone/a/field.tec" "$work/plant-zone/b/field.tec"
refuse "unmirrored zone" "non-zero tokens of z not flipped, the first in zone 2" \
  "$work/plant-zone/a" "$work/plant-zone/b" --flip=z --axis=z --every
rm -rf "$work/plant-token"; mkdir -p "$work/plant-token"
cp -r "$pr-right/OUTPUT" "$work/plant-token/a"; cp -r "$pr-mirror/OUTPUT" "$work/plant-token/b"
python3 -c 'import re, sys
B = open(sys.argv[1]).read().split("\n")
z = [i for i, l in enumerate(B) if l.lstrip().upper().startswith("ZONE")]
n = re.search(r"I=(\d+),\s*J=(\d+),\s*K=(\d+)", B[z[1]]).groups()
nn, k = int(n[0]) * int(n[1]) * int(n[2]), 0
for i in range(z[1] + 1, len(B)):
    t = B[i].split()
    try:
        [float(x) for x in t]
    except ValueError:
        continue
    for j, x in enumerate(t):
        k += 1
        if 2 * nn < k <= 3 * nn and float(x) != 0.0:
            t[j] = x.lstrip("-") if x.startswith("-") else "-" + x
            B[i] = " ".join(t)
            open(sys.argv[1], "w").write("\n".join(B))
            sys.exit(0)
sys.exit("no non-zero z in zone 2")' "$work/plant-token/b/field.tec"
refuse "one z token kept" "field.tec: 1 non-zero tokens of z not flipped, the first in zone 2" \
  "$work/plant-token/a" "$work/plant-token/b" --flip=z --axis=z --every
ab="$work/pyrolysis_ablation_periodic_receding"
rm -rf "$work/plant-velocity"; mkdir -p "$work/plant-velocity"
cp -r "$ab-right/OUTPUT" "$work/plant-velocity/a"; cp -r "$ab-mirror/OUTPUT" "$work/plant-velocity/b"
python3 - "$work/plant-velocity/a" "$work/plant-velocity/b" <<'PY'
import os, re, sys
# field.tec's u_pg_3 of the original copied into the mirrored side, its other tokens kept: the velocity unmirrored
a, b = sys.argv[1], sys.argv[2]
n = 0
for f in ["field.tec"]:
    A = open(os.path.join(a, f), errors="replace").read().split("\n")
    if not any(l.lstrip().upper().startswith("VARIABLES") and "u_pg_3" in l for l in A):
        sys.exit("field.tec names no u_pg_3")
    B = open(os.path.join(b, f)).read().split("\n")
    names, k, off, blocks = [], 0, 0, []
    for i, l in enumerate(A):
        if l.lstrip().upper().startswith("VARIABLES"):
            names = [t.strip('"') for t in l.split("=", 1)[1].split() if t.strip('"')]
        m = re.search(r"I=(\d+),\s*J=(\d+),\s*K=(\d+)", l)
        if m:
            I, J, K = (int(x) for x in m.groups())
            nn, nc = I * J * K, max(I - 1, 1) * max(J - 1, 1) * max(K - 1, 1)
            for v in names:
                w = nn if v in ("x", "y", "z") else nc
                if v == "u_pg_3":
                    blocks.append((off, off + w))
                off += w
    for i, (la, lb) in enumerate(zip(A, B)):
        ta, tb = la.split(), lb.split()
        try:
            [float(x) for x in ta]
        except ValueError:
            continue
        if not ta:
            continue
        for j in range(len(ta)):
            if any(s0 <= k < s1 for s0, s1 in blocks) and ta[j] != tb[j]:
                tb[j] = ta[j]
                n += 1
            k += 1
        B[i] = " ".join(tb)
    open(os.path.join(b, f), "w").write("\n".join(B))
if n == 0:
    sys.exit("no u_pg_3 token to plant")
PY
refuse "velocity kept" "non-zero tokens of u_pg_3 not flipped" "$work/plant-velocity/a" "$work/plant-velocity/b" \
  --flip=z,u_pg_3 --axis=z --every
plant goodwords
for s in a b; do
  printf 'DATASETAUXDATA Tables="L-inf p.inf nan.dat x-Infinity"\n' >> "$work/plant-goodwords/$s/field.tec"
done
python3 "$src/mirror_compare.py" "$work/plant-goodwords/a" "$work/plant-goodwords/b" --flip=z --axis=z --every \
  > "$work/accept.log" || { echo "FAIL: planted words L-inf, p.inf, nan.dat: refused"; cat "$work/accept.log"; exit 1; }
echo "planted words L-inf, p.inf, nan.dat, x-Infinity in a text line: accepted"
# run reports: the partition line and rank 0's ghost schedule as the solver prints them (Mod_MPI, Mod_GhostExchange)
report() {  # report <file> <blocks> <ranks> <balance> <send ranks> <recv ranks>
  printf '  FUSS MPI partition: %s blocks over %s ranks, balance %5s%% of ideal\n' "$2" "$3" "$4" > "$1"
  printf ' Ghost schedule: %s send ranks, %s recv ranks\n' "$5" "$6" >> "$1"
}
for spec in idle:2:3:66.7:1:1 onerank:2:2:50.0:0:0; do
  IFS=: read -r what nb nr bal ns nrv <<< "$spec"
  report "$work/plant-$what.log" $nb $nr $bal $ns $nrv
  owns_all "$work/plant-$what.log" $nr > "$work/refuse.log" 2>&1 && { echo "FAIL: planted $what: not refused"; exit 1; }
  grep -q "a rank may own no block" "$work/refuse.log" \
    || { echo "FAIL: planted $what: not refused for that reason"; cat "$work/refuse.log"; exit 1; }
  echo "planted $what ($nb blocks over $nr ranks, balance $bal%, rank 0 exchanges with $ns): refused," \
       "\"a rank may own no block\""
done
report "$work/plant-unequal.log" 2 2 50.0 1 1
owns_all "$work/plant-unequal.log" 2 > "$work/accept.log" 2>&1 \
  || { echo "FAIL: planted very unequal blocks, both ranks exchanging: refused"; cat "$work/accept.log"; exit 1; }
echo "planted very unequal blocks (2 over 2 ranks, balance 50.0%, rank 0 exchanges with 1): accepted"

# mirror_deck.py on a code of bc.txt it does not keep (102, 103, 104, 307), each set on the first record of face 5 of a
# copy of the free stream's deck: exit 2, that code in its message, and every file of the deck as it was (md5). Code
# 200 (no data line, no flux; mirror_deck.py's header) on every record of faces 5 and 6: kept, bc.txt as it was, and
# the deck and its mirror image run to the mirror image as the other decks do.
fs_code() {  # fs_code <dir> <code> one|all: the free stream's deck in <dir>, face 5's first record or faces 5 and 6
  rm -rf "$1"; mkdir -p "$1/OUTPUT"
  cp -r "$root/test/moving-mesh/freestream/INPUT" "$root/test/moving-mesh/freestream/MESH" \
    "$root/test/moving-mesh/freestream/input.ini" "$1/"
  python3 - "$1/INPUT/bc.txt" "$2" "$3" <<'PY'
import sys
p, code, which = sys.argv[1], sys.argv[2], sys.argv[3]
L, n = open(p).read().split("\n"), 0
for i, l in enumerate(L):
    t = l.split()
    if len(t) == 6 and t[5] == "0" and (t[4] == "5" or (which == "all" and t[4] == "6")):
        L[i] = "".join("%8s" % x for x in t[:5] + [code])
        n += 1
        if which == "one":
            break
if n == 0:
    sys.exit("no record of code 0 on face 5")
open(p, "w").write("\n".join(L))
PY
}
deck_md5() { (cd "$1" && find INPUT MESH input.ini -type f | sort | xargs md5sum | md5sum); }
for code in 102 103 104 307; do
  d="$work/code-$code"
  fs_code "$d" $code one || { echo "FAIL: code $code: the deck copy"; exit 1; }
  sum=$(deck_md5 "$d")
  python3 "$src/mirror_deck.py" "$d" --axis z > "$work/code-$code.log" 2>&1; rc=$?
  [[ $rc -eq 2 ]] || { echo "FAIL: code $code: exit $rc, 2 expected"; cat "$work/code-$code.log"; exit 1; }
  grep -q "REFUSED, nothing written: INPUT/bc.txt: code $code (face line" "$work/code-$code.log" \
    || { echo "FAIL: code $code: refused for another reason"; cat "$work/code-$code.log"; exit 1; }
  [[ $(deck_md5 "$d") == "$sum" ]] || { echo "FAIL: code $code: a file of the deck changed"; exit 1; }
  echo "code $code: refused (exit 2), \"$(grep -o 'code [0-9]* (face line [0-9]*): a record [^(]*' \
       "$work/code-$code.log" | sed 's/ *$//')\", the deck unchanged"
done
d="$work/code-200-right"; m="$work/code-200-mirror"
fs_code "$d" 200 all && fs_code "$m" 200 all || { echo "FAIL: code 200: the deck copies"; exit 1; }
bc=$(md5sum < "$m/INPUT/bc.txt")
python3 "$src/mirror_deck.py" "$m" --axis z --check > "$work/code-200.log" 2>&1 \
  || { echo "FAIL: code 200: mirror_deck.py refused the deck"; cat "$work/code-200.log"; exit 1; }
[[ $(md5sum < "$m/INPUT/bc.txt") == "$bc" ]] || { echo "FAIL: code 200: bc.txt changed"; exit 1; }
deck_check "$d" "$m" z code-200
run "$d" 1
run "$m" 1
output_check "$d" "$m" z z code-200
echo "code 200 on the $(grep -c ' 200$' "$m/INPUT/bc.txt") records of faces 5 and 6: kept (bc.txt unchanged), the run" \
     "the mirror image of the original's"
echo "PASS: the four decks give their mirror image"
