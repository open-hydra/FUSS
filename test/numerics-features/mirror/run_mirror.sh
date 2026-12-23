#!/bin/bash
# run_mirror.sh <mirror dir> <work dir> <FUSS binary> [--mpi N]
# MirrorLeftHanded: a deck and its mirror image give the same output files but the sign of the mirrored coordinate's
# tokens. mirror_deck.py negates one axis as text in MESH/mesh.tec and INPUT/ic.tec (a left-handed block) and mirrors
# the deck's [FUSS-MeshMotion] law with it, or refuses the deck; mirror_compare.py compares the two decks' INPUT and
# MESH folders before the runs and the two OUTPUT folders after them, token by token, and requires the mirrored axis to
# flip in every file that holds it and there in every zone where it is not zero (a side that is a copy of the other
# fails, and so does a block left unmirrored). Decks: moving-mesh/freestream mirrored in z, moving-mesh/receding/N080
# mirrored in x. The periodic receding decks (moving-mesh/periodic/receding,
# pyrolysis/ablation/periodic_receding) recede by nodeshift, which mirror_deck.py refuses: their mirror image in z is
# the deck their generator writes without the z sign it applies (make_sector's own numbering). With z the ablation
# deck's gas velocity flips its z component, u_pg_3. With --mpi N both sides of the two periodic decks (two blocks
# each) run on N ranks, and the partition report of every run must show that each rank owns a block. At the end,
# planted copies of the free stream's outputs show the comparison refusing a copy, a file left unmirrored, a changed
# text line, a NaN on both sides, a NaN inside a text token and a file of text only; planted copies of the periodic
# deck's outputs show it refusing one block's zone left unmirrored, and a planted partition report shows the ownership
# check refusing a rank that owns no block.
set -u
src=$(cd "$1" && pwd); work=$2; bin=$3; shift 3
np=1
[[ ${1:-} == --mpi ]] && np=$2
root=$(cd "$src/../../.." && pwd)
export OMP_NUM_THREADS=1 KMP_STACKSIZE=100M
ulimit -s unlimited 2>/dev/null
rm -rf "$work"; mkdir -p "$work"

owns_all() {  # owns_all <run.log> <ranks>: every rank owns a block. Rank 0 prints the balance, ideal / largest load;
  # a rank without a block caps it at (ranks-1)/ranks of ideal, so a printed balance above that by more than its
  # rounding (0.05) proves that no rank idles
  python3 - "$1" "$2" <<'PY'
import re, sys
log, np = sys.argv[1], int(sys.argv[2])
m = re.findall(r"FUSS MPI partition: (\d+) blocks over (\d+) ranks, balance\s*([0-9.]+)% of ideal",
               open(log, errors="replace").read())
if len(m) != 1:
    sys.exit("%s: %d partition reports, one expected" % (log, len(m)))
nb, nr, bal = int(m[0][0]), int(m[0][1]), float(m[0][2])
if nr != np:
    sys.exit("%s: the partition report has %d ranks, %d launched" % (log, nr, np))
if not bal > 100.0 * (np - 1) / np + 0.05:
    sys.exit("%s: balance %.1f%% of ideal, %d blocks over %d ranks: a rank may own no block" % (log, bal, nb, nr))
print("%s: %d blocks over %d ranks, balance %.1f%%: every rank owns a block" % (log, nb, nr, bal))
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

# make_sector's numbering, the committed periodic decks mirrored in z: generate.py without its own z sign
mirror_sector='import sys
sys.path.insert(0, sys.argv[1])
import generate
generate.ms.cart = generate.cart_left
generate.write(sys.argv[2], "sector", sys.argv[3])'
for spec in moving-mesh/periodic/receding:receding:z pyrolysis/ablation/periodic_receding:ablation:z,u_pg_3; do
  deck=${spec%%:*}; flip=${spec##*:}; variant=${spec#*:}; variant=${variant%%:*}; name=${deck//\//_}
  d="$work/$name-right"; m="$work/$name-mirror"
  mkdir -p "$d"
  cp -r "$root/test/$deck/INPUT" "$root/test/$deck/MESH" "$root/test/$deck/input.ini" "$d/"
  python3 -B -c "$mirror_sector" "$root/test/moving-mesh/periodic" "$variant" "$m" \
    || { echo "FAIL: $deck: generate.py did not write the mirrored deck"; exit 1; }
  cmp -s "$d/input.ini" "$m/input.ini" \
    || { echo "FAIL: $deck: the generated input.ini is not the committed one"; exit 1; }
  deck_check "$d" "$m" z $deck
  for side in "$d" "$m"; do
    mkdir -p "$side/OUTPUT"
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
refuse "unmirrored zone" "field.tec: zone 2 holds a non-zero z but no token of z flipped" \
  "$work/plant-zone/a" "$work/plant-zone/b" --flip=z --axis=z --every
printf '  FUSS MPI partition: 2 blocks over 3 ranks, balance  66.7%% of ideal\n' > "$work/plant-idle.log"
owns_all "$work/plant-idle.log" 3 > "$work/refuse.log" 2>&1 && { echo "FAIL: planted idle rank: not refused"; exit 1; }
grep -q "a rank may own no block" "$work/refuse.log" \
  || { echo "FAIL: planted idle rank: not refused for that reason"; cat "$work/refuse.log"; exit 1; }
echo "planted idle rank: refused, \"a rank may own no block\""
echo "PASS: the four decks give their mirror image"
