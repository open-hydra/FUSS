#!/bin/bash
# run_reversed.sh <mirror dir> <work dir> <FUSS binary> [--mpi N] [--floor <out dir>]
# OppositeHanded: a deck cut into two blocks, and the same cut with block 2's index running the other way along one
# axis (test/tools/split_blocks.py --reverse 2:AXIS: its cells, faces and connection records renumbered, so that the
# two blocks of the cut are numbered with opposite hands), give the same output files under the inverse renumbering,
# within bounds measured from the solver's own round-off. reversed_compare.py makes the comparison; the bounds are
# reversed_bounds.txt, per deck, file and variable.
#
# Decks (each committed single-block deck cut 2 x 1, its shared face normal to i): steady-state/skewed_Plate (skewed
# cells: the cross terms of the diffusion), numerics-features/skewed_3D (cells skewed in all three pairs of directions,
# four cells along k: the only deck whose reversal along k re-indexes records and cells),
# pyrolysis/darcy/tensor_linear_2d (the gas pressure with a permeability tensor of x-y entries),
# pyrolysis/ablation/smoothing/w5 (the receding wall across both blocks, the shared line recedes; its pressure lines run
# along j side by side across the shared face), pyrolysis/darcy/sealed_profile/N020 (block 1 has no open face and
# continues block 2's pressure lines: one group, solved directly), each with block 2 reversed along i, j and k;
# steady-state/multilayer_Slab and pyrolysis/exact/transpiration/N020 (an initial field that varies along i: three
# materials in layers, a graded temperature) reversed along i; and w5 with its node columns bent (reversed_floor.py
# bend: x + 0.005 m (y/H)^2, the shared face a parabola, so that it sweeps volume as it recedes) reversed along i. The
# 2-D decks are one cell thick along k: there a reversal along k swaps the two node planes, faces 5 and 6 and the sign
# of the k step, and re-indexes no record. Every cut is 2 x 1, so every connection's step matrix is diagonal. Each
# reversed deck is first compared with the plain cut (INPUT and MESH, under the renumbering; the connection's index
# steps derived from the solver's tangent order), then both run and their outputs are compared under the bounds. Counts:
# the deck fixes the iterations of skewed_3D (1), tensor_linear_2d (9) and sealed_profile (13) and, in sealed_profile
# and the transpiration deck (1-D lines continued across the shared face: one group), the single sweep of each step's
# directly solved group (every darcy.txt row): these are gated exactly in every run of those decks. The comparison
# prints and does not gate the rows of residual-history.dat (one per iteration) and of darcy.txt (one per iteration and
# block) and darcy.txt's sweeps column, counts a threshold decides (a residual, a time reached with a step that the
# stability limit sets, a solver tolerance); the iteration count is gated all the same, by the field files: their
# DATASETAUXDATA line CYCLE writes it as a word, which must be the same, and FUSS_ITERATION, and on the steady decks
# SOLUTIONTIME (minus the iteration count, a real number), are values without a line (one unit of their last printed
# digit, below: one iteration is at least 10^12 of those units for a count below 10^5), as are the surface balance's
# counts on the receding decks (integer columns without a line: the same text): only the sweeps go ungated.
#
# Why bounds, and their size: the reversed block does its sums and sweeps in the other order (the metrics, the
# residual's sums, the line sweeps), so its results differ from the plain cut's by round-off; an iterative solver
# stopped on a tolerance may take one sweep more or less, which moves its results by more than a rounding. The floor was
# measured with --floor (below) on two compilers: eight draws of the plain cut, each with every node coordinate moved by
# -1, 0 or +1 unit in the last place (coordinates exactly zero are not moved). Each bound is 100 times the largest
# difference over the draws for that deck, file and variable; the draws that moved a sweep count are in it (every draw
# on tensor_linear_2d and three of the eight on the bent deck, with each compiler; none on w5). The reversals are not
# part of the floor: they are what the test judges, and a bound made from them would hold a defect of the reversed path
# that a remake absorbed. The factor 100 is a margin, not a derived number: for the variables that have a bound it
# covers compilers that were not measured and the reversals' own round-off (at most 0.016 of a bound); it leaves each
# planted deck that runs and reaches the comparison several decades above the bound on at least one variable, and the
# straight deck's side-by-side sign mutant, which cannot be a permanent test, up to 110.8 times it (README.md). A
# variable without a line in reversed_bounds.txt may differ by one unit in its last printed place (two real numbers at
# most one unit of the last printed digit of the finer of the two apart, counted on the digits; any other pair the same
# text, as the words of a text line, its integers among them). Such are the deck's materials and inputs (matID, k, rho,
# rho_s, cs, the wall environment of the receding decks, seb.txt h_r and rhoeUeCH0; sources and fluxes that are zero),
# the integer columns other than darcy.txt's sweeps (iteration and block numbers; on the receding decks the surface
# balance's iteration and clamp counts, which no draw moved), the numbers of the field files' DATASETAUXDATA lines that
# are integers (grid level, iteration, output number), and every value no draw moved at its printed digits: values the
# deck holds fixed (the uniform temperature of tensor_linear_2d and sealed_profile and the fields that follow it, the
# wall temperatures of skewed_3D and the slab, the times of the decks run with a fixed step or to a steady state) and
# computed ones (the time column of residual-history.dat on the decks whose step a stability limit sets, darcy.txt
# dp_last on w5 and tensor_linear_2d, the residual of residual-history.dat on skewed_3D and the bent deck, field3.tec
# rho on the transpiration deck). On a compiler that was not measured such a value may differ by more than one unit (a
# value printed with 17 significant digits moves by between 1.1 and 22.3 units for one unit in the last place of the
# double), or a count may differ; the test then fails on that variable; that compiler's floor (--floor) added to the
# bounds gives the variable a line when one of its draws moves it there too. The cure by a compiler's floor does not
# reach an iteration count, which the field files also write as a word (CYCLE): a reversed run that takes another number
# of iterations fails whatever the bounds.
#
# Planted defects, each refused on its own line (README.md lists them, and the check lines without one): the
# splitter's refusals; the bend's (serially, each by a copy of w5 that no other refusal rejects); the comparison's, on
# copies of the outputs and decks, one for each of its check lines but those README.md lists; the count gate's, one of
# them through the loop's own count check (deck_counts); the run's (a solver that exits non-zero, no residual history)
# and the set-up check's own (a deck the solver runs, a deck refused for another reason); decks reversed wrong: the
# reversed block's cell values in the old order (the deck check refuses it; the slab's also runs, and its material
# number, conductivity, density and heat capacity, copies of the deck's materials, must differ), its mesh not reversed
# in INPUT/ic.tec (it runs, the loop's own comparison, compare, refuses it), block 2's own faces 5 and 6 left
# unswapped along k on skewed_3D (the deck check refuses it; it runs, and the loop's own comparison refuses it), the
# partner records not renumbered, the index steps not negated, the other tangent's step negated instead (each refused
# by the deck check and by the solver's set-up). With --mpi N every deck and its reversals run on N ranks, the report
# of every run showing that each rank owns a block.
#
# --floor <out dir>: no test; the measurement the bounds come from: for each deck the null draw (the rewriting alone: it
# must move nothing), the eight draws, the reversals and the planted decks that run, each compared with the plain cut
# (reversed_compare.py --measure), and reversed_floor.py collect; then reversed_floor.py bounds and table on the out
# dirs of the compilers measured remake reversed_bounds.txt (from the draws) and the README's table. Serial, one thread.
set -u
src=$(cd "$1" && pwd); work=$2; bin=$3; shift 3
np=1; floor=""
while [[ $# -gt 0 ]]; do
  case $1 in
    --mpi) np=$2; shift 2 ;;
    --floor) floor=$2; shift 2 ;;
    *) echo "usage: run_reversed.sh <mirror dir> <work dir> <FUSS binary> [--mpi N] [--floor <out dir>]"; exit 2 ;;
  esac
done
root=$(cd "$src/../../.." && pwd)
split="$root/test/tools/split_blocks.py"; cmpy="$src/reversed_compare.py"; flr="$src/reversed_floor.py"
bounds="$src/reversed_bounds.txt"
export OMP_NUM_THREADS=1 KMP_STACKSIZE=100M
ulimit -s unlimited 2>/dev/null
rm -rf "$work"; mkdir -p "$work"

DECKS="skewed|steady-state/skewed_Plate|i j k|
skewed3d|numerics-features/skewed_3D|i j k|1
tensor|pyrolysis/darcy/tensor_linear_2d|i j k|9
w5|pyrolysis/ablation/smoothing/w5|i j k|
sealed|pyrolysis/darcy/sealed_profile/N020|i j k|13 1
slab|steady-state/multilayer_Slab|i|
transpiration|pyrolysis/exact/transpiration/N020|i|- 1
w5bent|pyrolysis/ablation/smoothing/w5|i||0.005"

run() {  # run <dir> <ranks>: the solver in <dir>, its log run.log; a run that fails stops the test
  mkdir -p "$1/OUTPUT"
  (cd "$1" && if [[ $2 -gt 1 ]]; then mpirun -np $2 "$bin"; else "$bin"; fi) < /dev/null > "$1/run.log" 2>&1 \
    || { echo "FAIL: $1: solver exit status $?"; tail -n 5 "$1/run.log"; exit 1; }
  [[ -s $1/OUTPUT/residual-history.dat ]] || { echo "FAIL: $1: no residual history"; tail -n 5 "$1/run.log"; exit 1; }
  if [[ $2 -gt 1 ]]; then
    python3 "$src/owns_all.py" "$1/run.log" $2 || { echo "FAIL: $1: a rank without a block"; exit 1; }
  fi
}
source_bent() {  # the deck's node columns bent by $amp into $w/src, which becomes the source $s of its cuts
  python3 "$flr" bend "$s" "$amp" "$w/src" > "$w/src.bend.log" 2>&1 \
    || { echo "FAIL: bend of $s by $amp"; cat "$w/src.bend.log"; exit 1; }
  s="$w/src"
}
split2() {  # split2 <source> <out> <axis or "">: the source cut 2 x 1, block 2 reversed along the axis if one is given
  local s=$1 o=$2 a=$3
  local rev=(); [[ -n $a ]] && rev=(--reverse 2:$a)
  (cd "$root" && python3 "$split" "${rev[@]}" "$s" 2 1 "$o") > "$o.split.log" 2>&1 \
    || { echo "FAIL: split of $s ${rev[*]}"; cat "$o.split.log"; exit 1; }
}
deck_check() {  # deck_check <plain> <reversed> <axis> <name>: INPUT and MESH the plain cut's under the renumbering
  local sub
  for sub in INPUT MESH; do
    [[ -d $1/$sub ]] || continue
    python3 "$cmpy" "$1/$sub" "$2/$sub" --block=2 --axis=$3 --deck > "$work/$4-deck-$sub.log" \
      || { echo "FAIL: $4: the reversed deck is not the plain cut renumbered ($sub)"; cat "$work/$4-deck-$sub.log"
           exit 1; }
  done
}
counts_gate() {  # counts_gate <dir> <iterations or -> [<sweeps of every darcy.txt row>]: the counts the deck fixes
  python3 - "$1/OUTPUT" "$2" "${3:-}" <<'PY'
import os, sys
out, it, sw = sys.argv[1], sys.argv[2], sys.argv[3]
rows = [l.split() for l in open(os.path.join(out, "residual-history.dat")) if l.split()]
last = int(rows[-1][0])
if it != "-" and last != int(it):
    sys.exit("%s: %d iterations, the deck fixes %s" % (out, last, it))
msg = "%d iterations%s" % (last, "" if it != "-" else " (not fixed by the deck)")
if sw:
    d = [l.split() for l in open(os.path.join(out, "darcy.txt")) if l.split() and not l.lstrip().startswith("#")]
    iters = sorted(set(int(r[0]) for r in d))
    bad = [r for r in d if int(r[3]) != int(sw)]
    if len(iters) != last or bad:
        sys.exit("%s: darcy.txt has %d iterations, %d rows not of %s sweep(s) (the first %s)"
                 % (out, len(iters), len(bad), sw, bad[0] if bad else "-"))
    msg += ", %d darcy.txt rows of %s sweep each" % (len(d), sw)
print("%s: %s, as the deck fixes" % (out, msg))
PY
}
deck_counts() {  # deck_counts <dir> <label> <iterations or -> [<sweeps>]: counts_gate, a count off stops the test
  counts_gate "$1" "${@:3}" || { echo "FAIL: $2: a count the deck fixes"; exit 1; }
}
compare() {  # compare <name> <plain> <reversed> <axis> <deck>: the outputs under the bounds
  python3 "$cmpy" "$2/OUTPUT" "$3/OUTPUT" --block=2 --axis=$4 --bounds="$bounds:$5" > "$work/$1.cmp.log" \
    || { echo "FAIL: $1: the reversed run is not the plain run renumbered"; grep -E "EXCEEDS|^FAIL" "$work/$1.cmp.log"
         exit 1; }
  echo "$1: $(grep -c '^  within' "$work/$1.cmp.log") variables differ, each within its bound (without a line: one" \
       "unit);" \
       "$(grep '^count' "$work/$1.cmp.log" | sed 's/^count //' | tr '\n' ';' | sed 's/;$//')"
}
measure() {  # measure <out dir> <deck> <variant> <plain> <other> <block> <axis>: the floor's comparison
  python3 "$cmpy" "$4/OUTPUT" "$5/OUTPUT" --block=$6 --axis=$7 --measure > "$1/$2-$3.measure"
  echo "$2 $3: $(tail -1 "$1/$2-$3.measure" | cut -c1-40)"
}

# planted decks: <reversed deck> edited in place (python on its files; Renumber from reversed_compare.py)
wrong_cells() {  # the reversed block's cell values back in the old order, its nodes kept (INPUT/ic.tec)
  python3 - "$1/INPUT/ic.tec" <<'PY'
import re, sys
p = sys.argv[1]; L = open(p).read().split("\n")
z = [i for i, l in enumerate(L) if l.lstrip().upper().startswith("ZONE")]
names = [t.strip('"') for t in re.split(r"[\s,]+", L[0].split("=", 1)[1]) if t.strip('"')]
h = L[z[1]]
I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % k, h).group(1)) for k in "IJK")
end = z[2] if len(z) > 2 else len(L)
toks = " ".join(L[z[1] + 1:end]).split()
n, c = I * J * K, max(I - 1, 1) * max(J - 1, 1) * max(K - 1, 1)
ci, cj = max(I - 1, 1), max(J - 1, 1)
out = toks[:3 * n]
for v in range(len(names) - 3):
    vals = toks[3 * n + v * c:3 * n + (v + 1) * c]
    out += [vals[(ci - 1 - m % ci) + ci * (m // ci)] for m in range(c)]   # along i, the reversal undone
assert len(out) == len(toks) and sorted(out) == sorted(toks)
L[z[1] + 1:end] = out
open(p, "w").write("\n".join(L))
PY
}
wrong_mesh() {  # INPUT/ic.tec of the plain cut in the reversed deck: the solver reads its nodes from ic.tec
  cp "$2/INPUT/ic.tec" "$1/INPUT/ic.tec"
}
wrong_partner() {  # block 1's connection records of the plain cut: the partner cells not renumbered
  python3 - "$1/INPUT/bc.txt" "$2/INPUT/bc.txt" <<'PY'
import sys
def recs(p):
    L = [l for l in open(p).read().split("\n") if l.strip()]
    out, n = [], 0
    while n < len(L):
        t = L[n].split()
        two = int(t[5]) in (101, 103, 301, 302, 303, 304, 305, 306, 307)
        out.append([L[n]] + ([L[n + 1]] if two else []))
        n += 2 if two else 1
    return out
mine, plain = recs(sys.argv[1]), recs(sys.argv[2])
key = lambda r: tuple(r[0].split()[:5])
pl = {key(r): r for r in plain if r[0].split()[0] == "1" and r[0].split()[5] == "101"}
n = 0
for i, r in enumerate(mine):
    if key(r) in pl and r != pl[key(r)]:
        mine[i] = pl[key(r)]; n += 1
assert n > 0
open(sys.argv[1], "w").write("\n".join(l for r in mine for l in r) + "\n")
PY
}
wrong_steps() {  # block 2's own connection records with the index steps 1 0 0 1: the tangent not negated
  python3 - "$1/INPUT/bc.txt" <<'PY'
import sys
L = open(sys.argv[1]).read().split("\n"); n, k = 0, 0
while n < len(L):
    t = L[n].split()
    if len(t) == 6 and t[0] == "2" and t[5] == "101":
        d = L[n + 1].split()
        if d[5:9] != ["1", "0", "0", "1"]:
            L[n + 1] = "".join("%8s" % x for x in d[:5] + ["1", "0", "0", "1"]); k += 1
    n += 1
assert k > 0
open(sys.argv[1], "w").write("\n".join(L))
PY
}
wrong_tangent() {  # the four index steps of every 101 record of block 2 and of every record naming block 2 negated:
                   # the step of the record's other tangent (block 2's own row, the partner's column) negated instead
                   # of the one along the reversed axis, the error of a tangent table with a face's two tangents swapped
  python3 - "$1/INPUT/bc.txt" <<'PY'
import sys
L = open(sys.argv[1]).read().split("\n"); n, k = 0, 0
while n < len(L):
    t = L[n].split()
    if len(t) == 6 and t[5] == "101":
        d = L[n + 1].split()
        if t[0] == "2" or d[0] == "2":
            L[n + 1] = "".join("%8s" % x for x in d[:5] + [str(-int(x)) for x in d[5:9]]); k += 1
        n += 2
        continue
    n += 1
assert k > 0
open(sys.argv[1], "w").write("\n".join(L))
PY
}
wrong_face() {  # block 2's own records along k keep the face they had before the reversal (5 and 6 not swapped),
                # their cells renumbered, grouped by face as the splitter groups them: the deck of a splitter that
                # renumbers a face's records and leaves its name
  python3 - "$1/INPUT/bc.txt" <<'PY'
import sys
L = open(sys.argv[1]).read().split("\n"); end = L.pop() if L and L[-1] == "" else None
recs, n, k = [], 0, 0
while n < len(L):
    m = 2 if n + 1 < len(L) and len(L[n + 1].split()) != 6 else 1
    recs.append(L[n:n + m]); n += m
for r in recs:
    t = r[0].split()
    if t[0] == "2" and t[4] in ("5", "6"):
        t[4] = "6" if t[4] == "5" else "5"
        r[0] = "".join("%8s" % x for x in t); k += 1
assert k > 0
recs.sort(key=lambda r: (int(r[0].split()[0]), int(r[0].split()[4])))
open(sys.argv[1], "w").write("\n".join([x for r in recs for x in r] + ([end] if end is not None else [])))
PY
}

if [[ -n $floor ]]; then
  mkdir -p "$floor"
  { md5sum "$bin"; strings -a "$bin" | grep "^GCC: (" | sort -u; } > "$floor/binary.txt" 2>&1
  # the compiler's name for the tables: FLOOR_LABEL, else the last GCC version in the binary's comment section
  echo "${FLOOR_LABEL:-$(grep "^GCC: (" "$floor/binary.txt" | sed -E 's/^GCC: \([^)]*\) ([0-9.]+).*/gfortran \1/' \
    | sort -V | tail -1)}" > "$floor/compiler.txt"
  while IFS='|' read -r name deck axes gate amp; do
    [[ -n $name ]] || continue
    s="$root/test/$deck"; w="$work/$name"; mkdir -p "$w"
    [[ -n $amp ]] && source_bent
    split2 "$s" "$w/plain" ""; run "$w/plain" 1
    for v in null 1 2 3 4 5 6 7 8; do
      python3 "$flr" perturb "$s" $v "$w/src-$v" >> "$floor/perturb.txt" || { echo "FAIL: perturb $name $v"; exit 1; }
      split2 "$w/src-$v" "$w/d$v" ""; run "$w/d$v" 1
      tag=d$v; [[ $v == null ]] && tag=null
      measure "$floor" $name $tag "$w/plain" "$w/d$v" 99 i
      rm -rf "$w/src-$v" "$w/d$v"
    done
    for a in $axes; do
      split2 "$s" "$w/r2$a" $a; run "$w/r2$a" 1
      measure "$floor" $name r2$a "$w/plain" "$w/r2$a" 2 $a
    done
    if [[ $name == slab || $name == transpiration ]]; then
      cp -r "$w/r2i" "$w/plantcells"; rm -rf "$w/plantcells/OUTPUT"; wrong_cells "$w/plantcells"
      run "$w/plantcells" 1; measure "$floor" $name plantcells "$w/plain" "$w/plantcells" 2 i
    fi
    if [[ $name == skewed ]]; then
      cp -r "$w/r2i" "$w/plantmesh"; rm -rf "$w/plantmesh/OUTPUT"; wrong_mesh "$w/plantmesh" "$w/plain"
      run "$w/plantmesh" 1; measure "$floor" $name plantmesh "$w/plain" "$w/plantmesh" 2 i
    fi
    if [[ $name == skewed3d ]]; then
      cp -r "$w/r2k" "$w/plantface"; rm -rf "$w/plantface/OUTPUT"; wrong_face "$w/plantface"
      run "$w/plantface" 1; measure "$floor" $name plantface "$w/plain" "$w/plantface" 2 k
    fi
    rm -rf "${w:?}"
  done <<< "$DECKS"
  for f in "$floor"/*-null.measure; do
    grep -q "none: every token compared is the same text" "$f" \
      || { echo "FAIL: $f: the rewriting alone moved"; exit 1; }
  done
  python3 "$flr" collect "$floor" || exit 1
  echo "floor written to $floor (floor.txt; the null draws moved nothing)"
  exit 0
fi

# ---------------------------------------------------------------------------------- the splitter's refusals
sk="$root/test/steady-state/skewed_Plate"
refuse_split() {  # refuse_split <what> <expected text> <source> <split_blocks.py arguments>
  local what=$1 text=$2 s=$3; shift 3
  local o="$work/refused-${what// /_}"
  (cd "$root" && python3 "$split" "$@" "$s" 2 1 "$o") > "$o.log" 2>&1 && { echo "FAIL: split $what: accepted"; exit 1; }
  [[ -e $o ]] && { echo "FAIL: split $what: refused, but $o was written"; exit 1; }
  grep -qF -- "$text" "$o.log" || { echo "FAIL: split $what: refused for another reason"; cat "$o.log"; exit 1; }
  echo "split $what: refused, nothing written, \"$text\""
}
refuse_split "axis x" "--reverse 2:x: expected B:AXIS, AXIS one of i, j, k" "$sk" --reverse 2:x
refuse_split "block 3 of 2" "--reverse 3:i: block 3, the split has blocks 1..2" "$sk" --reverse 3:i
refuse_split "no axis" "--reverse 2: expected B:AXIS" "$sk" --reverse 2
refuse_split "two reversals" "--reverse given 2 times: one block, one axis" "$sk" --reverse 1:i --reverse 2:j
refuse_split "307 in block 2" "--reverse: block 2 has a 307 face" "$root/test/pyrolysis/ablation/coupled307/run307" \
  --reverse 2:i
refuse_split "outflow direction" "--reverse: [FUSS-Pyrolysis] outflow-direction = " \
  "$root/test/pyrolysis/ablation/receding_front/front" --reverse 2:i
refuse_split "periodic 201" "type 201 (periodic connection" "$root/test/pyrolysis/darcy/periodic_static1"

# ---------------------------------------------------------------------------------- the bend's refusals (serial test)
refuse_bend() {  # refuse_bend <what> <expected text> <deck> <amplitude>: refused for that reason, nothing written
  local what=$1 text=$2 d=$3 a=$4 o="$work/bend-refused-${1// /_}"
  python3 "$flr" bend "$d" "$a" "$o" > "$o.log" 2>&1 && { echo "FAIL: bend $what: accepted"; exit 1; }
  [[ -e $o ]] && { echo "FAIL: bend $what: refused, but $o was written"; exit 1; }
  grep -qF -- "$text" "$o.log" || { echo "FAIL: bend $what: refused for another reason"; cat "$o.log"; exit 1; }
  echo "bend $what: refused, nothing written, \"$text\""
}
bend_plant() {  # bend_plant <name> <mode>: a copy of w5 with one defect that only one of the bend's refusals rejects
  python3 - "$src" "$root/test/pyrolysis/ablation/smoothing/w5" "$work/bend-plant-$1" "$2" <<'PY'
import os, shutil, sys
sys.path.insert(0, sys.argv[1])
import reversed_floor as rf
deck, p, mode = sys.argv[2:5]
shutil.copytree(deck, p, ignore=shutil.ignore_patterns("ic.tec") if mode == "no-ic" else None)
files = [os.path.join(p, f) for f in ("INPUT/ic.tec", "MESH/mesh.tec") if os.path.exists(os.path.join(p, f))]
for f in files if mode != "no-ic" else []:
    L = open(f).read().split("\n")
    first, n = rf.layout(L, f)
    if mode == "mesh" and f.endswith("mesh.tec"):    # one x of the mesh file moved: its strings differ from ic.tec's
        L[first] = " %.15E" % (float(L[first]) + 1.0e-3)
    elif mode == "format":                           # one x in another format, the same in both files
        L[first + 1] = " %.16E" % float(L[first + 1])
    elif mode == "flat":                             # every y 0, in both files
        L[first + n:first + 2 * n] = [" %.15E" % 0.0] * n
    open(f, "w").write("\n".join(L))
PY
  [[ $? -eq 0 ]] || { echo "FAIL: the bend's planted deck $1"; exit 1; }
}
if [[ $np -eq 1 ]]; then
  w5="$root/test/pyrolysis/ablation/smoothing/w5"
  refuse_bend "amplitude" "the amplitude 'inf' is not a finite number" "$w5" inf
  refuse_bend "amplitude nan" "the amplitude 'nan' is not a finite number" "$w5" nan
  bend_plant no-ic no-ic; refuse_bend "no ic.tec" "no INPUT/ic.tec" "$work/bend-plant-no-ic" 0.005
  bend_plant mesh mesh
  refuse_bend "mesh file" "its coordinate strings differ from INPUT/ic.tec's" "$work/bend-plant-mesh" 0.005
  bend_plant format format
  refuse_bend "format" "is not written as ' %.15E'" "$work/bend-plant-format" 0.005
  bend_plant flat flat; refuse_bend "flat" "the largest y is 0" "$work/bend-plant-flat" 0.005
fi

# ---------------------------------------------------------------------------------- the decks
while IFS='|' read -r name deck axes gate amp; do
  [[ -n $name ]] || continue
  s="$root/test/$deck"; w="$work/$name"; mkdir -p "$w"
  [[ -n $amp ]] && source_bent
  split2 "$s" "$w/plain" ""; run "$w/plain" $np
  [[ -n $gate ]] && deck_counts "$w/plain" "$name plain" $gate
  for a in $axes; do
    split2 "$s" "$w/r2$a" $a
    deck_check "$w/plain" "$w/r2$a" $a $name-r2$a
    run "$w/r2$a" $np
    [[ -n $gate ]] && deck_counts "$w/r2$a" "$name r2$a" $gate
    compare $name-r2$a "$w/plain" "$w/r2$a" $a $name
  done
done <<< "$DECKS"
[[ $np -gt 1 ]] && echo "every deck and its reversals ran on $np ranks"

# ---------------------------------------------------------------------------------- the comparison's own refusals
refuse_cmp() {  # refuse_cmp <plant> <expected text> <a> <b> <axis> <deck, or - for none>: that failure and no other
  local opt=(--bounds="$bounds:$6"); [[ $6 == - ]] && opt=()
  python3 "$cmpy" "$3" "$4" --block=2 --axis=$5 "${opt[@]}" > "$work/refuse.log" 2>&1 \
    && { echo "FAIL: planted $1: not refused"; exit 1; }
  grep -q "^RESULT FAIL (1)" "$work/refuse.log" && grep -qF -- "$2" "$work/refuse.log" \
    || { echo "FAIL: planted $1: not refused for that reason alone"; cat "$work/refuse.log"; exit 1; }
  echo "planted $1: refused, \"$2\""
}
refuse_deck() {  # refuse_deck <plant> <expected text> <plain> <reversed> <axis>: the deck check fails that file only
  python3 "$cmpy" "$3" "$4" --block=2 --axis=$5 --deck > "$work/refuse.log" 2>&1 \
    && { echo "FAIL: planted $1: the deck check passed it"; exit 1; }
  [[ $(grep -c "^FAIL " "$work/refuse.log") == 1 ]] && grep -qF -- "$2" "$work/refuse.log" \
    || { echo "FAIL: planted $1: the deck check refused it for another reason"; cat "$work/refuse.log"; exit 1; }
  echo "planted $1: deck check refused, \"$2\""
}
refuse_use() {  # refuse_use <plant> <expected text> <reversed_compare.py arguments>: refused, with that text
  local plant=$1 text=$2; shift 2
  python3 "$cmpy" "$@" > "$work/refuse.log" 2>&1 && { echo "FAIL: planted $plant: accepted"; exit 1; }
  grep -qF -- "$text" "$work/refuse.log" || { echo "FAIL: planted $plant: refused for another reason"
                                              cat "$work/refuse.log"; exit 1; }
  echo "planted $plant: refused, \"$text\""
}
bound_of() { awk -v d=$1 -v f=$2 -v v=$3 '$1 == d && $2 == f && $3 == v {print $5}' "$bounds"; }
plant_out() {  # plant_out <name> [<deck> <variant>]: fresh copies of a deck's plain (a) and reversed (b) outputs
  local d=${2:-skewed} v=${3:-r2i}
  rm -rf "$work/plant-$1"; mkdir -p "$work/plant-$1"
  cp -r "$work/$d/plain/OUTPUT" "$work/plant-$1/a"; cp -r "$work/$d/$v/OUTPUT" "$work/plant-$1/b"
}
plant_deck() {  # plant_deck <name> <deck> <variant>: a fresh copy of a reversed deck, no OUTPUT
  rm -rf "$work/plant-$1"; cp -r "$work/$2/$3" "$work/plant-$1"; rm -rf "$work/plant-$1/OUTPUT"
}
shift_T() {  # shift_T <field.tec> <k>: block 1's first T value moved by k times the largest |T| of the file
  python3 - "$1" "$2" <<'PY'
import re, sys
p, k = sys.argv[1], float(sys.argv[2]); L = open(p).read().split("\n")
names = [t.strip('"') for t in re.split(r"[\s,]+", [l for l in L if l.lstrip().upper().startswith("VARIABLES")][0]
                                        .split("=", 1)[1]) if t.strip('"')]
z = [i for i, l in enumerate(L) if l.lstrip().upper().startswith("ZONE")] + [len(L)]
first, scale = None, 0.0
for a, b in zip(z[:-1], z[1:]):
    I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % c, L[a]).group(1)) for c in "IJK")
    nc = max(I - 1, 1) * max(J - 1, 1) * max(K - 1, 1)
    skip = 3 * I * J * K + (names.index("T") - 3) * nc
    pos = [(i, j) for i in range(a + 1, b) for j in range(len(L[i].split()))]
    vals = [pos[m] for m in range(skip, skip + nc)]
    scale = max([scale] + [abs(float(L[i].split()[j])) for i, j in vals])
    first = first or vals[0]
i, j = first
t = L[i].split(); t[j] = "%.16E" % (float(t[j]) + k * scale); L[i] = " ".join(t)
open(p, "w").write("\n".join(L))
PY
}
shift_var() {  # shift_var <field.tec> <variable> <amount>: the first value of a cell-centred variable of block 1 moved
  python3 - "$1" "$2" "$3" <<'PY'
import re, sys
p, name, d = sys.argv[1], sys.argv[2], float(sys.argv[3]); L = open(p).read().split("\n")
names = [t.strip('"') for t in re.split(r"[\s,]+", [l for l in L if l.lstrip().upper().startswith("VARIABLES")][0]
                                        .split("=", 1)[1]) if t.strip('"')]
z = [i for i, l in enumerate(L) if l.lstrip().upper().startswith("ZONE")] + [len(L)]
assert re.search(r"\[4-%d\]\s*=\s*CELLCENTERED" % len(names), L[z[0]]), "the variables after x y z are not cell-centred"
I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % c, L[z[0]]).group(1)) for c in "IJK")
nc = max(I - 1, 1) * max(J - 1, 1) * max(K - 1, 1)
pos = [(i, j) for i in range(z[0] + 1, z[1]) for j in range(len(L[i].split()))]
i, j = pos[3 * I * J * K + (names.index(name) - 3) * nc]
t = L[i].split(); t[j] = "%.16E" % (float(t[j]) + d); L[i] = " ".join(t)
open(p, "w").write("\n".join(L))
PY
}
pedit() {  # pedit <mode> <file> [<value>]: one planted defect written into a copy of an output or deck file
  python3 - "$@" <<'PY'
import re, sys
mode, p = sys.argv[1], sys.argv[2]
arg = sys.argv[3] if len(sys.argv) > 3 else None
L = open(p).read().split("\n")


def isnum(t):
    try:
        float(t)
        return True
    except ValueError:
        return False


data = [i for i, l in enumerate(L) if l.split() and all(isnum(t) for t in l.split())]
zones = [i for i, l in enumerate(L) if l.lstrip().upper().startswith("ZONE")]


def values(z):   # the data lines of the zone on line z
    out, i = [], z + 1
    while i < len(L) and (not L[i].split() or all(isnum(t) for t in L[i].split())):
        out += [i] if L[i].split() else []
        i += 1
    return out


def sub(i, pat, new):
    s = re.sub(pat, new, L[i], count=1)
    assert s != L[i], "%s: nothing to change on %r" % (mode, L[i][:80])
    L[i] = s


if mode == "zone-drop":            # the last zone, with its values
    del L[zones[-1]:values(zones[-1])[-1] + 1]
elif mode == "zone-title":         # the second zone's face renamed to a face no block has
    sub(zones[1], r"(\bT\s*=\s*B\d+F)[1-6]\b", r"\g<1>9")
elif mode == "zone-packing":
    sub(zones[0], r"DATAPACKING\s*=\s*BLOCK", "DATAPACKING=POINT")
elif mode == "time-strip":
    sub(zones[0], r",?\s*SOLUTIONTIME\s*=\s*[^,\s]+", "")
elif mode == "time-set":
    sub(zones[0], r"(SOLUTIONTIME\s*=\s*)[^,\s]+", r"\g<1>" + arg)
elif mode == "units":              # the last row's token in column c moved by k units of its last printed digit: c:k
    c, k = (int(x) for x in arg.split(":"))
    parts = re.split(r"(\s+)", L[data[-1]])
    n = [m for m, x in enumerate(parts) if x and not x.isspace()][c - 1]
    m = re.fullmatch(r"([-+]?)(\d*)(\.?)(\d*)([eE][-+]?\d+)?", parts[n])
    assert m and (m.group(2) or m.group(4)), "units: %r is not a number" % parts[n]
    sign, digits = (-1 if m.group(1) == "-" else 1), m.group(2) + m.group(4)
    v = sign * int(digits) + k
    assert v * sign > 0 and len(str(abs(v))) <= len(digits), "units: %r moved by %d: its sign or width" % (parts[n], k)
    new = str(abs(v)).zfill(len(digits))
    parts[n] = m.group(1) + new[:len(m.group(2))] + m.group(3) + new[len(m.group(2)):] + (m.group(5) or "")
    L[data[-1]] = "".join(parts)
elif mode == "value-drop":         # the last value of the first zone
    i = values(zones[0])[-1]
    t = L[i].split()
    if len(t) == 1:
        del L[i]
    else:
        L[i] = " ".join(t[:-1])
elif mode == "coord":              # the first value (a coordinate) of the first zone moved by 1
    i = values(zones[0])[0]
    t = L[i].split()
    t[0] = "%.16E" % (float(t[0]) + 1.0)
    L[i] = " ".join(t)
elif mode == "text-add":
    L.insert(len(L) - 1 if L[-1] == "" else len(L), "# a planted line")
elif mode == "aux-nan":            # the number of a text line written nan
    sub([k for k, l in enumerate(L) if "DATASETAUXDATA FUSS_ITERATION" in l][0], r'= "[^"]*"', '= "nan"')
elif mode == "row-drop":
    del L[data[-1]]
elif mode == "row-short":
    L[data[-1]] = "  ".join(L[data[-1]].split()[:-1])
elif mode == "rows-none":
    L = [l for k, l in enumerate(L) if k not in set(data)]
elif mode == "row-nan":
    t = L[data[-1]].split()
    t[-1] = "nan"
    L[data[-1]] = "  ".join(t)
elif mode == "row-face":           # the face (column f of a table naming b i j k f) of the first row moved
    c = [l.lstrip("#").split() for l in L if l.startswith("#") and " f " in l + " "][0].index("f")
    t = L[data[0]].split()
    t[c] = "1" if t[c] != "1" else "2"
    L[data[0]] = "  ".join(t)
elif mode == "last-iteration-drop":   # the rows of the last iteration removed (darcy.txt)
    last = max(int(L[k].split()[0]) for k in data)
    L = [l for k, l in enumerate(L) if not (k in data and int(l.split()[0]) == last)]
elif mode == "byte":
    L.append("")
else:
    sys.exit("pedit: no mode %s" % mode)
open(p, "w").write("\n".join(L))
PY
}
bcedit() {  # bcedit <mode> <bc.txt>: one planted defect in a deck's boundary records (its first 302 record)
  python3 - "$1" "$2" <<'PY'
import sys
mode, p = sys.argv[1], sys.argv[2]
L = [l for l in open(p).read().split("\n") if l.strip()]
recs, n = [], 0
while n < len(L):
    two = int(L[n].split()[5]) in (101, 103, 301, 302, 303, 304, 305, 306, 307)
    recs.append([L[n]] + ([L[n + 1]] if two else []))
    n += 2 if two else 1
k = [m for m, r in enumerate(recs) if r[0].split()[5] == "302"][0]
t = recs[k][0].split()
if mode == "drop":
    del recs[k]
elif mode == "order":              # the first record last and the last first
    recs[0], recs[-1] = recs[-1], recs[0]
elif mode == "cell":
    t[1] = "999"
elif mode == "type":
    t[5] = "303"
elif mode == "data":
    assert "E+0" in recs[k][1]
    recs[k][1] = recs[k][1].replace("E+0", "E+1", 1)
else:
    sys.exit("bcedit: no mode %s" % mode)
if mode in ("cell", "type"):
    recs[k][0] = "".join("%8s" % x for x in t)
open(p, "w").write("\n".join(l for r in recs for l in r) + "\n")
PY
}

# the value checks
bT=$(bound_of skewed field.tec T)
[[ -n $bT ]] || { echo "FAIL: reversed_bounds.txt holds no bound for the skewed plate's T"; exit 1; }
P="$work/plant"
plant_out past; shift_T "$P-past/b/field.tec" $(python3 -c "print(repr(3 * $bT))")
refuse_cmp "T 3 bounds off" "EXCEEDS field.tec T" "$P-past/a" "$P-past/b" i skewed
plant_out inside; shift_T "$P-inside/b/field.tec" $(python3 -c "print(repr(0.3 * $bT))")
python3 "$cmpy" "$P-inside/a" "$P-inside/b" --block=2 --axis=i --bounds="$bounds:skewed" > "$work/accept.log" \
  || { echo "FAIL: planted T 0.3 bounds off: refused"; cat "$work/accept.log"; exit 1; }
echo "planted T 0.3 bounds off: accepted"
bU=$(bound_of sealed field.tec u_pg_2)
[[ -n $bU ]] || { echo "FAIL: reversed_bounds.txt holds no bound for the sealed deck's u_pg_2"; exit 1; }
plant_out abs sealed r2i; shift_var "$P-abs/b/field.tec" u_pg_2 $(python3 -c "print(repr(3 * $bU))")
refuse_cmp "u_pg_2 3 absolute bounds off (sealed)" "EXCEEDS field.tec u_pg_2" "$P-abs/a" "$P-abs/b" i sealed
plant_out zero; shift_var "$P-zero/b/field.tec" qvol 1.0
refuse_cmp "a variable zero in the plain run and without a bound" "EXCEEDS field.tec qvol" "$P-zero/a" "$P-zero/b" i \
  skewed
plant_out count; sed -i '$d' "$P-count/b/residual-history.dat"
python3 "$cmpy" "$P-count/a" "$P-count/b" --block=2 --axis=i --bounds="$bounds:skewed" > "$work/accept.log" \
  && grep -q "^count residual-history.dat rows: .*(differ: printed, not gated)" "$work/accept.log" \
  || { echo "FAIL: planted one iteration fewer: not printed and accepted"; cat "$work/accept.log"; exit 1; }
echo "planted one iteration fewer: printed, not gated"
# a value without a line: one unit of its last printed digit (the finer token's) accepted, two refused (w5's dp_last is
# the same text in the plain and the reversed run with every compiler measured, so the plant is its only difference); an
# exact zero against a value below its printed digits refused, and an integer one off; one unit in a value whose line
# bounds it below that refused by its bound
[[ -z $(bound_of w5 darcy.txt dp_last) && -z $(bound_of skewed field.tec qvol) \
   && -z $(bound_of skewed residual-history.dat col1) ]] \
  || { echo "FAIL: reversed_bounds.txt gives w5's dp_last, the skewed plate's qvol or its iteration column a line"
       exit 1; }
plant_out unit1 w5 r2i; pedit units "$P-unit1/b/darcy.txt" 6:1
python3 "$cmpy" "$P-unit1/a" "$P-unit1/b" --block=2 --axis=i --bounds="$bounds:w5" > "$work/accept.log" \
  && grep -qE "^  within darcy.txt dp_last: [0-9]+ / [0-9]+ tokens, no line, each within one unit" "$work/accept.log" \
  || { echo "FAIL: planted one unit off in a value without a line: not accepted"; cat "$work/accept.log"; exit 1; }
echo "planted one unit off in a value without a line: accepted"
plant_out unit2 w5 r2i; pedit units "$P-unit2/b/darcy.txt" 6:2
refuse_cmp "two units off in a value without a line" "EXCEEDS darcy.txt dp_last" "$P-unit2/a" "$P-unit2/b" i w5
plant_out tiny; shift_var "$P-tiny/b/field.tec" qvol 5e-18
refuse_cmp "an exact zero against a value below its printed digits" "EXCEEDS field.tec qvol" "$P-tiny/a" "$P-tiny/b" i \
  skewed
plant_out int1; pedit units "$P-int1/b/residual-history.dat" 1:1
refuse_cmp "an integer one off" "EXCEEDS residual-history.dat col1" "$P-int1/a" "$P-int1/b" i skewed
{ cat "$bounds"; echo "w5 darcy.txt dp_last rel 1e-12"; } > "$P-boundsline.txt"
python3 "$cmpy" "$P-unit1/a" "$P-unit1/b" --block=2 --axis=i --bounds="$P-boundsline.txt:w5" > "$work/refuse.log" 2>&1 \
  && { echo "FAIL: planted one unit off in a value whose line bounds it below that: accepted"; exit 1; }
grep -q "^RESULT FAIL (1)" "$work/refuse.log" \
  && grep -q "EXCEEDS darcy.txt dp_last: .*, bound 1.00e-12$" "$work/refuse.log" \
  || { echo "FAIL: planted one unit off in a value whose line bounds it below that: not refused by its bound alone"
       cat "$work/refuse.log"; exit 1; }
echo "planted one unit off in a value whose line bounds it below that: refused, \"bound 1.00e-12\""
# an integer SOLUTIONTIME (a count): printed and not gated under the bounds, refused without them
plant_out time-int; pedit time-set "$P-time-int/a/field.tec" -2471; pedit time-set "$P-time-int/b/field.tec" -2470
python3 "$cmpy" "$P-time-int/a" "$P-time-int/b" --block=2 --axis=i --bounds="$bounds:skewed" > "$work/accept.log" \
  && grep -q "^count field.tec SOLUTIONTIME (iterations): -2471 original, -2470 reversed (differ: printed, not" \
       "$work/accept.log" \
  || { echo "FAIL: planted an integer SOLUTIONTIME that differs: not printed and accepted"; cat "$work/accept.log"
       exit 1; }
echo "planted an integer SOLUTIONTIME that differs: printed, not gated"
refuse_use "an integer SOLUTIONTIME that differs, without the bounds" \
  "field.tec: zone Block1: SOLUTIONTIME -2471 vs -2470" "$P-time-int/a" "$P-time-int/b" --block=2 --axis=i
# NaN and infinity
plant_out nan; shift_T "$P-nan/b/field.tec" nan
refuse_cmp "NaN in a zone" "field.tec: a NaN or an infinity" "$P-nan/a" "$P-nan/b" i skewed
plant_out time-nan; pedit time-set "$P-time-nan/b/field.tec" NaN
refuse_cmp "SOLUTIONTIME NaN in the reversed run" "field.tec: a NaN or an infinity" "$P-time-nan/a" "$P-time-nan/b" i \
  skewed
plant_out time-nan2; pedit time-set "$P-time-nan2/a/field.tec" NaN; pedit time-set "$P-time-nan2/b/field.tec" NaN
refuse_cmp "SOLUTIONTIME NaN in both runs" "field.tec: a NaN or an infinity" "$P-time-nan2/a" "$P-time-nan2/b" i skewed
plant_out time-word; pedit time-set "$P-time-word/b/field.tec" none
refuse_cmp "SOLUTIONTIME not a number" "EXCEEDS field.tec SOLUTIONTIME" "$P-time-word/a" "$P-time-word/b" i skewed
plant_out aux; pedit aux-nan "$P-aux/a/field.tec"; pedit aux-nan "$P-aux/b/field.tec"
refuse_cmp "nan in a text line of both runs" "field.tec: a NaN or an infinity" "$P-aux/a" "$P-aux/b" i skewed
plant_out row-nan sealed r2i; pedit row-nan "$P-row-nan/b/energy-budget.txt"
refuse_cmp "NaN in a table of rows" "energy-budget.txt: a NaN or an infinity" "$P-row-nan/a" "$P-row-nan/b" i sealed
plant_out face-nan w5 r2i; pedit row-nan "$P-face-nan/b/seb.txt"
refuse_cmp "NaN in a table by face" "seb.txt: a NaN or an infinity" "$P-face-nan/a" "$P-face-nan/b" i w5
# files
plant_out one-side; rm "$P-one-side/b/wall.tec"
refuse_cmp "a file of the plain run only" "only in the original side: wall.tec" "$P-one-side/a" "$P-one-side/b" i skewed
plant_out other-side; cp "$P-other-side/b/residual-history.dat" "$P-other-side/b/extra.dat"
refuse_cmp "a file of the reversed run only" "only in the reversed side: extra.dat" "$P-other-side/a" \
  "$P-other-side/b" i skewed
plant_out neither; rm "$P-neither/a/wall.tec" "$P-neither/b/wall.tec"
refuse_cmp "a bounded file in neither run" "wall.tec: a file the bounds name for the deck, in neither folder" \
  "$P-neither/a" "$P-neither/b" i skewed
# text lines
plant_out word; sed -i 's/FUSS_RES_REFERENCE/FUSS_RES_REFERENCX/' "$P-word/b/field.tec"
refuse_cmp "a word of a text line" "field.tec: 1 text lines differ in their words" "$P-word/a" "$P-word/b" i skewed
plant_out text; pedit text-add "$P-text/b/residual-history.dat"
refuse_cmp "a text line more" "residual-history.dat: text lines differ (0 vs 1 lines)" "$P-text/a" "$P-text/b" i skewed
# zones
plant_out zones; pedit zone-drop "$P-zones/b/wall.tec"
refuse_cmp "a zone fewer" "wall.tec: STRUCTURE (6 vs 5 zones)" "$P-zones/a" "$P-zones/b" i skewed
plant_out title; pedit zone-title "$P-title/b/wall.tec"
refuse_cmp "a zone renamed" "wall.tec: zone B1F3 has no zone B1F3 in the reversed file" "$P-title/a" "$P-title/b" i \
  skewed
plant_out packing; pedit zone-packing "$P-packing/b/field.tec"
refuse_cmp "a zone line" "field.tec: zone Block1: the zone lines differ" "$P-packing/a" "$P-packing/b" i skewed
plant_out time-one; pedit time-strip "$P-time-one/b/field.tec"
refuse_cmp "SOLUTIONTIME on one side" "field.tec: zone Block1: SOLUTIONTIME on one side only" "$P-time-one/a" \
  "$P-time-one/b" i skewed
plant_out short; pedit value-drop "$P-short/b/field.tec"
refuse_cmp "a value fewer in a zone" "field.tec: zone Block1: STRUCTURE (dims" "$P-short/a" "$P-short/b" i skewed
plant_out short2; pedit value-drop "$P-short2/a/field.tec"; pedit value-drop "$P-short2/b/field.tec"
refuse_cmp "a value fewer in a zone of both runs" \
  "field.tec: zone Block1: STRUCTURE (2785 tokens, its variables need 2786)" "$P-short2/a" "$P-short2/b" i skewed
# tables of rows, tables by face
plant_out rows sealed r2i; pedit row-drop "$P-rows/b/energy-budget.txt"
refuse_cmp "a row fewer in a table of rows" "energy-budget.txt: STRUCTURE (2 vs 1 rows)" "$P-rows/a" "$P-rows/b" i \
  sealed
plant_out row-short sealed r2i; pedit row-short "$P-row-short/b/energy-budget.txt"
refuse_cmp "a value fewer in a row" "energy-budget.txt: STRUCTURE (a row of" "$P-row-short/a" "$P-row-short/b" i sealed
plant_out no-rows sealed r2i
pedit rows-none "$P-no-rows/a/energy-budget.txt"; pedit rows-none "$P-no-rows/b/energy-budget.txt"
refuse_cmp "no row in both runs" "energy-budget.txt: no data token" "$P-no-rows/a" "$P-no-rows/b" i sealed
plant_out face-rows w5 r2i; pedit row-drop "$P-face-rows/b/seb.txt"
refuse_cmp "a row fewer in a table by face" "seb.txt: STRUCTURE (" "$P-face-rows/a" "$P-face-rows/b" i w5
plant_out face w5 r2i; pedit row-face "$P-face/b/seb.txt"
refuse_cmp "a row's face" "seb.txt: rows not paired by face" "$P-face/a" "$P-face/b" i w5
plant_out face-short w5 r2i; pedit row-short "$P-face-short/b/seb.txt"
refuse_cmp "a value fewer in a row by face" "seb.txt: STRUCTURE (row" "$P-face-short/a" "$P-face-short/b" i w5
rm -rf "$P-cells"; mkdir -p "$P-cells/a" "$P-cells/b"
cp "$work/w5/plain/OUTPUT/seb.txt" "$P-cells/a/"; cp "$work/w5/r2i/OUTPUT/seb.txt" "$P-cells/b/"
refuse_cmp "a table by face without its block's zone" "seb.txt: no zone of block 2 in the folder" "$P-cells/a" \
  "$P-cells/b" i -
# the arguments, the folders, the bounds file
refuse_use "an axis that is not i, j or k" "reversed_compare.py <original> <reversed>" "$P-past/a" "$P-past/b" \
  --block=2 --axis=x
refuse_use "a folder missing" "FAIL directory missing" "$P-past/a" "$work/no-such-folder" --block=2 --axis=i
mkdir -p "$P-empty/a" "$P-empty/b"
refuse_use "two empty folders" "no file to compare in" "$P-empty/a" "$P-empty/b" --block=2 --axis=i --deck
echo "skewed field.tec T rel" > "$P-bounds4.txt"
refuse_use "a bounds line of four fields" "line 1: not 'deck file variable rel|abs bound'" "$P-past/a" "$P-past/b" \
  --block=2 --axis=i --bounds="$P-bounds4.txt:skewed"
echo "skewed field.tec T rel nan" > "$P-boundsnan.txt"
refuse_use "a bound not a finite number" "the bound nan is not a finite number >= 0" "$P-past/a" "$P-past/b" --block=2 \
  --axis=i --bounds="$P-boundsnan.txt:skewed"
refuse_use "a deck the bounds file does not name" "no bound for the deck nodeck" "$P-past/a" "$P-past/b" --block=2 \
  --axis=i --bounds="$bounds:nodeck"

# ---------------------------------------------------------------------------------- the deck check's own refusals
w="$work/skewed"
plant_deck drop skewed r2i; bcedit drop "$P-drop/INPUT/bc.txt"
refuse_deck "a record fewer" "bc.txt: STRUCTURE (" "$w/plain/INPUT" "$P-drop/INPUT" i
plant_deck order skewed r2i; bcedit order "$P-order/INPUT/bc.txt"
refuse_deck "records out of order" "bc.txt: the reversed file is not grouped by block, then face 1..6" \
  "$w/plain/INPUT" "$P-order/INPUT" i
plant_deck cell skewed r2i; bcedit cell "$P-cell/INPUT/bc.txt"
refuse_deck "a record's cell" "in the reversed file" "$w/plain/INPUT" "$P-cell/INPUT" i
plant_deck type skewed r2i; bcedit type "$P-type/INPUT/bc.txt"
refuse_deck "a record's type" ": type 302 vs 303" "$w/plain/INPUT" "$P-type/INPUT" i
plant_deck data skewed r2i; bcedit data "$P-data/INPUT/bc.txt"
refuse_deck "a record's data line" ": data line [" "$w/plain/INPUT" "$P-data/INPUT" i
plant_deck time skewed r2i; pedit time-set "$P-time/INPUT/ic.tec" 1.0
refuse_deck "the initial field's time" "ic.tec: 1 variables differ" "$w/plain/INPUT" "$P-time/INPUT" i
plant_deck byte skewed r2i; pedit byte "$P-byte/INPUT/phase.txt"
refuse_deck "a byte of the phase file" "phase.txt: not byte for byte the same" "$w/plain/INPUT" "$P-byte/INPUT" i
plant_deck mesh skewed r2i; pedit coord "$P-mesh/MESH/mesh.tec"
( deck_check "$w/plain" "$P-mesh" i plant-mesh ) > "$work/refuse.log" 2>&1 \
  && { echo "FAIL: planted a coordinate of MESH: the deck check passed it"; exit 1; }
grep -qF "the reversed deck is not the plain cut renumbered (MESH)" "$work/refuse.log" \
  || { echo "FAIL: planted a coordinate of MESH: refused for another reason"; cat "$work/refuse.log"; exit 1; }
echo "planted a coordinate of MESH: deck check refused, \"the reversed deck is not the plain cut renumbered (MESH)\""

# ---------------------------------------------------------------------------------- the count gate's own refusals
sl="$work/sealed"
rm -rf "$P-sweep"; cp -r "$sl/r2i" "$P-sweep"
python3 - "$P-sweep/OUTPUT/darcy.txt" <<'PY'
import sys
L = open(sys.argv[1]).read().split("\n")
i = [k for k, l in enumerate(L) if l.split() and not l.startswith("#")][4]
t = L[i].split(); t[3] = "2"; L[i] = "  ".join(t)
open(sys.argv[1], "w").write("\n".join(L))
PY
counts_gate "$P-sweep" 13 1 > "$work/refuse.log" 2>&1 && { echo "FAIL: planted second sweep: not refused"; exit 1; }
grep -q "rows not of 1 sweep" "$work/refuse.log" || { echo "FAIL: planted second sweep: refused for another reason"
                                                     cat "$work/refuse.log"; exit 1; }
echo "planted second sweep in one step of sealed_profile: refused," \
     "\"$(grep -oE 'darcy.txt has .*' "$work/refuse.log")\""
rm -rf "$P-iter"; cp -r "$sl/r2i" "$P-iter"
tail -1 "$P-iter/OUTPUT/residual-history.dat" | awk '{ $1 = $1 + 1; print }' >> "$P-iter/OUTPUT/residual-history.dat"
( deck_counts "$P-iter" "sealed r2i planted" 13 1 ) > "$work/refuse.log" 2>&1 \
  && { echo "FAIL: planted iteration: not refused"; exit 1; }
grep -q "^FAIL: sealed r2i planted: a count the deck fixes" "$work/refuse.log" \
  && grep -q "14 iterations, the deck fixes 13" "$work/refuse.log" \
  || { echo "FAIL: planted iteration: refused for another reason"; cat "$work/refuse.log"; exit 1; }
echo "planted fourteenth iteration of sealed_profile, through the loop's count check: refused," \
     "\"a count the deck fixes\", \"14 iterations, the deck fixes 13\""
rm -rf "$P-darcy"; cp -r "$sl/r2i" "$P-darcy"; pedit last-iteration-drop "$P-darcy/OUTPUT/darcy.txt"
counts_gate "$P-darcy" 13 1 > "$work/refuse.log" 2>&1 \
  && { echo "FAIL: planted iteration missing from darcy.txt: not refused"; exit 1; }
grep -q "darcy.txt has 12 iterations, 0 rows" "$work/refuse.log" \
  || { echo "FAIL: planted iteration missing from darcy.txt: refused for another reason"; cat "$work/refuse.log"
       exit 1; }
echo "planted the last iteration missing from sealed_profile's darcy.txt: refused," \
     "\"$(grep -oE 'darcy.txt has .*' "$work/refuse.log")\""
rm -rf "$P-sweep-t"; cp -r "$work/transpiration/r2i" "$P-sweep-t"
python3 - "$P-sweep-t/OUTPUT/darcy.txt" <<'PY'
import sys
L = open(sys.argv[1]).read().split("\n")
i = [k for k, l in enumerate(L) if l.split() and not l.startswith("#")][-1]
t = L[i].split(); t[3] = "2"; L[i] = "  ".join(t)
open(sys.argv[1], "w").write("\n".join(L))
PY
counts_gate "$P-sweep-t" - 1 > "$work/refuse.log" 2>&1 \
  && { echo "FAIL: planted second sweep (iterations not fixed): not refused"; exit 1; }
grep -q "rows not of 1 sweep" "$work/refuse.log" \
  || { echo "FAIL: planted second sweep (iterations not fixed): refused for another reason"; cat "$work/refuse.log"
       exit 1; }
echo "planted second sweep in the last step of the transpiration deck: refused," \
     "\"$(grep -oE 'darcy.txt has .*' "$work/refuse.log")\""

# ---------------------------------------------------------------------------------- the run's own refusals
stub() { printf '#!/bin/sh\n%s\n' "$2" > "$1"; chmod +x "$1"; }
plant_deck run skewed3d r2i
stub "$P-exit3" "exit 3"
( bin="$P-exit3"; run "$P-run" 1 ) > "$work/refuse.log" 2>&1 \
  && { echo "FAIL: planted solver exit 3: accepted"; exit 1; }
grep -qF "solver exit status 3" "$work/refuse.log" \
  || { echo "FAIL: planted solver exit 3: refused for another reason"; cat "$work/refuse.log"; exit 1; }
echo "planted a solver that exits 3: refused, \"solver exit status 3\""
rm -rf "$P-run/OUTPUT"; stub "$P-exit0" "exit 0"
( bin="$P-exit0"; run "$P-run" 1 ) > "$work/refuse.log" 2>&1 && { echo "FAIL: planted no output: accepted"; exit 1; }
grep -qF "no residual history" "$work/refuse.log" \
  || { echo "FAIL: planted no output: refused for another reason"; cat "$work/refuse.log"; exit 1; }
echo "planted a solver that exits 0 and writes nothing: refused, \"no residual history\""

# ---------------------------------------------------------------------------------- decks reversed wrong
for name in slab transpiration; do
  w="$work/$name"; p="$work/wrongcells-$name"
  rm -rf "$p"; cp -r "$w/r2i" "$p"; rm -rf "$p/OUTPUT"; wrong_cells "$p"
  python3 "$cmpy" "$w/plain/INPUT" "$p/INPUT" --block=2 --axis=i --deck > "$work/refuse.log" \
    && { echo "FAIL: planted $name cells in the old order: the deck check passed it"; exit 1; }
  grep -qE "ic.tec: zone B2-SP: [0-9]+ tokens differ" "$work/refuse.log" \
    || { echo "FAIL: planted $name cells: the deck check refused it for another reason"; cat "$work/refuse.log"
         exit 1; }
  echo "planted $name cells in the old order: deck check refused," \
       "\"$(grep -oE 'ic.tec: zone B2-SP: [0-9]+ tokens differ' "$work/refuse.log")\""
done
# the slab's planted deck also runs: its material number, conductivity, density and heat capacity are copies of the
# deck's materials (no line), so in the run they must differ, each refused as a different text; the temperatures' catch,
# a measured one, is in README.md and is not asserted here
p="$work/wrongcells-slab"; w="$work/slab"
run "$p" $np
python3 "$cmpy" "$w/plain/OUTPUT" "$p/OUTPUT" --block=2 --axis=i --bounds="$bounds:slab" > "$work/refuse.log" \
  && { echo "FAIL: planted slab cells in the old order: the run comparison passed it"; exit 1; }
for v in matID k rho cs; do
  grep -qE "^  EXCEEDS field.tec $v: [0-9]+ / [0-9]+ tokens" "$work/refuse.log" \
    || { echo "FAIL: planted slab cells: field.tec $v not refused"; grep -E "EXCEEDS|^FAIL" "$work/refuse.log"
         exit 1; }
done
echo "planted slab cells in the old order: the exact quantities differ in the run," \
     "$(grep -oE "^  EXCEEDS field.tec (matID|k|rho|cs): [0-9]+ / [0-9]+" "$work/refuse.log" | sed 's/^  EXCEEDS //' \
        | tr '\n' ';' | sed 's/;$//')"
w="$work/skewed"; p="$work/wrongmesh"
rm -rf "$p"; cp -r "$w/r2i" "$p"; rm -rf "$p/OUTPUT"; wrong_mesh "$p" "$w/plain"
run "$p" $np
( compare plant-wrongmesh "$w/plain" "$p" i skewed ) > "$work/refuse.log" 2>&1 \
  && { echo "FAIL: planted mesh not reversed in ic.tec: the run comparison passed it"; exit 1; }
grep -q "^FAIL: plant-wrongmesh: the reversed run is not the plain run renumbered" "$work/refuse.log" \
  && grep -q "EXCEEDS field.tec T" "$work/refuse.log" \
  || { echo "FAIL: planted mesh not reversed: refused for another reason"; cat "$work/refuse.log"; exit 1; }
echo "planted mesh not reversed in ic.tec (skewed plate along i), through the loop's comparison: it ran, refused," \
     "$(grep -m1 -oE 'EXCEEDS field.tec T: .*' "$work/refuse.log" | cut -c1-80)"
w="$work/skewed3d"; p="$work/wrongface"
rm -rf "$p"; cp -r "$w/r2k" "$p"; rm -rf "$p/OUTPUT"; wrong_face "$p"
refuse_deck "own face not swapped (skewed_3D along k)" "record [2, 1, 1, 1, 5] has no record [2, 1, 1, 4, 6]" \
  "$w/plain/INPUT" "$p/INPUT" k
run "$p" $np
( compare plant-face "$w/plain" "$p" k skewed3d ) > "$work/refuse.log" 2>&1 \
  && { echo "FAIL: planted own face not swapped: the run comparison passed it"; exit 1; }
grep -q "^FAIL: plant-face: the reversed run is not the plain run renumbered" "$work/refuse.log" \
  && grep -q "EXCEEDS diagnostic.tec E" "$work/refuse.log" \
  || { echo "FAIL: planted own face not swapped: refused for another reason"; cat "$work/refuse.log"; exit 1; }
echo "planted own face not swapped (skewed_3D along k), through the loop's comparison: it ran, refused," \
     "$(grep -m1 -oE 'EXCEEDS diagnostic.tec E: .*' "$work/refuse.log" | cut -c1-80)"
w="$work/skewed"
setup_refused() {  # setup_refused <plant> <dir> <expected text>: the solver refuses the deck at set-up, exit not 0
  (cd "$2" && mkdir -p OUTPUT && if [[ $np -gt 1 ]]; then mpirun -np $np "$bin"; else "$bin"; fi) < /dev/null \
    > "$2/run.log" 2>&1
  local rc=$?
  [[ $rc -ne 0 ]] || { echo "FAIL: planted $1: the solver ran it (exit 0)"; exit 1; }
  grep -qF -- "$3" "$2/run.log" || { echo "FAIL: planted $1: refused for another reason (exit $rc)"
                                     tail -n 5 "$2/run.log"; exit 1; }
  echo "planted $1: refused at set-up (exit $rc), \"$3\""
}
p="$work/wrongpartner"; rm -rf "$p"; cp -r "$w/r2i" "$p"; rm -rf "$p/OUTPUT"; wrong_partner "$p" "$w/plain"
refuse_deck "partner records not renumbered (skewed plate along i)" ": partner [" "$w/plain/INPUT" "$p/INPUT" i
setup_refused "partner records not renumbered (skewed plate along i)" "$p" \
  "no connection record at the cell and face it points at"
p="$work/wrongsteps"; rm -rf "$p"; cp -r "$w/r2j" "$p"; rm -rf "$p/OUTPUT"; wrong_steps "$p"
refuse_deck "index steps not negated (skewed plate along j)" ": index steps [" "$w/plain/INPUT" "$p/INPUT" j
setup_refused "index steps not negated (skewed plate along j)" "$p" "Metric tensor: degenerate or inverted cell"
for x in skewed:j skewed:k skewed3d:k; do
  d=${x%%:*}; a=${x##*:}; w="$work/$d"; p="$work/wrongtangent-$d-$a"
  rm -rf "$p"; cp -r "$w/r2$a" "$p"; rm -rf "$p/OUTPUT"; wrong_tangent "$p"
  refuse_deck "the other tangent's step negated ($d along $a)" ": index steps [" "$w/plain/INPUT" "$p/INPUT" $a
  setup_refused "the other tangent's step negated ($d along $a)" "$p" "Metric tensor: degenerate or inverted cell"
done
# the set-up check's own refusals: a deck the solver runs, a deck refused with another text
p="$work/plant-honest"; rm -rf "$p"; cp -r "$work/skewed3d/r2i" "$p"; rm -rf "$p/OUTPUT"
( setup_refused "an honest deck" "$p" "Metric tensor" ) > "$work/refuse.log" 2>&1 \
  && { echo "FAIL: planted an honest deck: the set-up check accepted it as refused"; exit 1; }
grep -qF "the solver ran it (exit 0)" "$work/refuse.log" \
  || { echo "FAIL: planted an honest deck: not reported as run"; cat "$work/refuse.log"; exit 1; }
echo "planted an honest deck through the set-up check: \"the solver ran it (exit 0)\""
p="$work/wrongpartner"
( setup_refused "a deck refused for another reason" "$p" "Metric tensor: degenerate or inverted cell" ) \
  > "$work/refuse.log" 2>&1 && { echo "FAIL: planted another reason: the set-up check accepted it"; exit 1; }
grep -qF "refused for another reason" "$work/refuse.log" \
  || { echo "FAIL: planted another reason: not reported as such"; cat "$work/refuse.log"; exit 1; }
echo "planted a deck refused with another text through the set-up check: \"refused for another reason\""
echo "PASS: the eight decks give the same outputs with block 2 reversed, within their bounds"
