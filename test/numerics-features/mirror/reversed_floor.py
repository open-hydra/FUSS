#!/usr/bin/env python3
"""reversed_floor.py: the round-off floor of the test of opposite-handed blocks (run_reversed.sh --floor) and the
bounds made from it. Python 3.6, standard library only.

  reversed_floor.py perturb <deck> <seed|null> <out>
      a copy of the single-block deck in <out> (must not exist) whose node coordinates are each moved by -1, 0 or +1
      unit in the last place, drawn with random.Random(seed).randrange(3) - 1 in the order of INPUT/ic.tec (every x,
      then every y, then every z); MESH/mesh.tec, when present, gets the same move node by node (its coordinate
      strings must equal ic.tec's). A coordinate exactly zero is not moved (its draw is drawn and not applied: a move
      would make it a subnormal, which no difference the metrics take can see). "null" moves nothing: the files are
      rewritten the same way, so its run shows what the rewriting alone moves. The move is exact: the binary64 bits
      read as one ordered integer, plus the draw, back to a double; written with 17 significant digits, read back
      and checked bit for bit, every other line checked to be the source's.
  reversed_floor.py bend <deck> <A> <out>
      a copy of the single-block deck in <out> (the copy refuses an existing folder) whose node columns are bent:
      every node's x becomes x + A (y / H)^2, A finite, H the largest y of the mesh (not 0), in INPUT/ic.tec and, when
      present, in MESH/mesh.tec (its coordinate strings must equal ic.tec's); y and z are kept, so a grid line along j
      becomes a parabola whose node at y = 0 keeps its x and whose node at y = H moves by A. The coordinates must be
      written as ' %.15E' (so that a node the bend does not move keeps its text) and are written so; each file written
      is read back and checked: its bent lines are the text computed, every other line the source's.
  reversed_floor.py collect <floor dir>
      the logs of one floor run (<deck>-<variant>.measure: reversed_compare.py --measure against the plain cut) as
      one table, <floor dir>/floor.txt: deck, variant, file, variable, kind (rel: the variable's scale in the
      original is not zero; abs: it is), the largest difference over the scale (rel: the ratio the comparison prints,
      made from the unrounded difference and scale, not again from their printed digits) or the largest difference
      (abs).
  reversed_floor.py bounds <floor dir> [<floor dir> ...] [--factor=F]
      the bounds file of run_reversed.sh on stdout: for each deck, file and variable, F (default 100) times the
      largest of the eight draws over every floor dir (every compiler measured), rounded up to two significant
      digits. The reversals are not part of the floor: they are what the test judges, and a bound made from them
      would hold a defect of the reversed path that a remake absorbed. A variable that no draw moves has no line
      (held to one unit in its last printed place). Refused: a variable whose kind (rel or abs: its scale in the plain
      run zero or not) differs between two floor dirs, which no single bound can be made for.
  reversed_floor.py table <floor dir> [<floor dir> ...] [--factor=F] [--extra=FILE]
      the README's table (markdown) for the variables of SELECT: per floor dir the largest draw and each reversal,
      the bound, and the planted defect's value (from the planted variants of the first floor dir, or from FILE:
      lines "deck file variable value description" for the solver mutants, which no permanent planted defect can
      be)."""
import hashlib
import math
import os
import random
import re
import shutil
import struct
import sys

SIGN = 1 << 63
DRAWS = ["d%d" % s for s in range(1, 9)]
REVERSALS = ["r2i", "r2j", "r2k"]
SELECT = [("skewed", "field.tec", "T"), ("skewed", "wall.tec", "qw"), ("skewed", "diagnostic.tec", "dt"),
          ("skewed3d", "field.tec", "T"), ("skewed3d", "wall.tec", "qw"), ("skewed3d", "diagnostic.tec", "dt"),
          ("tensor", "field.tec", "p_pg"), ("tensor", "field.tec", "u_pg_1"), ("tensor", "field.tec", "mdot_pg"),
          ("w5", "field.tec", "T"), ("w5", "field.tec", "p_pg"), ("w5", "field.tec", "u_pg_1"),
          ("w5", "field.tec", "y"), ("w5", "wall.tec", "Tw"), ("w5", "seb.txt", "F"),
          ("w5bent", "field.tec", "T"), ("w5bent", "field.tec", "p_pg"), ("w5bent", "field.tec", "u_pg_1"),
          ("w5bent", "field.tec", "y"), ("w5bent", "wall.tec", "Tw"), ("w5bent", "seb.txt", "F"),
          ("sealed", "field.tec", "p_pg"), ("sealed", "field.tec", "u_pg_1"), ("sealed", "field.tec", "mdot_pg"),
          ("slab", "field.tec", "T"), ("slab", "field.tec", "matID"), ("slab", "wall.tec", "qw"),
          ("transpiration", "field1.tec", "T"), ("transpiration", "field.tec", "T"),
          ("transpiration", "field.tec", "p_pg"), ("transpiration", "field.tec", "u_pg_1")]
PLANTS = {"plantmesh": "mesh not reversed in ic.tec", "plantcells": "cell values in the old order",
          "plantface": "own face not swapped"}
MEASURE = re.compile(r"^  (\S+) (\S+): (\d+) / (\d+), (\S+), (\S+), (\S+), (\d+)$")


def die(msg):
    sys.stderr.write("reversed_floor.py: %s\n" % msg)
    sys.exit(2)


# ------------------------------------------------------------------ perturb
def ordered(v):
    n = struct.unpack("<Q", struct.pack("<d", v))[0]
    return -(n & (SIGN - 1)) if n & SIGN else n


def from_ordered(o):
    n = o if o >= 0 else (-o) | SIGN
    return struct.unpack("<d", struct.pack("<Q", n))[0]


def bits(v):
    return struct.unpack("<Q", struct.pack("<d", v))[0]


def layout(lines, path):
    """(first coordinate line, number of nodes) of a one-zone BLOCK file whose first three variables are x y z"""
    if not re.match(r'^\s*VARIABLES\s*=\s*"x"\s*"y"\s*"z"', lines[0]):
        die("%s: line 1 is not VARIABLES = \"x\" \"y\" \"z\" ..." % path)
    zones = [i for i, l in enumerate(lines) if l.lstrip().upper().startswith("ZONE")]
    if zones != [1]:
        die("%s: expected one ZONE line, on line 2 (found %s)" % (path, [z + 1 for z in zones]))
    z = lines[1]
    if "DATAPACKING=BLOCK" not in z.replace(" ", ""):
        die("%s: not DATAPACKING=BLOCK" % path)
    dims = [re.search(r"\b%s\s*=\s*(\d+)" % a, z) for a in "IJK"]
    if not all(dims):
        die("%s: no I, J, K on the ZONE line" % path)
    I, J, K = (int(m.group(1)) for m in dims)
    n = I * J * K
    for i in range(2, 2 + 3 * n):
        if len(lines[i].split()) != 1:
            die("%s: line %d holds %d tokens, one expected" % (path, i + 1, len(lines[i].split())))
    return 2, n


def perturb(deck, seed, out):
    if os.path.exists(out):
        die("%s exists" % out)
    files = [f for f in ("INPUT/ic.tec", "MESH/mesh.tec") if os.path.exists(os.path.join(deck, f))]
    if not files or files[0] != "INPUT/ic.tec":
        die("%s: no INPUT/ic.tec" % deck)
    src = {f: open(os.path.join(deck, f)).read().split("\n") for f in files}
    first, n = layout(src["INPUT/ic.tec"], "INPUT/ic.tec")
    coords = [l.strip() for l in src["INPUT/ic.tec"][first:first + 3 * n]]
    for f in files[1:]:
        fi, fn = layout(src[f], f)
        if fn != n or [l.strip() for l in src[f][fi:fi + 3 * n]] != coords:
            die("%s: its coordinate strings differ from INPUT/ic.tec's" % f)
    old = [float(t) for t in coords]
    if seed == "null":
        draw = [0] * (3 * n)
    else:
        rng = random.Random(int(seed))
        draw = [rng.randrange(3) - 1 for _ in range(3 * n)]
    move = [0 if v == 0.0 else s for v, s in zip(old, draw)]
    new = [from_ordered(ordered(v) + s) for v, s in zip(old, move)]
    if any(w != w or abs(w) == float("inf") for w in new):
        die("a coordinate moved to a value not finite")
    text = ["%.16E" % w for w in new]
    shutil.copytree(deck, out)
    md5 = {}
    for f in files:
        lines = list(src[f])
        lines[first:first + 3 * n] = [" " + t for t in text]
        p = os.path.join(out, f)
        with open(p, "w") as fh:
            fh.write("\n".join(lines))
        back = open(p).read().split("\n")
        if len(back) != len(src[f]):
            die("%s: %d lines written, %d in the source" % (f, len(back), len(src[f])))
        for i, (a, b) in enumerate(zip(back, src[f])):
            if first <= i < first + 3 * n:
                c = i - first
                r = float(a)
                if bits(r) != bits(new[c]):
                    die("%s line %d: read back %r, %r written" % (f, i + 1, r, new[c]))
                if ordered(r) - ordered(old[c]) != move[c]:
                    die("%s line %d: moved by %d units, %d meant" % (f, i + 1, ordered(r) - ordered(old[c]), move[c]))
            elif a != b:
                die("%s line %d: a line outside the coordinates changed" % (f, i + 1))
        md5[f] = hashlib.md5(open(p, "rb").read()).hexdigest()
    zeros = sum(1 for v in old if v == 0.0)
    print("perturb %s seed %s: %d nodes, %d coordinates, moves -1/0/+1 = %d/%d/%d, %d exact zeros not moved; md5 %s"
          % (deck.rstrip("/").split("/")[-1], seed, n, 3 * n, move.count(-1), move.count(0), move.count(1), zeros,
             " ".join("%s %s" % (f, md5[f]) for f in files)))


# ------------------------------------------------------------------ bend
def bend(deck, amp, out):
    a = float(amp)
    if a != a or abs(a) == float("inf"):
        die("bend: the amplitude %r is not a finite number" % amp)
    files = [f for f in ("INPUT/ic.tec", "MESH/mesh.tec") if os.path.exists(os.path.join(deck, f))]
    if not files or files[0] != "INPUT/ic.tec":
        die("%s: no INPUT/ic.tec" % deck)
    src = {f: open(os.path.join(deck, f)).read().split("\n") for f in files}
    first, n = layout(src["INPUT/ic.tec"], "INPUT/ic.tec")
    coords = src["INPUT/ic.tec"][first:first + 3 * n]
    for f in files[1:]:
        fi, fn = layout(src[f], f)
        if fn != n or src[f][fi:fi + 3 * n] != coords:
            die("%s: its coordinate strings differ from INPUT/ic.tec's" % f)
    old = [float(t) for t in coords]
    for i, (t, v) in enumerate(zip(coords, old)):
        if " %.15E" % v != t:
            die("INPUT/ic.tec line %d: %r is not written as ' %%.15E'" % (first + i + 1, t))
    x, y = old[:n], old[n:2 * n]
    h = max(y)
    if h == 0.0:
        die("bend: the largest y is 0: x + A (y / H)^2 divides by it")
    text = [" %.15E" % (x[m] + a * (y[m] / h) ** 2) for m in range(n)]
    shutil.copytree(deck, out)
    for f in files:
        lines = list(src[f])
        lines[first:first + n] = text
        p = os.path.join(out, f)
        with open(p, "w") as fh:
            fh.write("\n".join(lines))
        back = open(p).read().split("\n")
        if len(back) != len(src[f]) or any(b != c for i, (b, c) in enumerate(zip(back, src[f]))
                                           if not first <= i < first + n) or back[first:first + n] != text:
            die("%s: read back, it is not the source with its x bent" % f)
    I, J, K = (int(re.search(r"\b%s\s*=\s*(\d+)" % c, src["INPUT/ic.tec"][1]).group(1)) for c in "IJK")
    print("bent %s -> %s: x + %g (y/%g)^2 on %d x %d x %d nodes"
          % (deck.rstrip("/").split("/")[-1], out.rstrip("/").split("/")[-1], a, h, I, J, K))


# ------------------------------------------------------------------ collect
def collect(d):
    rows, names = [], sorted(x for x in os.listdir(d) if x.endswith(".measure"))
    if not names:
        die("%s: no .measure log" % d)
    for name in names:
        deck, variant = name[:-len(".measure")].rsplit("-", 1)
        text = open(os.path.join(d, name)).read().split("\n")
        if not any(l.startswith("RESULT ") for l in text):
            die("%s: no RESULT line (the comparison did not end)" % name)
        for line in text:
            m = MEASURE.match(line)
            if not m:
                continue
            f, var, nd, n, dmax, scale, ratio = m.group(1), m.group(2), int(m.group(3)), int(m.group(4)), \
                float(m.group(5)), float(m.group(6)), float(m.group(7))
            kind = "rel" if scale > 0.0 else "abs"
            rows.append((deck, variant, f, var, kind, ratio if scale > 0.0 else dmax, nd, n))
    with open(os.path.join(d, "floor.txt"), "w") as out:
        out.write("# deck variant file variable kind value ndiff n   (value: largest difference over the scale, or "
                  "the largest difference for kind abs)\n")
        for name in names:
            out.write("# ran %s %s\n" % tuple(name[:-len(".measure")].rsplit("-", 1)))
        for r in rows:
            out.write("%s %s %s %s %s %.3e %d %d\n" % r)
    print("collect %s: %d logs, %d rows -> floor.txt" % (d, len(names), len(rows)))


def read_floor(d):
    p = os.path.join(d, "floor.txt")
    if not os.path.exists(p):
        die("%s: no floor.txt (run collect first)" % d)
    out, ran = {}, set()
    for line in open(p):
        if line.startswith("# ran "):
            ran.add(tuple(line.split()[2:4]))
        if line.startswith("#") or not line.strip():
            continue
        deck, variant, f, var, kind, value = line.split()[:6]
        out[(deck, variant, f, var)] = (kind, float(value))
    label = open(os.path.join(d, "compiler.txt")).read().strip() if os.path.exists(os.path.join(d, "compiler.txt")) \
        else os.path.basename(d.rstrip("/"))
    out["ran"] = ran
    return out, label


def round_up(x):
    """x rounded up to two significant digits"""
    if x <= 0.0:
        return 0.0
    e = math.floor(math.log10(x)) - 1
    m = math.ceil(x / 10.0 ** e - 1e-9)
    return m * 10.0 ** e


def floor_max(floors, deck, f, var):
    kinds, vals = {}, []
    for fl, label in floors:
        for v in DRAWS:
            if (deck, v, f, var) in fl:
                k, x = fl[(deck, v, f, var)]
                kinds.setdefault(k, set()).add(label)
                vals.append(x)
    if len(kinds) > 1:
        die("%s %s %s: the kind differs between the floors (%s): no single bound"
            % (deck, f, var, "; ".join("%s: %s" % (k, ", ".join(sorted(l))) for k, l in sorted(kinds.items()))))
    return set(kinds), max(vals) if vals else 0.0


def bounds(dirs, factor):
    floors = [read_floor(d) for d in dirs]
    keys = sorted({(k[0], k[2], k[3]) for fl, _ in floors for k in fl if k != "ran" and k[1] in DRAWS})
    out = ["# deck file variable kind bound: %g x the largest difference over the eight draws (not the reversals), "
           "measured with %s (reversed_floor.py bounds)" % (factor, ", ".join(l for _, l in floors))]
    for deck, f, var in keys:
        kinds, m = floor_max(floors, deck, f, var)
        kind = "abs" if "abs" in kinds else "rel"   # one kind: floor_max refuses two
        out.append("%s %s %s %s %.2e" % (deck, f, var, kind, round_up(factor * m)))
    print("\n".join(out))   # nothing written before every line is made


def table(dirs, factor, extra):
    floors = [read_floor(d) for d in dirs]
    ex = {}
    if extra:
        for line in open(extra):
            t = line.split(None, 4)
            if len(t) == 5 and not line.startswith("#"):
                ex[(t[0], t[1], t[2])] = "%s (%s)" % (t[3], t[4].strip())
    head = ["deck", "file", "variable"]
    for _, label in floors:
        v = label.replace("gfortran ", "")
        head += ["draws %s" % v] + ["%s %s" % (r[-1], v) for r in REVERSALS]
    head += ["bound", "planted defect"]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for deck, f, var in SELECT:
        row = [deck, f, var]
        for fl, _ in floors:
            d = [fl[(deck, v, f, var)][1] for v in DRAWS if (deck, v, f, var) in fl]
            row.append("%.1e" % max(d) if d else "0")
            for r in REVERSALS:
                if (deck, r, f, var) in fl:
                    row.append("%.1e" % fl[(deck, r, f, var)][1])
                else:
                    row.append("0" if (deck, r) in fl["ran"] else "-")
        kinds, m = floor_max(floors, deck, f, var)
        row.append("%.1e%s" % (round_up(factor * m), " abs" if "abs" in kinds else "") if m > 0 else "0 (exact)")
        pl = [(k[1], v[1]) for k, v in floors[0][0].items() if k != "ran" and k[0] == deck and
              k[1].startswith("plant") and (k[2], k[3]) == (f, var)]
        pl += [(p, 0.0) for d_, p in floors[0][0]["ran"] if d_ == deck and p.startswith("plant") and
               (deck, p, f, var) not in floors[0][0]]
        row.append(ex.get((deck, f, var), ", ".join("%s (%s)" % ("%.1e" % x if x else "0", PLANTS.get(p, p))
                                                     for p, x in sorted(pl)) or "-"))
        out.append("| " + " | ".join(row) + " |")
    print("\n".join(out))


def main(argv):
    if len(argv) < 2:
        die(__doc__)
    cmd, rest = argv[1], argv[2:]
    opts = [x for x in rest if x.startswith("--")]
    args = [x for x in rest if not x.startswith("--")]
    factor = float(([x.split("=", 1)[1] for x in opts if x.startswith("--factor=")] or ["100"])[0])
    extra = ([x.split("=", 1)[1] for x in opts if x.startswith("--extra=")] or [None])[0]
    if cmd == "perturb" and len(args) == 3 and not opts:
        perturb(*args)
    elif cmd == "bend" and len(args) == 3 and not opts:
        bend(*args)
    elif cmd == "collect" and len(args) == 1 and not opts:
        collect(args[0])
    elif cmd == "bounds" and args:
        bounds(args, factor)
    elif cmd == "table" and args:
        table(args, factor, extra)
    else:
        die(__doc__)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
