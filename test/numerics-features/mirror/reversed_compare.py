#!/usr/bin/env python3
"""reversed_compare.py <original> <reversed> --block=B --axis=i|j|k [--deck] [--measure] [--bounds=FILE:DECK]: the
comparison of a run's OUTPUT folder (or, with --deck, a deck's INPUT or MESH folder) with that of the same deck written
with block B's index along the axis running the other way (test/tools/split_blocks.py --reverse B:AXIS), under the
inverse renumbering. A block number that no zone has (99) compares two folders as they are (the floor's draws).

The renumbering of block B: the node m of n cells along the axis is the node n - m, the cell c (from 1) the cell
n + 1 - c; a face normal to the axis is the other face of the pair (1 and 2, 3 and 4, 5 and 6). Every file is read
whole and compared token by token, the tokens of block B taken through the renumbering, the others as they are:
  * a Tecplot file (VARIABLES and ZONE lines, BLOCK packing): zones are paired by title, a block's zone (Block<b>,
    B<b>-SP) and a face's zone (B<b>F<f>, the face renumbered); the values of each variable of a zone of block B are
    permuted along the axis (nodal I x J x K, cell-centred max(I-1,1) x max(J-1,1) x max(K-1,1), i fastest); a zone
    line is compared without its title and its STRANDID (the zone's place in the file, which a face's renumbering
    moves), its SOLUTIONTIME apart: a real number is a value of the variable SOLUTIONTIME (a time; FUSS's steady decks
    write minus the iteration count so, a value like any other, held to one unit in its last printed place under
    --bounds when it has no line), an integer a count (printed; it fails by default when it differs, not with --bounds);
  * a table whose comment line names the columns b i j k f (seb.txt, bc306-state.dat): rows paired by the face they
    name, renumbered, and by their order among the rows of that face; every other column a variable of its name;
  * bc.txt (--deck): records paired by (b, i, j, k, f), renumbered; a data line compared as it is, but for a 101
    record: its partner cell and face (bs is js ks fs) renumbered when bs is B, and its index steps (d11 d12 d21 d22)
    those the reversal gives, derived here from the solver's tangent order (FACE_TANGENTS), not taken from the
    splitter: of a record of block B, the row of the face's tangent along the axis negated; of a record whose partner
    is block B, the column of the partner face's tangent along the axis; the reversed file grouped by block, then
    face 1..6;
  * with --deck, every other file: byte for byte; else every other file (residual-history.dat, darcy.txt,
    energy-budget.txt) row by row as it is, each column a variable named by the file's comment line (iter time block
    sweeps ... in darcy.txt) or col1, col2, ... (residual-history.dat: iteration, time, residual).
A text line (any line not all numbers) is compared without its real numbers (a token with a decimal point or an
exponent), which are values of a variable named after the line (DATASETAUXDATA_FUSS_RES_REFERENCE_*); its words and
integers must be equal, and it must hold no nan, inf or infinity word (a zone line neither). Files skipped by name:
run.log, *.log, *.svg, *.png. FAIL (exit 1) on files on one side only, a different structure (token counts, zones,
rows), a NaN or an infinity, a text line whose words differ, and:
  * by default, on any value whose text differs;
  * with --bounds=FILE:DECK, on a variable whose largest difference exceeds its bound in FILE for DECK (lines "deck file
    variable rel|abs bound": rel bounds the largest difference over the variable's scale, the largest magnitude it
    reaches in the original; abs, for a variable that is zero in the original, the largest difference itself), and on a
    variable FILE does not name for DECK (no line) whose values differ by more than one unit in their last printed
    place: two real numbers (tokens with a decimal point or an exponent) pass when they are at most one unit of the last
    printed digit of the finer of the two apart, so that an exact zero against a value below its printed digits fails
    (0.00000000000000000E+000 against 0.50000000000000000E-017: 5 10^16 units of the latter's last place), while 0.0
    against 0.1, each with one printed digit, is one unit apart and passes; any other pair (an integer, a word, nan,
    inf, an integer against a real number) must be the same text, as must the words of a text line, its integers among
    them. The arithmetic is on the printed digits, not on floats (which would round each token again, to a unit of their
    own): a real token is read as the integer m of all its digits (the point removed, its sign kept) and the exponent e
    of its last digit (the exponent written less the digits after the point), its value m 10^e exactly; the finer
    token's e is the smaller, the other token's m is multiplied by the integer power of ten that brings it there, and
    the two integers are subtracted. A file FILE names for DECK must be in one of the two folders at least (one side
    only fails as above). Counts are printed, not gated: an integer SOLUTIONTIME (FUSS's steady decks write minus the
    iteration count as a real number instead, compared as a value), the rows of residual-history.dat (one per iteration)
    and of darcy.txt (one per iteration and block; a different number of rows is reported and the file not compared
    further) and darcy.txt's column sweeps (its totals). The caller gates the counts that have a closed form.
--measure prints, for every variable with differing tokens, the count, the largest difference, the scale, their ratio
and the largest distance in units in the last place of binary64 (tokens read as Python floats); --bounds prints each
with its verdict: the largest difference over the scale against its bound, or, for a variable without a line, how many
of its tokens are more than one unit apart and by how many units at most. Python 3.6 compatible."""
import math
import os
import re
import struct
import sys

SKIP_EXT = {".log", ".svg", ".png"}
WORD = re.compile(r"[A-Za-z0-9_.+\-]+")
NONFINITE = {"nan", "inf", "infinity"}
ZONE_DIMS = re.compile(r"\bI\s*=\s*\d+.*\bJ\s*=\s*\d+.*\bK\s*=\s*\d+")   # a structured zone (a table's has none)
REAL = re.compile(r"(?<![\w.+\-])[-+]?(?:\d+\.\d*|\.\d+|\d+(?=[eE]))(?:[eE][-+]?\d+)?(?![\w.])")
REAL_TOKEN = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+(?=[eE]))(?:[eE][-+]?\d+)?")   # a whole token, with fullmatch
STIME = re.compile(r",?\s*SOLUTIONTIME\s*=\s*([^,\s]+)")
ITER_LOGS = ("residual-history.dat", "darcy.txt")   # one row per iteration (darcy.txt: per iteration and block)
COUNT_COLUMNS = ("sweeps",)
BOUNDS = None   # {(file, variable): (kind, bound)} with --bounds
# The two tangents of each face (0, 1, 2: i, j, k) in the order of the index steps of a 101 data line, as the solver
# applies them (Lib_Ghost.f90, Fill_BC_Ghost_Connection): the neighbours, in the partner block, of the ghost cell along
# the first tangent of the record's own face are (Is, Js, Ks) -/+ (d11, d12), along the second -/+ (d21, d22), each
# pair along the two tangents of the partner's face Fs: j, k on faces 1 and 2; i, k on 3 and 4; i, j on 5 and 6. A row
# of the steps is one of the record's own tangents, a column one of the partner's. Written out here, not imported from
# the splitter, so that a wrong table there is a difference here.
FACE_TANGENTS = {1: (1, 2), 2: (1, 2), 3: (0, 2), 4: (0, 2), 5: (0, 1), 6: (0, 1)}


def nonfinite_words(s):
    return [m.group(0) for m in WORD.finditer(s) if m.group(0).lstrip("+-").rstrip(".").lower() in NONFINITE]


def number(tok):
    try:
        return float(tok)
    except ValueError:
        return None


def ordered(x):
    """binary64 bits as an integer that orders as the values do"""
    n = struct.unpack("<q", struct.pack("<d", x))[0]
    return n if n >= 0 else -(n & 0x7FFFFFFFFFFFFFFF)


def places(tok):
    """a real token (REAL_TOKEN) as (m, e), its value m 10^e exactly: m the integer of all its digits, the point
    removed and its sign kept; e the exponent of its last printed digit, the exponent written less the digits after the
    point"""
    mant, _, exp = tok.lower().partition("e")
    whole, _, frac = mant.partition(".")
    m = int(whole.lstrip("+-") + frac)
    return (-m if whole.startswith("-") else m), int(exp or "0") - len(frac)


def units_apart(x, y):
    """two real tokens apart, in units of the last printed place of the finer of the two (the smaller e): an integer,
    computed exactly on the digits; None when the coarser token is non-zero and its place is more than 2000 places
    above the finer token's digits (then the two are more than 10^2000 of those units apart)"""
    (mx, ex), (my, ey) = places(x), places(y)
    if ex < ey:
        (mx, ex), (my, ey) = (my, ey), (mx, ex)
    if mx == 0:
        return abs(my)
    if ex - ey > len(str(abs(my))) + 2000:
        return None
    return abs(mx * 10 ** (ex - ey) - my)


def show_units(u):
    s = str(u)
    return s if len(s) <= 6 else "%s.%se+%d" % (s[0], s[1], len(s) - 1)


class Stats:
    """the differences of one variable"""
    def __init__(self):
        self.n = self.ndiff = 0
        self.dmax = self.scale = 0.0
        self.ulp = 0
        self.beyond = 0        # differing pairs more than one unit apart, or not two real tokens (the rule of no line)
        self.units = 0         # the largest distance of two real tokens, in units of the finer token's last place
        self.far = False       # two real tokens too many places apart to count (units_apart None)

    def add(self, x, y):
        self.n += 1
        a, b = number(x), number(y)
        if a is not None and math.isfinite(a):
            self.scale = max(self.scale, abs(a))
        if x == y:
            return
        self.ndiff += 1
        if REAL_TOKEN.fullmatch(x) and REAL_TOKEN.fullmatch(y):
            u = units_apart(x, y)
            self.far = self.far or u is None
            self.units = self.units if u is None else max(self.units, u)
            self.beyond += u is None or u > 1
        else:
            self.beyond += 1
        if a is None or b is None or not (math.isfinite(a) and math.isfinite(b)):
            self.dmax = float("inf")
            return
        self.dmax = max(self.dmax, abs(a - b))
        self.ulp = max(self.ulp, abs(ordered(a) - ordered(b)))


class Renumber:
    def __init__(self, block, axis):
        self.b, self.a = block, axis

    def face(self, b, f):
        if b != self.b or (f - 1) // 2 != self.a:
            return f
        return f + 1 if f % 2 else f - 1

    def cell(self, b, ijk, dims):
        """cell (from 1) of a block of dims cells"""
        ijk = list(ijk)
        if b == self.b:
            ijk[self.a] = dims[self.a] + 1 - ijk[self.a]
        return ijk

    def position(self, n, dims):
        """the BLOCK-order position (from 0) in the renumbered array of position n of an array of dims"""
        I, J, _ = dims
        ijk = [n % I, (n // I) % J, n // (I * J)]
        ijk[self.a] = dims[self.a] - 1 - ijk[self.a]
        return ijk[0] + I * (ijk[1] + J * ijk[2])


# ------------------------------------------------------------------ text lines
def text_split(s):
    """a text line without its real numbers ('#' in their place), and the numbers"""
    return REAL.sub("#", s), REAL.findall(s)


def text_name(skeleton):
    return re.sub(r"[\s=\",;:()]+", "_", skeleton.replace("#", "*")).strip("_")[:60] or "text"


def compare_text(rel, xa, xb, stats):
    """two lists of text lines: the words exact, the real numbers values of the line's variable"""
    if len(xa) != len(xb):
        return ["%s: text lines differ (%d vs %d lines)" % (rel, len(xa), len(xb))]
    bad = []
    for x, y in zip(xa, xb):
        sx, vx = text_split(x)
        sy, vy = text_split(y)
        if sx != sy or len(vx) != len(vy):
            bad.append((x, y))
            continue
        st = stats.setdefault((rel, text_name(sx)), Stats())
        for p, q in zip(vx, vy):
            st.add(p, q)
    if bad:
        return ["%s: %d text lines differ in their words%s" % (rel, len(bad),
                "".join(", %r vs %r" % b for b in bad[:2]))]
    return []


# ------------------------------------------------------------------ Tecplot
def is_data(s):
    parts = s.split()
    return bool(parts) and all(number(t) is not None for t in parts)


def tec_read(path):
    """text lines outside zones (with their place), zones: title, line, names, cell flags, dims, tokens"""
    lines = open(path, "rb").read().decode("ascii", "replace").split("\n")
    names, zones, text, bad = [], [], [], []
    for no, line in enumerate(lines, 1):
        s = line.strip()
        if not s:
            continue
        if s.upper().startswith("VARIABLES"):
            names = [t.strip('"') for t in re.split(r"[\s,]+", s.split("=", 1)[1]) if t.strip('"')]
        if s.upper().startswith("ZONE") and ZONE_DIMS.search(s):
            m = re.search(r"\bT\s*=\s*\"?([^\",]+?)\"?\s*,", s)
            dims = [int(re.search(r"\b%s\s*=\s*(\d+)" % k, s).group(1)) for k in "IJK"]
            cell = [False] * len(names)
            loc = re.search(r"VARLOCATION\s*=\s*\((.*?)\)\s*(,|$)", s, re.I)
            if loc:
                for rng, kind in re.findall(r"\[([^\]]*)\]\s*=\s*(\w+)", loc.group(1)):
                    for part in rng.split(","):
                        lo, hi = (int(x) for x in part.split("-")) if "-" in part else (int(part), int(part))
                        for v in range(lo, hi + 1):
                            cell[v - 1] = kind.upper() == "CELLCENTERED"
            head = re.sub(r"\bT\s*=\s*\"?[^\",]+?\"?\s*,", "T=*,", s)
            head = re.sub(r",?\s*STRANDID\s*=\s*\d+", "", head)
            st = STIME.search(head)
            head = STIME.sub("", head)
            zones.append(dict(title=m.group(1).strip() if m else "", head=head, names=list(names), cell=cell,
                              dims=dims, toks=[], stime=st.group(1) if st else None))
            bad += [(no, w) for w in nonfinite_words(s)]   # its SOLUTIONTIME too
            continue
        if is_data(s) and zones:
            zones[-1]["toks"] += s.split()
            bad += [(no, t) for t in s.split() if not math.isfinite(float(t))]
        else:
            text.append(s)
            bad += [(no, w) for w in nonfinite_words(s)]
    return zones, text, bad


def zone_block_face(title):
    m = re.match(r"^(?:Block|B)(\d+)(?:-SP)?$", title)
    if m:
        return int(m.group(1)), None
    m = re.match(r"^B(\d+)F([1-6])$", title)
    if m:
        return int(m.group(1)), int(m.group(2))
    return None, None


def is_integer(tok):
    return tok is not None and re.match(r"^[-+]?\d+$", tok) is not None


def compare_tec(rel, a, b, rn, stats, counts):
    za, xa, ba = tec_read(os.path.join(a, rel))
    zb, xb, bb = tec_read(os.path.join(b, rel))
    fails = []
    if ba or bb:
        no, tok = (ba or bb)[0]
        fails.append("%s: a NaN or an infinity (line %d: %s)" % (rel, no, tok))
    fails += compare_text(rel, xa, xb, stats)
    if len(za) != len(zb):
        return fails + ["%s: STRUCTURE (%d vs %d zones)" % (rel, len(za), len(zb))]
    byname = {z["title"]: z for z in zb}
    for z in za:
        blk, f = zone_block_face(z["title"])
        want = z["title"] if blk is None or f is None else "B%dF%d" % (blk, rn.face(blk, f))
        w = byname.get(want)
        if w is None:
            fails.append("%s: zone %s has no zone %s in the reversed file" % (rel, z["title"], want))
            continue
        if w["head"] != z["head"]:
            fails.append("%s: zone %s: the zone lines differ: %r vs %r" % (rel, z["title"], z["head"], w["head"]))
        if (z["stime"] is None) != (w["stime"] is None):
            fails.append("%s: zone %s: SOLUTIONTIME on one side only" % (rel, z["title"]))
        elif z["stime"] is not None:
            if is_integer(z["stime"]) and is_integer(w["stime"]):
                counts.setdefault((rel, "SOLUTIONTIME (iterations)"), set()).add((z["stime"], w["stime"]))
                if BOUNDS is None and z["stime"] != w["stime"]:
                    fails.append("%s: zone %s: SOLUTIONTIME %s vs %s" % (rel, z["title"], z["stime"], w["stime"]))
            else:
                stats.setdefault((rel, "SOLUTIONTIME"), Stats()).add(z["stime"], w["stime"])
        if w["dims"] != z["dims"] or len(w["toks"]) != len(z["toks"]):
            fails.append("%s: zone %s: STRUCTURE (dims %s vs %s, %d vs %d tokens)"
                         % (rel, z["title"], z["dims"], w["dims"], len(z["toks"]), len(w["toks"])))
            continue
        nodes = z["dims"]
        cells = [max(d - 1, 1) for d in nodes]
        sizes = [(cells if z["cell"][v] else nodes) for v in range(len(z["names"]))]
        need = sum(d[0] * d[1] * d[2] for d in sizes)
        if need != len(z["toks"]):
            fails.append("%s: zone %s: STRUCTURE (%d tokens, its variables need %d)" % (rel, z["title"],
                                                                                     len(z["toks"]), need))
            continue
        off, ndiff = 0, 0
        for v, name in enumerate(z["names"]):
            dims = sizes[v]
            n = dims[0] * dims[1] * dims[2]
            st = stats.setdefault((rel, name), Stats())
            for m in range(n):
                x = z["toks"][off + m]
                y = w["toks"][off + (rn.position(m, dims) if blk == rn.b else m)]
                st.add(x, y)
                ndiff += x != y
            off += n
        if ndiff and BOUNDS is None:
            fails.append("%s: zone %s: %d tokens differ" % (rel, z["title"], ndiff))
    return fails


# ------------------------------------------------------------------- tables
def table_read(path):
    lines = open(path, "rb").read().decode("ascii", "replace").split("\n")
    cols, rows, text, bad = None, [], [], []
    for no, line in enumerate(lines, 1):
        s = line.strip()
        if not s:
            continue
        if is_data(s):
            rows.append(s.split())
            bad += [(no, t) for t in s.split() if not math.isfinite(float(t))]
        else:
            text.append(s)
            bad += [(no, w) for w in nonfinite_words(s)]
            t = s.lstrip("#").split()
            if cols is None and all(c in t for c in ("b", "i", "j", "k", "f")):
                cols = t
    return cols, rows, text, bad


def compare_table(rel, a, b, rn, stats, cols, cells):
    _, ra, xa, ba = table_read(os.path.join(a, rel))
    _, rb, xb, bb = table_read(os.path.join(b, rel))
    fails = []
    if ba or bb:
        no, tok = (ba or bb)[0]
        fails.append("%s: a NaN or an infinity (line %d: %s)" % (rel, no, tok))
    fails += compare_text(rel, xa, xb, stats)
    if len(ra) != len(rb):
        return fails + ["%s: STRUCTURE (%d vs %d rows)" % (rel, len(ra), len(rb))]
    pos = [cols.index(c) for c in ("b", "i", "j", "k", "f")]
    if cells is None and any(int(r[pos[0]]) == rn.b for r in ra):
        return fails + ["%s: no zone of block %d in the folder: its cells are not known" % (rel, rn.b)]

    def keyed(rows, renumber):
        out, seen = {}, {}
        for r in rows:
            bb_, f = int(r[pos[0]]), int(r[pos[4]])
            ijk = [int(r[p]) for p in pos[1:4]]
            if renumber:
                ijk = rn.cell(bb_, ijk, cells)
                f = rn.face(bb_, f)
            k = (bb_, tuple(ijk), f)
            seen[k] = seen.get(k, 0) + 1
            out[k + (seen[k],)] = r
        return out

    ka, kb = keyed(ra, True), keyed(rb, False)
    if set(ka) != set(kb):
        miss = sorted(set(ka) - set(kb))[:3]
        return fails + ["%s: rows not paired by face, the first unpaired: %s" % (rel, miss)]
    ndiff = 0
    for k in sorted(ka):
        x, y = ka[k], kb[k]
        if len(x) != len(y):
            fails.append("%s: STRUCTURE (row %s: %d vs %d tokens)" % (rel, k, len(x), len(y)))
            continue
        for c in range(len(x)):
            if c in pos:
                continue
            st = stats.setdefault((rel, cols[c] if c < len(cols) else "col%d" % (c + 1)), Stats())
            st.add(x[c], y[c])
            ndiff += x[c] != y[c]
    if ndiff and BOUNDS is None:
        fails.append("%s: %d tokens differ" % (rel, ndiff))
    return fails


def compare_plain(rel, a, b, stats, counts):
    """a table of rows as they are: each column a variable (names from the first comment line long enough)"""
    def read(p):
        rows, text, bad = [], [], []
        for no, line in enumerate(open(p, "rb").read().decode("ascii", "replace").split("\n"), 1):
            s = line.strip()
            if not s:
                continue
            if is_data(s):
                rows.append(s.split())
                bad += [(no, t) for t in s.split() if not math.isfinite(float(t))]
            else:
                text.append(s)
                bad += [(no, w) for w in nonfinite_words(s)]
        return rows, text, bad
    ra, xa, ba = read(os.path.join(a, rel))
    rb, xb, bb = read(os.path.join(b, rel))
    fails = []
    if ba or bb:
        no, tok = (ba or bb)[0]
        fails.append("%s: a NaN or an infinity (line %d: %s)" % (rel, no, tok))
    fails += compare_text(rel, xa, xb, stats)
    if not ra:
        return fails + ["%s: no data token" % rel]
    width = len(ra[0])
    names = ["col%d" % (c + 1) for c in range(width)]
    for s in xa:
        t = s.lstrip("#").split()
        if s.startswith("#") and len(t) >= width:
            names = t[:width]
            break
    iterlog = os.path.basename(rel) in ITER_LOGS
    for c, name in enumerate(names):
        if name in COUNT_COLUMNS:
            ta = sum(int(r[c]) for r in ra if len(r) > c and is_integer(r[c]))
            tb = sum(int(r[c]) for r in rb if len(r) > c and is_integer(r[c]))
            counts.setdefault((rel, "%s (total)" % name), set()).add((str(ta), str(tb)))
    if len(ra) != len(rb):
        if iterlog:
            counts.setdefault((rel, "rows"), set()).add((str(len(ra)), str(len(rb))))
            if BOUNDS is not None:
                return fails
        return fails + ["%s: STRUCTURE (%d vs %d rows)" % (rel, len(ra), len(rb))]
    if iterlog:
        counts.setdefault((rel, "rows"), set()).add((str(len(ra)), str(len(rb))))
    nd = 0
    for x, y in zip(ra, rb):
        if len(x) != len(y) or len(x) != width:
            return fails + ["%s: STRUCTURE (a row of %d vs %d tokens, %d expected)" % (rel, len(x), len(y), width)]
        for c in range(width):
            if names[c] in COUNT_COLUMNS and BOUNDS is not None:
                continue
            stats.setdefault((rel, names[c]), Stats()).add(x[c], y[c])
            nd += x[c] != y[c]
    if nd and BOUNDS is None:
        fails.append("%s: %d tokens differ" % (rel, nd))
    return fails


# ------------------------------------------------------------------- bc.txt
def bc_read(path):
    lines = [l for l in open(path).read().split("\n") if l.strip()]
    recs, n = [], 0
    while n < len(lines):
        t = [int(x) for x in lines[n].split()]
        if len(t) != 6:
            raise ValueError("line %d: not a face line" % (n + 1))
        if t[5] in (101, 103, 301, 302, 303, 304, 305, 306, 307):
            recs.append((t, lines[n + 1].split()))
            n += 2
        else:
            recs.append((t, None))
            n += 1
    return recs


def compare_bc(rel, a, b, rn):
    ra, rb = bc_read(os.path.join(a, rel)), bc_read(os.path.join(b, rel))
    fails = []
    if len(ra) != len(rb):
        return ["%s: STRUCTURE (%d vs %d records)" % (rel, len(ra), len(rb))]
    order = [(t[0], t[4]) for t, _ in rb]
    if order != sorted(order):
        fails.append("%s: the reversed file is not grouped by block, then face 1..6" % rel)
    dims = {}
    for t, _ in ra:
        for q in range(3):
            dims[(t[0], q)] = max(dims.get((t[0], q), 0), t[1 + q])
    ext = lambda blk: [dims[(blk, q)] for q in range(3)]
    kb = {}
    for t, d in rb:
        kb[(t[0], t[1], t[2], t[3], t[4])] = (t[5], d)
    nd = 0
    for t, d in ra:
        ijk = rn.cell(t[0], t[1:4], ext(t[0]))
        key = (t[0], ijk[0], ijk[1], ijk[2], rn.face(t[0], t[4]))
        got = kb.get(key)
        if got is None:
            fails.append("%s: record %s has no record %s in the reversed file" % (rel, t[:5], list(key)))
            nd += 1
            continue
        if got[0] != t[5]:
            nd += 1
            fails.append("%s: record %s: type %d vs %d" % (rel, t[:5], t[5], got[0]))
            continue
        if t[5] == 101:
            p = [int(x) for x in d]
            ps = rn.cell(p[0], p[1:4], ext(p[0]))
            want = [p[0]] + ps + [rn.face(p[0], p[4])]
            if [int(x) for x in got[1][:5]] != want:
                nd += 1
                fails.append("%s: record %s: partner %s, the renumbering gives %s" % (rel, t[:5], got[1][:5], want))
                continue
            steps = [p[5:7], p[7:9]]                     # rows: this record's tangents; columns: the partner's
            if t[0] == rn.b:
                for r in (0, 1):
                    if FACE_TANGENTS[t[4]][r] == rn.a:
                        steps[r] = [-x for x in steps[r]]
            if p[0] == rn.b:
                for q in (0, 1):
                    if FACE_TANGENTS[p[4]][q] == rn.a:
                        for r in (0, 1):
                            steps[r][q] = -steps[r][q]
            want = steps[0] + steps[1]
            have = [int(x) for x in got[1][5:]]
            if have != want:
                nd += 1
                fails.append("%s: record %s: index steps %s, the reversal gives %s" % (rel, t[:5], have, want))
        elif d != got[1]:
            nd += 1
            fails.append("%s: record %s: data line %s vs %s" % (rel, t[:5], d, got[1]))
    return fails[:5] + (["%s: %d records differ" % (rel, nd)] if nd else [])


# ------------------------------------------------------------------- bounds
def read_bounds(spec):
    path, deck = spec.rsplit(":", 1)
    out = {}
    for no, line in enumerate(open(path), 1):
        t = line.split()
        if not t or t[0].startswith("#"):
            continue
        if len(t) != 5 or t[3] not in ("rel", "abs"):
            sys.exit("%s line %d: not 'deck file variable rel|abs bound'" % (path, no))
        b = float(t[4])
        if not (math.isfinite(b) and b >= 0.0):
            sys.exit("%s line %d: the bound %s is not a finite number >= 0" % (path, no, t[4]))
        if t[0] == deck:
            out[(t[1], t[2])] = (t[3], b)
    if not out:
        sys.exit("%s: no bound for the deck %s" % (path, deck))
    return out


def within(key, st):
    """(verdict, text) of a variable with differences under the bounds"""
    if not math.isfinite(st.dmax):
        return False, "a token not a finite number"
    if key not in BOUNDS:
        if not st.beyond:
            return True, "no line, each within one unit in the last printed place of the finer token (largest " \
                         "difference %.3e)" % st.dmax
        return False, "no line, %d more than one unit apart in the last printed place of the finer token or not two " \
                      "real numbers (two real numbers at most %s units apart%s; largest difference %.3e)" \
                      % (st.beyond, show_units(st.units), ", and some too many places apart to count" if st.far
                         else "", st.dmax)
    kind, b = BOUNDS[key]
    if st.dmax == 0.0:
        return True, "the same values, written differently"
    if kind == "abs":
        return st.dmax <= b, "largest difference %.3e, bound %.2e (absolute)" % (st.dmax, b)
    if st.scale <= 0.0:
        return False, "largest difference %.3e on a variable zero in the original, bound %.2e relative" % (st.dmax, b)
    r = st.dmax / st.scale
    return r <= b, "largest difference %.3e over scale %.3e = %.3e, bound %.2e" % (st.dmax, st.scale, r, b)


# --------------------------------------------------------------------- main
def listing(root):
    files = set()
    for r, dirs, names in os.walk(root):
        for name in names:
            rel = os.path.relpath(os.path.join(r, name), root)
            if os.path.splitext(name)[1] not in SKIP_EXT and name != "run.log":
                files.add(rel)
    return files


def kind(path):
    head = open(path, "rb").read(65536).decode("ascii", "replace")
    if re.search(r"^\s*VARIABLES", head, re.M | re.I) and any(ZONE_DIMS.search(l) for l in head.split("\n")
                                                              if l.strip().upper().startswith("ZONE")):
        return "tec", None
    cols = None
    for line in head.split("\n"):
        t = line.strip().lstrip("#").split()
        if line.strip().startswith("#") and all(c in t for c in ("b", "i", "j", "k", "f")):
            cols = t
            break
    return ("table", cols) if cols else ("plain", None)


def block_cells(root, blk):
    """the cells of block blk, from the first Tecplot zone of the folder that is its block's (Block<b>, B<b>-SP)"""
    for rel in sorted(listing(root)):
        p = os.path.join(root, rel)
        if kind(p)[0] != "tec":
            continue
        for z in tec_read(p)[0]:
            if zone_block_face(z["title"]) == (blk, None):
                return [d - 1 for d in z["dims"]]
    return None


def main(a, b, rn, deck, measure):
    fails = []
    for d in (a, b):
        if not os.path.isdir(d):
            print("FAIL directory missing: %s" % d)
            print("RESULT FAIL (files compared 0)")
            return 1
    fa, fb = listing(a), listing(b)
    for rel in sorted(fa - fb):
        fails.append("only in the original side: %s" % rel)
    for rel in sorted(fb - fa):
        fails.append("only in the reversed side: %s" % rel)
    if not fa:
        fails.append("no file to compare in %s" % a)
    if BOUNDS is not None:
        for rel in sorted(set(f for f, _ in BOUNDS) - (fa | fb)):
            fails.append("%s: a file the bounds name for the deck, in neither folder" % rel)
    stats, counts, nan_files = {}, {}, set()
    cells = block_cells(a, rn.b)
    for rel in sorted(fa & fb):
        pa, pb = os.path.join(a, rel), os.path.join(b, rel)
        if deck and os.path.basename(rel) == "bc.txt":
            f, how = compare_bc(rel, a, b, rn), "records renumbered"
        else:
            k, cols = kind(pa)
            if k == "tec":
                f, how = compare_tec(rel, a, b, rn, stats, counts), "zones renumbered"
            elif k == "table":
                f, how = compare_table(rel, a, b, rn, stats, cols, cells), "rows renumbered"
            elif deck:
                same = open(pa, "rb").read() == open(pb, "rb").read()
                f, how = ([] if same else ["%s: not byte for byte the same" % rel]), "bytes"
            else:
                f, how = compare_plain(rel, a, b, stats, counts), "rows as they are"
        if BOUNDS is None:
            nonzero = [k for k, st in stats.items() if k[0] == rel and st.ndiff]
            if nonzero and not f:
                f = ["%s: %d variables differ" % (rel, len(nonzero))]
        fails += f
        if any(x.startswith(rel + ": a NaN or an infinity") for x in f):
            nan_files.add(rel)
        print("%s %s (%s)%s" % ("PASS" if not f else "FAIL", rel, how, "" if not f else ": " + "; ".join(f[:3])))
    if BOUNDS is not None:
        print("variables that differ, against their bounds:")
        for key, st in sorted(stats.items()):
            if st.ndiff:
                ok, text = within(key, st)
                print("  %s %s %s: %d / %d tokens, %s" % ("within" if ok else "EXCEEDS", key[0], key[1], st.ndiff,
                                                         st.n, text))
                if not ok and (math.isfinite(st.dmax) or key[0] not in nan_files):   # else its file's NaN line says so
                    fails.append("%s %s: %s" % (key[0], key[1], text))
        if not any(st.ndiff for st in stats.values()):
            print("  none: every value compared is the same text")
    elif measure:
        print("measured differences (variable: tokens differing / compared, largest difference, scale = largest "
              "value, ratio, largest distance in units in the last place):")
        for (rel, name), st in sorted(stats.items()):
            if st.ndiff:
                ratio = st.dmax / st.scale if st.scale > 0 else float("inf")
                print("  %s %s: %d / %d, %.3e, %.3e, %.3e, %d" % (rel, name, st.ndiff, st.n, st.dmax, st.scale,
                                                                ratio, st.ulp))
        if not any(st.ndiff for st in stats.values()):
            print("  none: every token compared is the same text")
    for (rel, what), pairs in sorted(counts.items()):
        for x, y in sorted(pairs):
            print("count %s %s: %s original, %s reversed%s" % (rel, what, x, y, "" if x == y else
                  " (differ: printed, not gated)" if BOUNDS is not None else " (differ)"))
    for f in fails:
        if f.startswith("only in") or f.startswith("no file") or f.endswith("in neither folder"):
            print("FAIL " + f)
    n = sum(st.n for st in stats.values())
    print("RESULT %s (files compared %d, tokens compared through the renumbering or as they are %d, block %d "
          "reversed along %s%s)" % ("PASS" if not fails else "FAIL (%d)" % len(fails), len(fa & fb), n, rn.b,
                                    "ijk"[rn.a], "" if BOUNDS is None else ", under the bounds"))
    return 0 if not fails else 1


if __name__ == "__main__":
    opts = [x for x in sys.argv[1:] if x.startswith("--")]
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    blk = [x.split("=", 1)[1] for x in opts if x.startswith("--block=")]
    ax = [x.split("=", 1)[1] for x in opts if x.startswith("--axis=")]
    bnd = [x.split("=", 1)[1] for x in opts if x.startswith("--bounds=")]
    unknown = [x for x in opts if not (x.startswith("--block=") or x.startswith("--axis=") or x.startswith("--bounds=")
                                       or x in ("--deck", "--measure"))]
    if len(args) != 2 or unknown or len(blk) != 1 or len(ax) != 1 or not blk[0].isdigit() or ax[0] not in "ijk" \
            or len(ax[0]) != 1 or len(bnd) > 1 or (bnd and ("--deck" in opts or ":" not in bnd[0])):
        sys.exit(__doc__)
    if bnd:
        BOUNDS = read_bounds(bnd[0])
    sys.exit(main(args[0], args[1], Renumber(int(blk[0]), "ijk".index(ax[0])), "--deck" in opts,
                  "--measure" in opts))
