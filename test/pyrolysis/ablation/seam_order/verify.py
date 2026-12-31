#!/usr/bin/env python3
"""
The series seam_order: the order of the pyrolysis remap across a face two blocks share (a 101 seam) while it sweeps.

    python3 verify.py DIR16 DIR32 DIR64             # the first leg: generate.py's default parameter set
    python3 verify.py --frozen DIR16 DIR32 DIR64    # the second leg: generate.py --gas-frozen

The three levels of generate.py (N = 16, 32, 64), judged at one time, N16's end time t_16 (the SOLUTIONTIME of its
OUTPUT/field.tec). N32 and N64 are taken at t_16 by linear interpolation in time between their one numbered field
file (OUTPUT/field<k>.tec, the time-based output generate.py places before t_16) and their final OUTPUT/field.tec,
cell volumes included; a level with no numbered field file or more than one, or whose two files do not bracket t_16
(t_a < t_16 <= t_b), is refused (Result: FAIL).

Per level N of the coarse pair (N, 2N): the band = the cells of level N under N16's two cells on each side of the
seam (block 1's i = N - 2N/16 + 1 .. N and block 2's i = 1 .. 2N/16) on the rows j = N/8+1 .. 7N/8 (N16's rows
3 .. 14 and the cells under them): one region of the plane at every level, so that e_16 and e_32 are maxima over the
same cells; the rows nearer the j walls are left out (the walls' own treatment and the seam's corners with them);
level 2N restricted to each of them by the volume-weighted average of its 4 cells (volumes from the
field's nodes); e_N = max over the band of |q_N - R q_2N|, for q = p_pg and q = T. Three levels give one pair of
errors, e_16 and e_32: conv_rule (../../tools/conv_rule.py) check("seam <q>", [e_16, e_32], [16, 32], 2), each field
on its own.

The first leg (the gas flows: permeability times generate.py's K_FACTOR) is the witness of the remap's order with the
seam in it: a first-order remap reads about 1 there. It does not see a defect confined to the seam's face values that
both blocks commit alike (what one cell gains, the cell across loses): the Darcy flow relaxes such an error to second
order. The second leg (--frozen; generate.py --gas-frozen, the gas held still) is that defect's witness: p_pg is judged
by the MEAN of |q_N - R q_2N| over the seam's own columns (block 1's i = N and block 2's i = 1, the same rows), a fixed
number of cells per row at every level, where a defect of the seam keeps its order (an O(1) error reads about 0, an O(h)
one about 1), with conv_rule's band; T as in the first leg. Not the maximum: with the gas still, eta_st has a smooth
extremum along every swept j line (the bow's apex), where the limited reconstruction sets its slope to 0, and the
maximum converges at about first order there (README.md); those rows are a share of the columns that halves at each
level, so the mean converges at second order. The lower edge 1.6 lies between the reading of a first-order seam defect
(1) and second order (2); the upper edge 2.4 is conv_rule's convention.

Floor rule: a field whose e_N on either level is below FLOOR = 1e-10 of its range over the band at N = 16 (max - min)
is printed as not judged (its errors are at round-off: an order from them is noise) and the other field is judged
alone; both not judged is a FAIL (the series judged nothing). FLOOR is two decades above the 1e-12 class of the
per-step identities of this family of decks (../receding_front/README.md): a choice, not a measurement.

Prints each level's steps, first and longest step (OUTPUT/residual-history.dat) and the times it is read at, both
errors of each field with the cell (block, i, j) where each is reached, the order, conv_rule's line or the not-judged
line, then "Result: PASS" or "Result: FAIL". FUSS_GATE_SELFTEST=1 empties conv_rule's band.
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import conv_rule as cr  # noqa: E402

FLOOR = 1.0e-10
LEVELS = (16, 32, 64)
FIELDS = ("p_pg", "T")


def read_zones(path):
    """Every zone of a Tecplot BLOCK file: [(I, J, K, {name: [values]})], nodes then cells, i fastest."""
    txt = open(path).read()
    names = txt.split("\n", 1)[0].split("=", 1)[1].replace('"', " ").split()
    zones = []
    for part in re.split(r"\n\s*ZONE", txt)[1:]:
        head, body = part.split("\n", 1)
        I, J, K = (int(v) for v in re.search(r"I=(\d+), J=(\d+), K=(\d+)", head).groups())
        vals = [float(v) for v in re.split(r"(?im)^\s*DATASETAUXDATA", body)[0].split()]
        nn, nc = I * J * K, (I - 1) * (J - 1) * max(K - 1, 1)
        z, off = {}, 0
        for n, nm in enumerate(names):
            size = nn if n < 3 else nc
            z[nm] = vals[off:off + size]
            off += size
        zones.append((I, J, K, z))
    return zones


def field(path):
    """(N, {(b, i, j): (volume, {field: value})}, time) of one field file (i, j 1-based)."""
    zones = read_zones(path)
    cells = {}
    for b, (I, J, K, z) in enumerate(zones, 1):
        n = I - 1
        x, y = z["x"], z["y"]
        for j in range(J - 1):
            for i in range(I - 1):
                p = [(x[jj * I + ii], y[jj * I + ii]) for ii, jj in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))]
                a = 0.5 * sum(p[c][0] * p[(c + 1) % 4][1] - p[(c + 1) % 4][0] * p[c][1] for c in range(4))
                cells[(b, i + 1, j + 1)] = (a, {f: z[f][j * n + i] for f in FIELDS})
    tm = re.search(r"SOLUTIONTIME\s*=\s*([-+0-9.EeDd]+)", open(path).read())
    return zones[0][0] - 1, cells, float(tm.group(1).replace("D", "E")) if tm else float("nan")


def steps(run):
    """(steps, first step, longest step) of a run, from OUTPUT/residual-history.dat (column 2: the time)."""
    t = [0.0]
    for line in open(os.path.join(run, "OUTPUT", "residual-history.dat")):
        toks = line.split()
        if len(toks) >= 2 and toks[0].isdigit():
            t.append(float(toks[1]))
    dt = [b - a for a, b in zip(t[:-1], t[1:])]
    return len(dt), dt[0] if dt else float("nan"), max(dt) if dt else float("nan")


def at_time(run, t):
    """(N, cells at t, text) of a finer level, interpolated between its numbered field and its field.tec; or
    (None, None, the refusal)."""
    out = os.path.join(run, "OUTPUT")
    nums = sorted(f for f in os.listdir(out) if re.fullmatch(r"field\d+\.tec", f))
    if len(nums) != 1:
        return None, None, "%s: %d numbered field files, 1 expected (%s)" % (run, len(nums), " ".join(nums) or "none")
    na, a, ta = field(os.path.join(out, nums[0]))
    nb, b, tb = field(os.path.join(out, "field.tec"))
    if not ta < t <= tb:                 # a NaN time fails here, so it is refused, not used
        return None, None, "%s: %s at %r s and field.tec at %r s do not bracket t_16 = %r s" % (run, nums[0], ta, tb, t)
    w = (t - ta) / (tb - ta)
    cells = {c: ((1 - w) * a[c][0] + w * b[c][0], {f: (1 - w) * a[c][1][f] + w * b[c][1][f] for f in FIELDS})
             for c in b}
    return nb, cells, "%s at %.17g s, field.tec at %.17g s" % (nums[0], ta, tb)


def band(n):
    rows, m = range(n // 8 + 1, 7 * n // 8 + 1), 2 * (n // 16)
    return [(1, i, j) for i in range(n - m + 1, n + 1) for j in rows] + \
           [(2, i, j) for i in range(1, m + 1) for j in rows]


def columns(n):
    """The seam's own columns of level n on the band's rows: block 1's i = n and block 2's i = 1."""
    rows = range(n // 8 + 1, 7 * n // 8 + 1)
    return [(1, n, j) for j in rows] + [(2, 1, j) for j in rows]


def mean_error(coarse, fine, n, f):
    """(e, None): the mean over level n's seam columns of |q_n - R q_2n| (a NaN propagates into the mean)."""
    d = []
    for c in columns(n):
        b, i, j = c
        kids = [fine[(b, 2 * i - 1 + di, 2 * j - 1 + dj)] for di in (0, 1) for dj in (0, 1)]
        d.append(abs(coarse[c][1][f] - sum(v * q[f] for v, q in kids) / sum(v for v, _ in kids)))
    return sum(d) / len(d), None


def error(coarse, fine, n, f):
    """(e, cell): max over level n's band of |q_n - R q_2n|."""
    e, at = -1.0, None
    for c in band(n):
        b, i, j = c
        kids = [fine[(b, 2 * i - 1 + di, 2 * j - 1 + dj)] for di in (0, 1) for dj in (0, 1)]
        r = sum(v * q[f] for v, q in kids) / sum(v for v, _ in kids)
        d = abs(coarse[c][1][f] - r)
        if not d <= e:                   # a NaN takes the place, so it is reported, not skipped
            e, at = d, c
    return e, at


def main():
    args = sys.argv[1:]
    frozen = args[:1] == ["--frozen"]
    if frozen:
        args = args[1:]
    if len(args) != 3:
        sys.exit(__doc__)
    runs = args
    n16, c16, t16 = field(os.path.join(runs[0], "OUTPUT", "field.tec"))
    levels = [(n16, c16, "field.tec at t_16 = %.17g s" % t16)]
    for run in runs[1:]:
        n, c, text = at_time(run, t16)
        if c is None:
            print("  " + text)
            print("  Result: FAIL")
            return 1
        levels.append((n, c, text))
    if [lv[0] for lv in levels] != list(LEVELS):
        print("  the runs are the levels %s, not %s" % ([lv[0] for lv in levels], list(LEVELS)))
        print("  Result: FAIL")
        return 1
    for (n, _, text), run in zip(levels, runs):
        k, d1, dmax = steps(run)
        print("  N%-3d %d steps, first step %.9e s, longest %.9e s; %s" % (n, k, d1, dmax, text))
    judged, ok_all = 0, True
    for f in FIELDS:
        es = []
        measure = mean_error if frozen and f == "p_pg" else error
        for (n, c, _), (_, fi, _) in zip(levels[:-1], levels[1:]):
            es.append((n,) + measure(c, fi, n, f))
        vals = [levels[0][1][c][1][f] for c in band(LEVELS[0])]
        rng = max(vals) - min(vals)
        for n, e, at in es:
            if at is None:
                print("  %-5s e_%-3d %.6e (the mean over the seam's columns, %d cells)" % (f, n, e, len(columns(n))))
            else:
                print("  %-5s e_%-3d %.6e at block %d, i %d, j %d" % (f, n, e, at[0], at[1], at[2]))
        o = cr.order(es[0][1], es[1][1], es[0][0], es[1][0])
        print("  %-5s order %.3f; range over the band at N16 %.6e" % (f, o, rng))
        if not all(e >= FLOOR * rng for _, e, _ in es):
            print("  %-5s not judged: an error below %.0e of its range (round-off)" % (f, FLOOR))
            continue
        judged += 1
        ok, text = cr.check("(seam %s)" % f, [e for _, e, _ in es], [n for n, _, _ in es], 2, fmt="%.6e")
        print("  " + text)
        ok_all = ok_all and ok
    if judged == 0:
        print("  no field judged")
        ok_all = False
    print("  Result: %s" % ("PASS" if ok_all else "FAIL"))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
