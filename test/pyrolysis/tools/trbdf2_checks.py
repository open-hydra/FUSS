#!/usr/bin/env python3
"""trbdf2_checks.py -- the checks of the tr-bdf2 gates of plan 18 on FUSS's own outputs (run_physics_gates.sh).

    trbdf2_checks.py fallback <case>               G-P: a sudden wall-pressure drop, the first step falls back
    trbdf2_checks.py groups <two-block case> <one-block case>
                                                   G-GRP leg A: the fallback of one block leaves the other's TR-BDF2
    trbdf2_checks.py same <var> <case A> <case B>  every field file of A and B carries the same <var> (exact)
    trbdf2_checks.py nonvacuous <case>             the run took the tr-bdf2 step (set-up line, sweeps_g > 0)

OUTPUT/darcy.txt of a tr-bdf2 run has twelve columns, today's six first:
  iter time block sweeps resid dp_last sweeps_g picard comp fallback pmin pmax
(pmin, pmax: the extremes of the block's checked stage pressures / p-ref; fallback: 0/1 of the block's component).
Every check is exact (integers, the table bounds, byte-equal values); no bound is a FUSS-measured number.
Every run checked must have taken the tr-bdf2 step: its log carries the set-up line `time-scheme  tr-bdf2` and its
darcy.txt a nonzero sweeps_g (non-vacuity). Python 3.6, no numpy.
"""
import glob
import os
import re
import sys

P_REF_DEFAULT = 101325.0      # [FUSS-Darcy] p-ref default (Register_Darcy.f90)


def die(msg):
    print("trbdf2_checks: FAIL %s" % msg)
    sys.exit(1)


def read_darcy12(case):
    rows = []
    for line in open(os.path.join(case, "OUTPUT", "darcy.txt")):
        s = line.split()
        if not s or s[0].startswith("#"):
            continue
        if len(s) != 12:
            die("%s/OUTPUT/darcy.txt: a row of %d columns (a tr-bdf2 run writes 12): %s" % (case, len(s), line.strip()))
        rows.append({"iter": int(s[0]), "t": float(s[1]), "block": int(s[2]), "sweeps": int(s[3]), "resid": float(s[4]),
                     "dp": float(s[5]), "sweeps_g": int(s[6]), "picard": int(s[7]), "comp": int(s[8]),
                     "fallback": int(s[9]), "pmin": float(s[10]), "pmax": float(s[11])})
    if not rows:
        die("%s/OUTPUT/darcy.txt has no row" % case)
    return rows


def read_zones(path):
    """every zone of an ORION ASCII Tecplot BLOCK file: [(I, J, K), SOLUTIONTIME, {name: [values]}]"""
    lines = open(path).read().split("\n")
    names = [t.strip('"') for t in lines[0].split("=", 1)[1].split() if t.strip('"')]
    zones, i = [], 1
    while i < len(lines):
        m = re.search(r"I=\s*(\d+),\s*J=\s*(\d+),\s*K=\s*(\d+)", lines[i]) if lines[i].lstrip().startswith("ZONE") else None
        if not m:
            i += 1
            continue
        I, J, K = (int(x) for x in m.groups())
        ts = re.search(r"SOLUTIONTIME=([-+0-9.Ee]+)", lines[i])
        nn, nc = I * J * K, (I - 1) * (J - 1) * max(K - 1, 1)
        i += 1
        d = {}
        for nm in names:
            n = nn if nm in ("x", "y", "z") else nc
            d[nm] = [float(v) for v in lines[i:i + n]]
            i += n
        zones.append(((I, J, K), float(ts.group(1)) if ts else None, d))
    return zones


def field_files(case):
    return sorted(glob.glob(os.path.join(case, "OUTPUT", "field*.tec")))


def plev(case):
    """the p-levels of INPUT/gas.dat (one material): the p of each zone's first row"""
    out, want = [], False
    for line in open(os.path.join(case, "INPUT", "gas.dat")):
        if line.lstrip().startswith("ZONE"):
            want = True
            continue
        if want:
            tok = line.split()
            try:
                v = [float(x) for x in tok]
            except ValueError:
                continue
            if len(v) == 5:
                out.append(v[1])
                want = False
    return out


def p_ref(case):
    for line in open(os.path.join(case, "input.ini")):
        t = line.split(";", 1)[0].split("=", 1)
        if len(t) == 2 and t[0].strip() == "p-ref":
            return float(t[1])
    return P_REF_DEFAULT


def nonvacuous(case, rows):
    log = open(os.path.join(case, "run.log")).read()
    if not re.search(r"time-scheme\s+tr-bdf2", log):
        die("%s: no set-up line `time-scheme  tr-bdf2` in run.log (the run did not take the tr-bdf2 step)" % case)
    if not any(r["sweeps_g"] > 0 for r in rows):
        die("%s: no nonzero sweeps_g in darcy.txt" % case)


def cmd_fallback(case):
    rows = read_darcy12(case)
    nonvacuous(case, rows)
    lev = plev(case)
    pr = p_ref(case)
    first = [r for r in rows if r["iter"] == rows[0]["iter"]]
    ok = True
    for r in first:
        good = r["fallback"] == 1 and r["pmin"] < lev[0] / pr
        ok = ok and good
        print("  (a) step %d block %d: fallback %d (want 1), logged stage pmin %.6e p-ref (want < p_lev(1)/p-ref = "
              "%.6e)  %s" % (r["iter"], r["block"], r["fallback"], r["pmin"], lev[0] / pr, "PASS" if good else "FAIL"))
    pmin, pmax, nf = 1e300, -1e300, 0
    for f in field_files(case):
        for dims, t, d in read_zones(f):
            pmin, pmax = min(pmin, min(d["p_pg"])), max(pmax, max(d["p_pg"]))
            nf += 1
    good = nf > 0 and lev[0] <= pmin and pmax <= lev[-1]
    ok = ok and good
    print("  (b) end-of-step p over %d field zone(s): [%.6e, %.6e] Pa inside the gas table [%.6e, %.6e] Pa  %s" % (
        nf, pmin, pmax, lev[0], lev[-1], "PASS" if good else "FAIL"))
    nfall = sum(r["fallback"] for r in rows)
    print("  (c) fallback steps %d of %d (reported, not bounded)" % (nfall, len(set(r["iter"] for r in rows))))
    return ok


def cmd_groups(case2, case1):
    rows = read_darcy12(case2)
    nonvacuous(case2, rows)
    one = read_darcy12(case1)
    nonvacuous(case1, one)
    ok = True
    it0 = rows[0]["iter"]
    want = {1: (1, 1), 2: (0, 2)}
    for r in [r for r in rows if r["iter"] == it0]:
        w = want.get(r["block"])
        good = w is not None and (r["fallback"], r["comp"]) == w
        ok = ok and good
        print("  (a) step %d block %d: fallback %d comp %d (want %s)  %s" % (
            r["iter"], r["block"], r["fallback"], r["comp"], "fallback %d comp %d" % w if w else "-",
            "PASS" if good else "FAIL"))
    for b in (1, 2):
        print("      block %d: fallback on %d of %d steps" % (b, sum(r["fallback"] for r in rows if r["block"] == b),
                                                              len([r for r in rows if r["block"] == b])))
    bad = [r for r in rows + one if (r["fallback"] == 0 and (r["sweeps"], r["sweeps_g"]) != (2, 2)) or
           (r["fallback"] == 1 and (r["sweeps"], r["sweeps_g"]) != (1, 2))]
    good = not bad
    ok = ok and good
    print("  (b) precondition: sweeps 2 and sweeps_g 2 on every tr-bdf2 row, sweeps 1 on every fallback row, both runs"
          " (%d rows)  %s%s" % (len(rows) + len(one), "PASS" if good else "FAIL",
                                "" if good else ": first offender %s" % bad[0]))
    f2, f1 = field_files(case2), field_files(case1)
    n, diff = 0, 0
    if [os.path.basename(f) for f in f2] != [os.path.basename(f) for f in f1]:
        print("  (c) the two runs wrote different field files  FAIL")
        return False
    for a, b in zip(f2, f1):
        za, zb = read_zones(a), read_zones(b)
        if len(za) != 2 or len(zb) != 1 or za[1][1] != zb[0][1]:
            print("  (c) %s: zones %d / %d, times %s / %s  FAIL" % (os.path.basename(a), len(za), len(zb),
                                                                   za[-1][1], zb[0][1]))
            return False
        n += 1
        diff += sum(1 for x, y in zip(za[1][2]["p_pg"], zb[0][2]["p_pg"]) if x != y)
    good = n > 0 and diff == 0
    ok = ok and good
    print("  (c) block 2's p_pg = the one-block run's in %d field files: %d value(s) differ  %s" % (
        n, diff, "PASS" if good else "FAIL"))
    return ok


def cmd_same(var, ca, cb):
    fa, fb = field_files(ca), field_files(cb)
    if not fa or [os.path.basename(f) for f in fa] != [os.path.basename(f) for f in fb]:
        print("  %s: the two runs wrote different field files (%d / %d)  FAIL" % (var, len(fa), len(fb)))
        return False
    diff, n = 0, 0
    for a, b in zip(fa, fb):
        za, zb = read_zones(a), read_zones(b)
        if len(za) != len(zb):
            print("  %s: %s has %d / %d zones  FAIL" % (var, os.path.basename(a), len(za), len(zb)))
            return False
        for x, y in zip(za, zb):
            n += len(x[2][var])
            diff += sum(1 for u, v in zip(x[2][var], y[2][var]) if u != v)
    print("  %s identical in %d field files (%d values): %d differ  %s" % (var, len(fa), n, diff,
                                                                          "PASS" if diff == 0 else "FAIL"))
    return diff == 0


def main(argv):
    if not argv:
        die("usage: see the docstring")
    if argv[0] == "fallback" and len(argv) == 2:
        ok = cmd_fallback(argv[1])
    elif argv[0] == "groups" and len(argv) == 3:
        ok = cmd_groups(argv[1], argv[2])
    elif argv[0] == "same" and len(argv) == 4:
        ok = cmd_same(argv[1], argv[2], argv[3])
    elif argv[0] == "nonvacuous" and len(argv) == 2:
        nonvacuous(argv[1], read_darcy12(argv[1]))
        ok = True
    else:
        die("unknown command %s" % " ".join(argv))
    print("trbdf2_checks %s: %s" % (argv[0], "PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
