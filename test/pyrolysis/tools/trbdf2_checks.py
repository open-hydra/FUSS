#!/usr/bin/env python3
"""trbdf2_checks.py -- the checks of the tr-bdf2 gates of plan 18 on FUSS's own outputs (run_physics_gates.sh).

    trbdf2_checks.py fallback <case>               G-P: a sudden wall-pressure drop, the first step falls back
    trbdf2_checks.py groups <two-block case> <one-block case>
                                                   G-GRP leg A: the fallback of one block leaves the other's TR-BDF2
    trbdf2_checks.py lagrange307 <case> <p>        the deck can see a 307 stage value that is not exact: the Lagrange
                                                   form of three equal values p, on the run's own step times, is not p
                                                   on at least one step (a double-precision replica of its arithmetic)
    trbdf2_checks.py datum <case A> <case B>       the gas enthalpy datum: B is A with h_g + C; T of A and B equal
                                                   within the round-off bound of the energy update (see cmd_datum)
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
import json
import math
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


def cmd_lagrange307(case, p):
    """the stage-gamma value of a 307 face before plan 18's difference form: the Lagrange quadratic through the last two
    exchange values and the step-end one, pwh(1) L_a + pwh(2) L_b + pw L_1, with Darcy_Stage_Wall_Pressures' operation
    order (each term left to right, quotients: nothing to fuse), on the run's step times (dt constant: the first row's
    time; every row's time must be reproduced by t = t + dt, as the solver accumulates it). Equal values make the
    difference form exact (pw + L_a 0 + L_b 0); this says whether the deck would see the Lagrange form (PASS: inexact on
    at least one step)"""
    p = float(p)
    g = 2.0 - math.sqrt(2.0)
    rows = [r for r in read_darcy12(case) if r["block"] == 1]
    dt = rows[0]["t"]
    t = [0.0]
    for r in rows:
        t.append(t[-1] + dt)
        if t[-1] != r["t"]:
            die("%s: step %d ends at %r, not at the accumulated %r (the replica needs a constant step)" % (
                case, r["iter"], r["t"], t[-1]))
    bad = []
    for n in range(2, len(rows)):          # step n + 1 runs from t[n] to t[n+1] with history values at t[n-1], t[n]
        ta, tb, t1, tg = t[n - 1], t[n], t[n] + dt, t[n] + g * dt
        q = (p * (tg - tb) * (tg - t1) / ((ta - tb) * (ta - t1))
             + p * (tg - ta) * (tg - t1) / ((tb - ta) * (tb - t1))) \
            + p * (tg - ta) * (tg - tb) / ((t1 - ta) * (t1 - tb))
        if q != p:
            bad.append((n + 1, q - p))
    good = len(bad) > 0
    print("  (l) %s: the Lagrange form of three equal values %.1f Pa, %d steps of %.17g s: inexact on %d of %d steps "
          "with two history values%s  %s" % (os.path.basename(os.path.normpath(case)), p, len(rows), dt, len(bad),
                                            len(rows) - 2, (" (first: step %d, %+.3e Pa)" % bad[0]) if bad else "",
                                            "PASS" if good else "FAIL"))
    return good


NEWTON_REL_F = 1.0e-13       # Lib_Pyrolysis.f90: the energy inversion stops at |f(T)| <= NEWTON_REL_F |E|


def cmd_datum(ca, cb):
    """B = A with the gas table's h + C (make_exact_case --h-datum). E = H_s + G h_g - eps p (type 2) carries G h_g, so
    a datum shift adds C G to E; the update keeps E_B - E_A = C G exactly in exact arithmetic iff the energy flux is
    h_g times the mass flux that changes G (the step's b-weighted face flows), and then T_A = T_B. Any other pricing
    adds C (mass priced - mass stored) to E_B: a temperature error C dm / (rho_s c_s) that grows with C.
    Bound (a priori, double precision, nothing measured): each step's inversion stops at |f| <= NEWTON_REL_F |E| in each
    run, and the update's sums carry at most 64 eps (|E| + |C| G) of round-off (64: the factor of Mod_Darcy's floor),
    so per step |T_A - T_B| grows by at most (2 NEWTON_REL_F + 64 eps) (|E| + |C| G) / (rho_s c_s); summed over the
    N steps (no decay credited): TOL = N (2 NEWTON_REL_F + 64 eps) max(|E| + |C| G) / (rho_s c_s), with |E| <= rho_s
    c_s |T - T0| + G (cp_g |T - T0| + |C|) + eps_g p over every cell of every output of both runs (the tables of the
    kinetic slab: h_s = c_s (T - T0), h_g = cp_g (T - T0) + datum)."""
    ma = json.load(open(os.path.join(ca, "case.json")))
    mb = json.load(open(os.path.join(cb, "case.json")))
    C = mb["h_datum"] - ma["h_datum"]
    if C == 0.0 or ma["freeze"] != 1.0 or mb["freeze"] != 1.0:
        die("datum: B must shift the datum (C = %r) and both solids be as tabulated (freeze %r, %r)" % (
            C, ma["freeze"], mb["freeze"]))
    for key in ("ncells", "vnn", "p0", "p_wall", "T0", "A", "F", "Kv", "Kc", "face1", "t_end"):
        if ma[key] != mb[key]:
            die("datum: A and B differ in %s (%r, %r)" % (key, ma[key], mb[key]))
    rows_a, rows_b = read_darcy12(ca), read_darcy12(cb)
    nonvacuous(ca, rows_a)
    nonvacuous(cb, rows_b)
    if len(rows_a) != len(rows_b):
        die("datum: %d steps in A, %d in B" % (len(rows_a), len(rows_b)))
    fa, fb = field_files(ca), field_files(cb)
    if [os.path.basename(f) for f in fa] != [os.path.basename(f) for f in fb] or not fa:
        die("datum: the field files of A and B differ")
    T0, rc, cpg, eps = ma["T0"], ma["rho_v"] * ma["cp"], ma["cpg"], ma["eps"]
    dT, Emax, dTlive, dplive = 0.0, 0.0, 0.0, 0.0
    for f, g in zip(fa, fb):
        for (da, ta, za), (db, tb, zb) in zip(read_zones(f), read_zones(g)):
            if da != db or ta != tb:
                die("datum: %s: zones differ" % os.path.basename(f))
            for i in range(len(za["T"])):
                dT = max(dT, abs(za["T"][i] - zb["T"][i]))
                dTlive = max(dTlive, abs(za["T"][i] - T0))
                dplive = max(dplive, abs(za["p_pg"][i] - ma["p0"]))
                for z, C_ in ((za, 0.0), (zb, C)):
                    G = z["eta_st"][i] * z["p_pg"][i]
                    d = abs(z["T"][i] - T0)
                    Emax = max(Emax, rc * d + G * (cpg * d + abs(C_ + ma["h_datum"])) + eps * z["p_pg"][i])
    G_C = Emax           # |E| + |C| G <= 2 Emax (Emax already holds G |C| of B)
    tol = len(rows_a) * (2.0 * NEWTON_REL_F + 64.0 * 2.220446049250313e-16) * 2.0 * G_C / rc
    good = dT <= tol and dTlive > 0.0 and dplive > 0.0
    print("  (d) datum shift C = %.6g J/kg, %d steps, %d field files: max |T_B - T_A| %.3e K <= %.3e K (the round-off "
          "bound, max |E| %.4e J/m3); the solid is live (max |T - T0| %.3e K), the gas moves (max |p - p0| %.3e Pa)  %s"
          % (C, len(rows_a), len(fa), dT, tol, Emax, dTlive, dplive, "PASS" if good else "FAIL"))
    return good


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
    elif argv[0] == "lagrange307" and len(argv) == 3:
        ok = cmd_lagrange307(argv[1], argv[2])
    elif argv[0] == "datum" and len(argv) == 3:
        ok = cmd_datum(argv[1], argv[2])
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
