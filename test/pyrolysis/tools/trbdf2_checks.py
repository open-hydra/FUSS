#!/usr/bin/env python3
"""trbdf2_checks.py -- the checks of the tr-bdf2 gates on FUSS's own outputs (run_physics_gates.sh).

    trbdf2_checks.py fallback <case>               a sudden wall-pressure drop: the first step falls back
    trbdf2_checks.py groups <two-block case> <one-block case>
                                                   two unconnected blocks: the fallback of one block leaves the other's TR-BDF2
    trbdf2_checks.py lagrange307 <case> <p>        the deck can see a 307 stage value that is not exact: the Lagrange
                                                   form of three equal values p, on the run's own step times, is not p
                                                   on at least one step (a double-precision replica of its arithmetic)
    trbdf2_checks.py datum <case A> <case B>       the gas enthalpy datum: B is A with h_g + C; T of A and B equal
                                                   within the round-off bound of the energy update (see cmd_datum)
    trbdf2_checks.py groups3 <three-block case>    blocks 1 + 2 joined by a 101 face fall back together,
                                                   block 3 keeps TR-BDF2; the 101 face's two sides carry opposite gas
                                                   flows (OUTPUT/interface-flux.txt, the pairing rule of
                                                   test/moving-mesh/conjugate_receding_t2/verify.py)
    trbdf2_checks.py blocks <one> <cut> <one BE> <cut BE>
                                                   one block vs the same slab cut in blocks, both tr-bdf2: the
                                                   steps that fall back identical (exact); p_pg, T within 10 x the
                                                   backward-Euler pair's difference (measured floor)
    trbdf2_checks.py restart <cont> <rst> <rst without history> <cont BE> <rst BE> <first leg's field.tec>
                                                   the restarted outputs = the continuous run's within 10 x the
                                                   backward-Euler pair's difference (measured floor); the restart
                                                   without p_prev, eta_st_prev, dt_prev differs at its first output
                                                   by >= 100 x that floor
    trbdf2_checks.py alter307 <state file> pressure|time|count
                                                   edit a 307 row's exchange history in a bc306-state.dat in place:
                                                   pw_1 + 1 Pa, t_1 moved back by half its interval, or nwh 2 -> 1
    trbdf2_checks.py restart307m <cont> <rst> <first leg's field.tec> <first leg's bc306-state.dat> <alt>...
                                                   the restart of a 307 face under a moving wall pressure: the restarted
                                                   run = the continuous one (exact); each altered history changes it
    trbdf2_checks.py same <var> <case A> <case B>  every field file of A and B carries the same <var> (exact)
    trbdf2_checks.py nonvacuous <case>             the run took the tr-bdf2 step (set-up line, sweeps_g > 0)

OUTPUT/darcy.txt of a tr-bdf2 run has twelve columns, backward Euler's six first:
  iter time block sweeps resid dp_last sweeps_g picard comp fallback pmin pmax
(pmin, pmax: the extremes of the block's checked stage pressures / p-ref; fallback: 0/1 of the block's component).
Every check is exact (integers, the table bounds, byte-equal values) but three: blocks (b), restart (r) and
restart307 (r) bound a tr-bdf2 difference by 10 x the same difference of a backward-Euler pair of runs, a MEASURED
FLOOR (labelled so where printed). The factor 10 is a chosen margin: its mechanism is not named, no argument bounds
the round-off of the tr-bdf2 pair by the backward-Euler pair's. Where the backward-Euler pair is bit-identical (0) the
bound is exact identity.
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
    nfall = len(set(r["iter"] for r in rows if r["fallback"] == 1))      # a step once, however many blocks fell back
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
    bad = [r for r in [sweeps_ok(rows), sweeps_ok(one)] if r is not None]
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
    """the stage-gamma value of a 307 face before the difference form: the Lagrange quadratic through the last two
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


def sweeps_ok(rows):
    """one sweep per solve: sweeps 2, sweeps_g 2 on a tr-bdf2 row, sweeps 1 (the backward-Euler solve) on a fallback
    row; the first offender or None"""
    for r in rows:
        if (r["fallback"] == 0 and (r["sweeps"], r["sweeps_g"]) != (2, 2)) or \
           (r["fallback"] == 1 and (r["sweeps"], r["sweeps_g"]) != (1, 2)):
            return r
    return None


def cmd_groups3(case):
    rows = read_darcy12(case)
    nonvacuous(case, rows)
    ok = True
    it0 = rows[0]["iter"]
    want = {1: (1, 1), 2: (1, 1), 3: (0, 2)}
    seen = set()
    for r in [r for r in rows if r["iter"] == it0]:
        w = want.get(r["block"])
        seen.add(r["block"])
        good = w is not None and (r["fallback"], r["comp"]) == w
        ok = ok and good
        print("  (a) step %d block %d: fallback %d comp %d (want %s)  %s" % (
            r["iter"], r["block"], r["fallback"], r["comp"], "fallback %d comp %d" % w if w else "-",
            "PASS" if good else "FAIL"))
    if seen != set(want):
        print("  (a) step %d: rows of blocks %s (want 1, 2, 3)  FAIL" % (it0, sorted(seen)))
        ok = False
    for b in (1, 2, 3):
        print("      block %d: fallback on %d of %d steps" % (b, sum(r["fallback"] for r in rows if r["block"] == b),
                                                              len([r for r in rows if r["block"] == b])))
    # the component's blocks fall back together on EVERY step, not only the first
    byit = {}
    for r in rows:
        byit.setdefault(r["iter"], {})[r["block"]] = r
    split = [it for it, d in sorted(byit.items()) if 1 in d and 2 in d and d[1]["fallback"] != d[2]["fallback"]]
    good = not split
    ok = ok and good
    print("  (a) blocks 1 and 2 (one component) share the fallback on every step (%d steps)  %s%s" % (
        len(byit), "PASS" if good else "FAIL", "" if good else ": first step apart %d" % split[0]))
    bad = sweeps_ok(rows)
    ok = ok and bad is None
    print("  (b) precondition: one sweep per solve on every row (%d rows)  %s%s" % (
        len(rows), "PASS" if bad is None else "FAIL", "" if bad is None else ": first offender %s" % bad))
    path = os.path.join(case, "OUTPUT", "interface-flux.txt")
    if not os.path.exists(path):
        print("  (c) no OUTPUT/interface-flux.txt ([FUSS-Ablation] dump-interface-flux = true)  FAIL")
        return False
    by = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        r = line.split()
        by[(r[0], tuple(int(x) for x in r[1:6]))] = (tuple(int(x) for x in r[6:11]), [float(x) for x in r[11:14]])
    worst, mx, npair = 0.0, 0.0, 0
    for (t, key), (part, v) in by.items():
        if (t, part) not in by:
            continue
        npair += 1
        worst = max(worst, abs(v[1] + by[(t, part)][1][1]))
        mx = max(mx, abs(v[1]))
    rel = worst / mx if mx > 0 else float("inf")
    good = npair > 0 and mx > 0 and rel <= 1.0e-12
    ok = ok and good
    print("  (c) 101 ledger: %d face rows paired, max|qm_if,A + qm_if,B| %.3e of max|qm_if| %.3e: %.3e (<= 1e-12)  %s"
          % (npair, worst, mx, rel, "PASS" if good else "FAIL"))
    return ok


def cell_map(path):
    """{(x_c, y_c, z_c) rounded to 1e-12: {var: value}} over every zone of a field file, and its SOLUTIONTIME"""
    out, t = {}, None
    for (I, J, K), ts, d in read_zones(path):
        t = ts
        Kc = max(K - 1, 1)
        for k in range(Kc):
            for j in range(J - 1):
                for i in range(I - 1):
                    c = i + (I - 1) * (j + (J - 1) * k)
                    nodes = [(i + a) + I * ((j + b) + J * (k + e)) for a in (0, 1) for b in (0, 1)
                             for e in ((0, 1) if K > 1 else (0,))]
                    key = tuple(round(sum(d[x][n] for n in nodes) / len(nodes), 12) for x in ("x", "y", "z"))
                    out[key] = {"p_pg": d["p_pg"][c], "T": d["T"][c]}
    return out, t


def pair_diff(ca, cb):
    """max |p_pg| and |T| differences of two runs of one slab, over the field files both wrote, matched by name, time
    and cell centre; None when the files, times or cells do not match"""
    fa, fb = field_files(ca), field_files(cb)
    if not fa or [os.path.basename(f) for f in fa] != [os.path.basename(f) for f in fb]:
        return None
    dp = dT = 0.0
    for a, b in zip(fa, fb):
        ma, ta = cell_map(a)
        mb, tb = cell_map(b)
        if ta != tb or set(ma) != set(mb):
            return None
        for key, v in ma.items():
            dp = max(dp, abs(v["p_pg"] - mb[key]["p_pg"]))
            dT = max(dT, abs(v["T"] - mb[key]["T"]))
    return dp, dT, len(fa)


def cmd_blocks(one, cut, one_be, cut_be):
    ok = True
    r1, rc = read_darcy12(one), read_darcy12(cut)
    nonvacuous(one, r1)
    nonvacuous(cut, rc)
    f1 = sorted(set(r["iter"] for r in r1 if r["fallback"] == 1))
    fc = sorted(set(r["iter"] for r in rc if r["fallback"] == 1))
    good = f1 == fc
    ok = ok and good
    print("  (a) steps that fall back: one block %d, cut %d, the same steps %s%s  %s" % (
        len(f1), len(fc), good, " (none fall back on this case: the equality is vacuous here)" if not f1 and not fc
        else "", "PASS" if good else "FAIL"))
    tr, be = pair_diff(one, cut), pair_diff(one_be, cut_be)
    if tr is None or be is None:
        print("  (b) the runs wrote different field files, times or cells (tr-bdf2 %s, backward Euler %s)  FAIL" % (
            "ok" if tr else "mismatch", "ok" if be else "mismatch"))
        return False
    for q, name in ((0, "p_pg [Pa]"), (1, "T [K]")):
        bound = 10.0 * be[q]
        good = tr[q] <= bound
        ok = ok and good
        print("  (b) max|%s one - cut| over %d files: tr-bdf2 %.3e <= 10 x backward Euler's %.3e = %.3e (measured "
              "floor: the group corrections are not one line's arithmetic)  %s" % (name, tr[2], tr[q], be[q], bound,
                                                                                   "PASS" if good else "FAIL"))
    return ok


def by_time(case, t_after=None):
    """{SOLUTIONTIME: {cell centre: {p_pg, T}}} of every field file of a run (OUTPUT/field*.tec), the files with a
    time > t_after only when given"""
    out = {}
    for f in field_files(case):
        m, t = cell_map(f)
        if t is None or (t_after is not None and t <= t_after * (1.0 + 1.0e-12)):
            continue
        out[t] = m
    return out


def leg2_diff(cont, rst, t0):
    """per restarted output (time > t0, matched with the continuous run's output of the same time to 1e-12
    relative), the max |p_pg| and |T| differences; None when an output has no partner or other cells"""
    a, b = by_time(cont), by_time(rst, t0)
    if not b:
        return None
    rows = []
    for t in sorted(b):
        ta = [x for x in a if abs(x - t) <= 1.0e-12 * max(abs(t), 1.0)]
        if len(ta) != 1 or set(a[ta[0]]) != set(b[t]):
            return None
        ma, mb = a[ta[0]], b[t]
        rows.append((t, max(abs(ma[k]["p_pg"] - mb[k]["p_pg"]) for k in mb),
                     max(abs(ma[k]["T"] - mb[k]["T"]) for k in mb)))
    return rows


def leg2_by_order(cont, rst, t0):
    """per restarted output of rst, paired by order with cont's outputs of time > t0 (the k-th with the k-th):
    (t of rst, t of cont, max |p_pg| and |T| differences); None when the counts or the cells differ. For a restarted
    run that is not the continuous one (the restart without the history): its steps, set by its own state, move
    away from the continuous run's after its first, so its later outputs have no partner of the same time"""
    a, b = by_time(cont, t0), by_time(rst, t0)
    ta, tb = sorted(a), sorted(b)
    if not tb or len(ta) != len(tb):
        return None
    rows = []
    for x, y in zip(tb, ta):
        if set(a[y]) != set(b[x]):
            return None
        rows.append((x, y, max(abs(a[y][k]["p_pg"] - b[x][k]["p_pg"]) for k in b[x]),
                     max(abs(a[y][k]["T"] - b[x][k]["T"]) for k in b[x])))
    return rows


def cont_rates(cont):
    """{t: r} for every output of the continuous run: r = max over the cells of |dp_pg/dt| by the secants of the two
    output intervals beside t (one at the ends)"""
    a = by_time(cont)
    ts = sorted(a)
    sec = [max(abs(a[t1][k]["p_pg"] - a[t0][k]["p_pg"]) for k in a[t1]) / (t1 - t0) for t0, t1 in zip(ts[:-1], ts[1:])]
    out = {}
    for n, t in enumerate(ts):
        side = ([sec[n - 1]] if n > 0 else []) + ([sec[n]] if n < len(sec) else [])
        out[t] = max(side) if side else float("nan")
    return out


def leg1_time(path):
    """SOLUTIONTIME of the file a restarted leg read (the first leg's OUTPUT/field.tec, kept by the gate)"""
    return cell_map(path)[1]


def cmd_restart(cont, rst, drop, cont_be, rst_be, t0file):
    """restart continuity: continuous 2N steps vs N + restart N with the key; the floor = the same pair run backward Euler"""
    ok = True
    t0 = leg1_time(t0file)
    for c in (cont, rst, drop):
        nonvacuous(c, read_darcy12(c))
    tr, be, dr = leg2_diff(cont, rst, t0), leg2_diff(cont_be, rst_be, t0), leg2_by_order(cont, drop, t0)
    why = "" if dr is not None else "; the restart without history: other numbers of outputs or other cells"
    if dr is not None and not abs(dr[0][0] - dr[0][1]) <= 1.0e-12 * max(abs(dr[0][0]), 1.0):
        # the first restarted step starts from the file's state: its time is the continuous run's
        why = "; the restart without history: its first output %.3e s off the continuous run's" % (dr[0][0] - dr[0][1])
        dr = None
    if tr is None or be is None or dr is None:
        print("  (r) the restarted outputs have no partner of the same time in the continuous run (tr %s, be %s, "
              "drop %s%s)  FAIL" % (tr is not None, be is not None, dr is not None, why))
        return False
    for q, name in ((1, "p_pg [Pa]"), (2, "T [K]")):
        fl = max(r[q] for r in be)
        w = max(r[q] for r in tr)
        good = w <= 10.0 * fl
        ok = ok and good
        rule = ("exact identity (the backward-Euler pair is bit-identical: 17-digit files)" if fl == 0.0 else
                "<= 10 x the backward-Euler pair's %.3e (measured floor: ASCII restart files)" % fl)
        print("  (r) max|%s continuous - restarted| over %d outputs: %.3e, %s  %s" % (name, len(tr), w, rule,
                                                                                      "PASS" if good else "FAIL"))
    fl = max(r[1] for r in be)
    first = dr[0][2]
    good = first >= 100.0 * fl and first > 0.0
    ok = ok and good
    print("  (n) non-vacuity: the restart without the three history columns differs at the first restarted output "
          "(t = %.6g s) by %.3e Pa %s  %s" % (dr[0][0], first, "> 0 (the floor is 0)" if fl == 0.0 else
                                             ">= 100 x %.3e Pa" % fl, "PASS" if good else "FAIL"))
    print("      (that run at its last output, paired by order: %.3e Pa, its time %.3e s from the continuous run's; "
          "the no-history step's excursion decays)" % (dr[-1][2], dr[-1][0] - dr[-1][1]))
    # the later outputs are paired by order: their instants differ by right (that run's steps follow its own state).
    # Comparing two instants dt apart adds at most |dt| max|dp/dt| to a difference (first-order Taylor; the rate a
    # secant of the continuous run's consecutive outputs, on either side of its output): it must stay below 1 % of the
    # smallest difference of the pairs, so that the leg sets the two runs side by side, not two instants. NaN fails
    rate = cont_rates(cont)
    k = max(range(len(dr)), key=lambda n: abs(dr[n][0] - dr[n][1]) * rate[dr[n][1]])
    eff = abs(dr[k][0] - dr[k][1]) * rate[dr[k][1]]
    small = min(r[2] for r in dr)
    good = eff <= 0.01 * small
    ok = ok and good
    print("  (n) paired by order, %d outputs each: max |t - t_continuous| %.3e s; |t - t_continuous| x max|dp/dt| "
          "at most %.3e Pa (output %d) <= 1 %% of the smallest paired difference %.3e Pa  %s" % (
              len(dr), max(abs(r[0] - r[1]) for r in dr), eff, k + 1, small, "PASS" if good else "FAIL"))
    return ok


def cmd_restart307(cont, rst, cont_be, rst_be, t0file, cross):
    """a 307 restart with the key -- the restarted run's bc306-state.dat 307 rows carry the history (5 + 10
    values), the restart read them without a NOTICE, the restarted outputs = the continuous run's within 10 x the
    backward-Euler pair's difference; the crossing (a backward-Euler first leg) printed the 307 NOTICE"""
    ok = True
    t0 = leg1_time(t0file)
    for c in (cont, rst):
        nonvacuous(c, read_darcy12(c))
    rows = [l.split() for l in open(os.path.join(rst, "OUTPUT", "bc306-state.dat")) if l.strip() and not l.startswith("#")]
    good = bool(rows) and all(len(r) == 15 for r in rows)
    ok = ok and good
    print("  (h) %d rows of the restarted run's bc306-state.dat carry b i j k f + 10 values (nwh pw_1 pw_2 t_1 t_2 after "
          "the five values)  %s" % (len(rows), "PASS" if good else "FAIL"))
    note = " [NOTICE] OUTPUT/bc306-state.dat carries no tr-bdf2 exchange history of the 307 faces: their first step " \
           "takes the step-end value"
    n_rst = sum(1 for l in open(os.path.join(rst, "run2.log")) if l.rstrip("\n") == note)
    n_cross = sum(1 for l in open(os.path.join(cross, "run2.log")) if l.rstrip("\n") == note)
    good = n_rst == 0 and n_cross == 1
    ok = ok and good
    print("  (h) the 307 NOTICE: restart from a tr-bdf2 leg %d (want 0), from a backward-Euler leg %d (want 1)  %s" % (
        n_rst, n_cross, "PASS" if good else "FAIL"))
    tr, be = leg2_diff(cont, rst, t0), leg2_diff(cont_be, rst_be, t0)
    if tr is None or be is None:
        print("  (r) the restarted outputs have no partner of the same time in the continuous run  FAIL")
        return False
    for q, name in ((1, "p_pg [Pa]"), (2, "T [K]")):
        fl = max(r[q] for r in be)
        w = max(r[q] for r in tr)
        good = w <= 10.0 * fl
        ok = ok and good
        rule = ("exact identity (the backward-Euler pair is bit-identical: 17-digit files)" if fl == 0.0 else
                "<= 10 x the backward-Euler pair's %.3e (measured floor: ASCII restart files)" % fl)
        print("  (r) max|%s continuous - restarted| over %d outputs: %.3e, %s  %s" % (name, len(tr), w, rule,
                                                                                      "PASS" if good else "FAIL"))
    return ok


def history_rows(path):
    """the 307 rows of a bc306-state.dat that carry the exchange history (5 + 10 values), as token lists"""
    return [l.split() for l in open(path) if l.strip() and not l.startswith("#") and len(l.split()) == 15]


def cmd_alter307(path, what):
    """one change of every history row of a bc306-state.dat (in place), written in the file's own format"""
    out, n = [], 0
    for line in open(path):
        tok = line.split()
        if line.startswith("#") or len(tok) != 15:
            out.append(line)
            continue
        v = [float(x) for x in tok[5:]]
        if v[5] != 2.0:
            die("alter307: a row with nwh %r (the alterations need two history values)" % v[5])
        if what == "pressure":
            v[6] += 1.0
        elif what == "time":
            v[8] -= 0.5 * (v[9] - v[8])
        elif what == "count":
            v[5] = 1.0
        else:
            die("alter307: unknown alteration %s" % what)
        out.append("".join("%8s" % t for t in tok[:5]) + "".join("%24.16E" % x for x in v) + "\n")
        n += 1
    if n == 0:
        die("alter307: %s has no 307 row with a history" % path)
    open(path, "w").write("".join(out))
    print("alter307: %s on %d row(s) of %s" % (what, n, path))
    return True


def cmd_restart307m(cont, rst, t0file, state1, *alts):
    """the restart of a 307 face's exchange history under a moving wall pressure: the first leg's bc306-state.dat holds
    two different exchange values (the history carries information); the restarted run's outputs = the continuous
    run's (exact: a restart is bit-identical, 17-digit files); a restart whose history was altered (a pressure, a time,
    the count) differs from the continuous run (the restarted step reads the history)"""
    ok = True
    t0 = leg1_time(t0file)
    for c in (cont, rst) + alts:
        nonvacuous(c, read_darcy12(c))
    rows = history_rows(state1)
    good = bool(rows) and all(float(r[10]) == 2.0 and float(r[11]) != float(r[12]) for r in rows)
    ok = ok and good
    print("  (h) the first leg's bc306-state.dat: %d 307 row(s), nwh 2, two different held pressures (%s)  %s" % (
        len(rows), ", ".join("%s / %s" % (r[11], r[12]) for r in rows[:1]), "PASS" if good else "FAIL"))
    d = leg2_diff(cont, rst, t0)
    if d is None:
        print("  (r) the restarted outputs have no partner of the same time in the continuous run  FAIL")
        return False
    for q, name in ((1, "p_pg [Pa]"), (2, "T [K]")):
        w = max(r[q] for r in d)
        good = w == 0.0
        ok = ok and good
        print("  (r) max|%s continuous - restarted| over %d outputs: %.3e (exact identity)  %s" % (
            name, len(d), w, "PASS" if good else "FAIL"))
    for a in alts:
        da = leg2_diff(cont, a, t0)
        good = da is not None and max(r[1] for r in da) > 0.0
        ok = ok and good
        print("  (a) %s: the restart with the altered history differs from the continuous run: first restarted output "
              "%.3e Pa, max %.3e Pa  %s" % (os.path.basename(os.path.normpath(a)), da[0][1] if da else float("nan"),
                                            max(r[1] for r in da) if da else float("nan"), "PASS" if good else "FAIL"))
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
    elif argv[0] == "lagrange307" and len(argv) == 3:
        ok = cmd_lagrange307(argv[1], argv[2])
    elif argv[0] == "datum" and len(argv) == 3:
        ok = cmd_datum(argv[1], argv[2])
    elif argv[0] == "groups3" and len(argv) == 2:
        ok = cmd_groups3(argv[1])
    elif argv[0] == "blocks" and len(argv) == 5:
        ok = cmd_blocks(argv[1], argv[2], argv[3], argv[4])
    elif argv[0] == "restart" and len(argv) == 7:
        ok = cmd_restart(*argv[1:])
    elif argv[0] == "restart307" and len(argv) == 7:
        ok = cmd_restart307(*argv[1:])
    elif argv[0] == "alter307" and len(argv) == 3:
        ok = cmd_alter307(argv[1], argv[2])
    elif argv[0] == "restart307m" and len(argv) >= 6:
        ok = cmd_restart307m(*argv[1:])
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
