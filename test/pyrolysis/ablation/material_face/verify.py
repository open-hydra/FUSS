#!/usr/bin/env python3
"""
The material-face gate: the pyrolysis remap across a face two receding blocks of two materials share, on the deck
generate.py builds from periodic_receding (block 1 TACOT at 300 K; block 2 TACOT2, a copy of TACOT, at 450 K next to
the shared faces and 600 K inside; frozen kinetics; quasi-steady; sdot-override; one step).

    python3 verify.py RUN

RUN: the deck after its run (OUTPUT/field.tec, OUTPUT/energy-budget.txt, run.log: the solver's output). The rule
under test: a face whose two cells hold different materials carries, on each side, the cell's own state, and the
reconstruction of the cell next to it has a zero slope along that direction. Checks, each on its own line:

  (deck)     the deck generate.py writes: T and matID per cell, two materials with the same rows, A = 0 six times.
  (run)      the run ended without an ERROR line, with the step-1 row of energy-budget.txt.
  (notice)   exactly one NOTICE of a face between two materials, naming blocks 1 and 2, TACOT and TACOT2.
  (chi)      every chi of every cell <= TOL_CHI (the material half: a cell that gains volume through the face must
             receive its own material's masses, in its own slots).
  (closure)  the step-1 energy closure R = E_tot + E_abl + Q_out - Q_src - E_tot(0) equals the energy the shared faces
             create when each side carries its own state, L_E = rho_v [h_v(T_1) S_1 + h_v(T_2) S_2] (T_b: block b's
             temperature next to the faces; S_b: the swept volume of block b's 101/201 records, MORPH's formula from
             MESH/mesh.tec and the step-1 nodes, ../shared_face/verify.py's helpers), within TOL_CL (the slope half:
             a face cell of block 2 that read block 1's cells would carry its reconstruction, not its own state).

TOL_CHI, derived (the mechanism of ../../../moving-mesh/remap_wall_outside/verify.py). chi = 0 in every cell and slot
at the start and only the remap moves it (A = 0). Every carried mass is F (1 - 0) = F exactly (interior faces: the
reconstruction of a field 0 in every slot; walls and material faces: the cell's own masses), so the remap gives
q = fl(fl(F V_old + sum_f F dV_f) / V_new) and the recovery chi = min(max(1 - q/F, 0), 1) (Convert_Chi_From). In
exact arithmetic 1 - q/F = -(V_old + sum dV - V_new) / V_new, and the run stops when the step's discrete GCL residual
exceeds gcl-tolerance of max(V_old, V_new) (Mod_Metrics); the roundings: 1 product F V_old, 6 products and 6 sums of
the faces, the division by V_new, the division q/F (1 - q/F is exact, Sterbenz): 15 roundings of terms below
F (V_old + sum |dV|), written 16 eps. With max(V_old, V_new) / V_new <= 1 / (1 - r) for a cell losing a fraction r of
its volume, and (V_old + sum |dV|) / V_new <= (1 + r) / (1 - r):
    TOL_CHI = steps (gcl_tol + 16 eps (1 + r_max)) / (1 - r_max),
steps from energy-budget.txt, gcl_tol from input.ini (default 1e-10, Register_Numerics), r_max <= s / h_min (s the
recession sdot t of the run, h_min the shortest k edge of MESH/mesh.tec). The clamp at 0 keeps the positive part
only. RED_CHI: the derived order of the base's value at a face cell that gains volume through the face and receives
no mass of its own material, |dV| / V ~ 1.9e-5 (the mean swept volume per shared-face record of ../shared_face's
deck over a cell's volume: an order, not this deck's value).

TOL_CL, derived. The budget's roundings, TOL_BAL |E_tot(0)| with TOL_BAL = 1e-12 (as ../shared_face/verify.py), plus
the two evaluations of each record's swept volume, MORPH's and this script's: 24 triangle fluxes of about 10
operations each and their sums, each bounded by 48 eps of the sum of the triangles' magnitudes
0.5 |c| |u| |v| (the norms of the centroid and of the two edges), so |dV_script - dV_solver| <= 96 eps M_rec / 3, and
    TOL_CL = TOL_BAL |E_tot(0)| + rho_v sum_rec |h_v(T_rec)| 32 eps M_rec.
The nodes are read from 17 significant digits (the field file prints 0.d...dE+eee with 17), the binary values.

FUSS_GATE_SELFTEST=1 sets every tolerance below 0 (the proven-red hook: every tolerance check fails).
"""
import importlib.util
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("shared_face_verify", os.path.join(HERE, "..", "shared_face", "verify.py"))
sf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sf)                       # its helpers: read_tec, cell_nodes, nodes, swept, closure, FACE_NODE
read_tec = sf.read_tec

EPS = 2.220446049250313e-16
TOL_BAL = 1.0e-12
RED_CHI = 1.9e-5
SDOT = 1.0e-5
SELFTEST = os.environ.get("FUSS_GATE_SELFTEST", "0") == "1"
T_EXPECT = (300.0, 450.0, 600.0)
NOTICE = re.compile(r"\[NOTICE\] blocks (\d+) and (\d+) recede \(law = nodeshift\) and share a face \(bc\.txt record "
                    r"(\d+)\) between two materials \(([^,()]+), ([^,()]+)\)")
bad = []


def check(tag, ok, text):
    print("%-10s %s  %s" % ("(" + tag + ")", "ok  " if ok else "FAIL", text))
    if not ok:
        bad.append(tag)


def norm(a):
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def tri_mag(p, q, r):
    u, v = sf.sub(q, p), sf.sub(r, p)
    c = ((p[0] + q[0] + r[0]) / 3.0, (p[1] + q[1] + r[1]) / 3.0, (p[2] + q[2] + r[2]) / 3.0)
    return 0.5 * norm(c) * norm(u) * norm(v)


def quad_mag(a, b, c, d):
    m = tuple(0.25 * (a[e] + b[e] + c[e] + d[e]) for e in range(3))
    return tri_mag(a, b, m) + tri_mag(b, c, m) + tri_mag(c, d, m) + tri_mag(d, a, m)


def swept_mag(xo, xn, f):
    """the sum of the triangle magnitudes of sf.swept's 24 triangle fluxes (its rounding scale)"""
    fn = sf.FACE_NODE[f - 1]
    acc = quad_mag(*(xn[fn[e] - 1] for e in range(4))) + quad_mag(*(xo[fn[e] - 1] for e in range(4)))
    for e in range(4):
        n1, n2 = fn[e], fn[0 if e == 3 else e + 1]
        acc += quad_mag(xo[n1 - 1], xo[n2 - 1], xn[n2 - 1], xn[n1 - 1])
    return acc


def cells(zone, name):
    I, J, K = zone["dims"]
    v = zone[name]
    out = {}
    for n in range(len(v)):
        i, j, k = n % (I - 1) + 1, (n // (I - 1)) % (J - 1) + 1, n // ((I - 1) * (J - 1)) + 1
        out[(i, j, k)] = v[n]
    return out


def rows_of(path):
    """{zone title: [rows as text]} of a FUSS table"""
    out, cur = {}, None
    for l in open(path).read().split("\n"):
        if l.startswith("ZONE"):
            cur = re.search(r'T="([^"]*)"', l).group(1)
            out[cur] = []
        elif cur is not None and l.strip() and not l.startswith("I="):
            out[cur].append(l.strip())
    return out


def deck(run):
    ic = list(read_tec(os.path.join(run, "INPUT", "ic.tec")).values())
    ok = len(ic) == 2
    Tface = []
    for b, z in enumerate(ic, start=1):
        T, M = cells(z, "T"), cells(z, "matID")
        J = z["dims"][1]
        want = {c: (T_EXPECT[0] if b == 1 else (T_EXPECT[1] if c[1] in (1, J - 1) else T_EXPECT[2])) for c in T}
        okb = all(T[c] == want[c] for c in T) and all(M[c] == float(b) for c in M)
        check("deck", okb, "block %d: %d cells, T %s K, matID %d" % (b, len(T), "/".join(
            "%.0f" % x for x in sorted(set(T.values()))), b))
        ok = ok and okb
        Tface.append(T_EXPECT[0] if b == 1 else T_EXPECT[1])
    same = True
    for f in ("virgin.dat", "char.dat", "properties.dat", "gas.dat"):
        z = rows_of(os.path.join(run, "INPUT", f))
        for t in [t for t in z if t.startswith("TACOT") and not t.startswith("TACOT2")]:
            same = same and z.get(t.replace("TACOT", "TACOT2", 1)) == z[t]
    s = open(os.path.join(run, "INPUT", "pyrolysis.dat")).read()
    nA = len(re.findall(r"^A\[2\]\[[123]\] 0$", s, re.M))
    nmat = len(re.findall(r"^material \S+", s, re.M))
    check("deck", same and nA == 6 and nmat == 2, "TACOT2's rows %s TACOT's in the four tables; %d materials, A = 0 %d "
          "times (2 and 6 expected)" % ("=" if same else "DIFFER FROM", nmat, nA))
    hv = {}
    for line in open(os.path.join(run, "INPUT", "virgin.dat")):
        t = line.split()
        if len(t) == 8 and re.match(r"^[0-9.]+$", t[0]) and float(t[0]) not in hv:
            hv[float(t[0])] = float(t[2])               # the first zone, TACOT (TACOT2's rows are the same)
    eps, rho = {}, {}
    for line in open(os.path.join(run, "INPUT", "pyrolysis.dat")):
        m = re.match(r"^\s*(epsI|rhoI)\[(\d+)\]\s+(\S+)", line)
        if m and m.group(2) not in (eps if m.group(1) == "epsI" else rho):
            (eps if m.group(1) == "epsI" else rho)[m.group(2)] = float(m.group(3))
    rho_v = sum(eps[i] * rho[i] for i in eps)
    ok = ok and same and nA == 6 and all(T in hv for T in Tface)
    return ok, Tface, hv, rho_v


def gcl_tol(run):
    sec, val = "", 1.0e-10                              # Register_Numerics: gcl-tolerance, default 1.0e-10
    for l in open(os.path.join(run, "input.ini")):
        l = l.split(";")[0].strip()
        m = re.match(r"^\[(.*)\]$", l)
        if m:
            sec = m.group(1)
        elif sec == "FUSS-MeshMotion" and re.match(r"^gcl-tolerance\s*=", l):
            val = float(l.split("=", 1)[1])
    return val


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    run = sys.argv[1]
    ok, Tface, hv, rho_v = deck(run)
    if not ok:
        print("RESULT FAIL: deck (not the deck generate.py builds)")
        return 1

    log = open(os.path.join(run, "run.log")).read()
    R, E0, nrow = sf.closure(run)
    check("run", "[ERROR]" not in log and R is not None, "the run ended without an ERROR line, %d budget rows" % nrow)

    found = NOTICE.findall(log)
    okn = len(found) == 1 and found[0][0:2] == ("1", "2") and found[0][3:5] == ("TACOT", "TACOT2")
    check("notice", okn, "%d NOTICE line(s) of a face between two materials (1 expected: blocks 1 and 2, TACOT, "
          "TACOT2)%s" % (len(found), "" if not found else ": blocks %s and %s, record %s, %s, %s" % found[0]))
    if R is None:
        print("RESULT FAIL: " + ", ".join(sorted(set(bad))))
        return 1

    # chi: every chi column of every cell of the step-1 field
    field = list(read_tec(os.path.join(run, "OUTPUT", "field.tec")).values())
    mesh = list(read_tec(os.path.join(run, "MESH", "mesh.tec")).values())
    rows = [[float(v) for v in l.split()] for l in open(os.path.join(run, "OUTPUT", "energy-budget.txt"))
            if l.strip() and not l.startswith("#")]
    steps, t_end = len(rows) - 1, rows[-1][0]
    hmin = float("inf")
    for z in mesh:
        nd = sf.nodes(z)
        I, J, K = z["dims"]
        for i in range(I):
            for j in range(J):
                for k in range(K - 1):
                    hmin = min(hmin, norm(sf.sub(nd(i, j, k + 1), nd(i, j, k))))
    r_max = SDOT * t_end / hmin
    gt = gcl_tol(run)
    tol_chi = steps * (gt + 16 * EPS * (1 + r_max)) / (1 - r_max) if r_max < 1 else float("nan")
    if SELFTEST:
        tol_chi = -1.0
    chis = [n for n in field[0] if re.match(r"^chi(_\d+)?$", n)]
    worst, where = -1.0, (0, (0, 0, 0), "none")
    for b, z in enumerate(field, start=1):
        for nm in chis:
            for c, v in sorted(cells(z, nm).items()):
                if math.isnan(v):                       # a NaN compares false: it is the worst, and it fails
                    if not math.isnan(worst):
                        worst, where = v, (b, c, nm)
                elif not math.isnan(worst) and abs(v) > worst:
                    worst, where = abs(v), (b, c, nm)
    check("chi", len(chis) == 6 and r_max < 0.5 and worst <= tol_chi,
          "%d chi columns; max |chi| %.3e at block %d cell %s %s; TOL_CHI %.3e = %d step(s) x (gcl-tolerance %.1e + "
          "16 eps (1 + r)) / (1 - r), r_max %.2e; derived red %.1e = %.2g x TOL_CHI"
          % (len(chis), worst, where[0], where[1], where[2], tol_chi, steps, gt, r_max, RED_CHI,
             RED_CHI / tol_chi if tol_chi > 0 else float("inf")))

    # closure: S_b and its rounding scale record by record
    old, new = mesh, field
    S, M, nrec = [0.0, 0.0], [0.0, 0.0], 0
    for line in open(os.path.join(run, "INPUT", "bc.txt")):
        t = line.split()
        if len(t) == 6 and all(x.lstrip("-").isdigit() for x in t) and int(t[5]) in (101, 201):
            b, i, j, k, f = (int(x) for x in t[:5])
            xo, xn = sf.cell_nodes(sf.nodes(old[b - 1]), i, j, k), sf.cell_nodes(sf.nodes(new[b - 1]), i, j, k)
            if xo != xn:
                S[b - 1] += sf.swept(xo, xn, f)
                M[b - 1] += swept_mag(xo, xn, f)
            nrec += 1
    h1, h2 = hv[Tface[0]], hv[Tface[1]]
    LE = rho_v * (h1 * S[0] + h2 * S[1])
    tol_cl = TOL_BAL * abs(E0) + rho_v * (abs(h1) * M[0] + abs(h2) * M[1]) * 32 * EPS
    if SELFTEST:
        tol_cl = -1.0
    d = abs(R - LE)
    check("closure", d <= tol_cl,
          "step 1: R = E_tot + E_abl + Q_out - Q_src - E_tot(0) = %+.6e J against L_E = rho_v [h_v(%.0f) S_1 + "
          "h_v(%.0f) S_2] = %.6g [%.9e x %+.9e + %.9e x %+.9e] = %+.6e J (%d shared-face records): |R - L_E| %.3e J "
          "(<= %.3e J)" % (R, Tface[0], Tface[1], rho_v, h1, S[0], h2, S[1], LE, nrec, d, tol_cl))
    print("RESULT %s" % ("PASS" if not bad else "FAIL: " + ", ".join(sorted(set(bad)))))
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
