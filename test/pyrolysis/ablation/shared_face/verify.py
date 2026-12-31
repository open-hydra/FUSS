#!/usr/bin/env python3
"""
The shared-face gate: conservation of the pyrolysis remap across the faces two blocks share (101 and the
periodic pair 201), on the deck make_jump.py builds from periodic_receding (block 1 at T_A, block 2 at T_B, frozen
kinetics, quasi-steady, sdot-override, one step).

    python3 verify.py HALO_RUN OWN_RUN OWN_EXIT_CODE [--base BASE_RUN]

HALO_RUN: the deck on the binary under test. OWN_RUN: the same deck with the TEST ONLY
[FUSS-MeshMotion] remap-no-reconstruction = true, which carries each cell's OWN vector through a shared face (the rule
before the second-order remap) and must be stopped by the pair audit at step 1. BASE_RUN (optional): the deck on a binary from before the second-order remap,
which has no pair audit: its energy balance shows the leak.

The closed form. In step 1 the remap starts from the initial state, uniform in each block (E_b = rho_v h_v(T_b): chi =
0, quasi-steady, Energy_Full2), and the rule before the second-order remap carries E_b through every shared-face record of block b, so
the pair creates
    L_E = rho_v [ h_v(T_A) S_1 + h_v(T_B) S_2 ],   S_b = sum over block b's 101/201 records of the record's dV,
dV by MORPH's swept-volume formula (Morph_GCL.f90 Morph_Swept_Volumes_Cell: quad_flux, tri_flux; exactly 0 for a cell
whose 8 nodes did not move) between MESH/mesh.tec and the run's step-1 nodes (OUTPUT/field.tec). The two blocks sweep
opposite volumes (S_2 = -S_1 to round-off), so L_E = rho_v (h_v(T_A) - h_v(T_B)) S_1 to round-off.

Checks:
  (deck)     T uniform in each block of INPUT/ic.tec; h_v(T_A), h_v(T_B) rows of INPUT/virgin.dat (integer T: the row
             itself, Tab_Lookup); rho_v = sum epsI rhoI of INPUT/pyrolysis.dat.
  (halo)     HALO_RUN ended normally (no ERROR line, the step-1 row of energy-budget.txt): the pair audit was silent.
  (closure)  HALO_RUN at step 1: |E_tot + E_abl + Q_out - Q_src - E_tot(0)| <= TOL_BAL |E_tot(0)| (the wall faces 301,
             302 of this mesh sweep round-off only: no column books their sweeps).
  (own)      OWN_RUN exit code 1, the pair audit's energy message, its printed sum g within TOL_PRINT |L_E| of L_E.
  (red)      |L_E| >= RED_MARGIN x the larger of the pair audit's printed tolerance and TOL_BAL |E_tot(0)|.
  (base)     with --base: the base binary's closure residual R at step 1 equals that run's own L_E within 2 TOL_BAL |E_tot(0)|,
             and |R| >= RED_MARGIN TOL_BAL |E_tot(0)| (the leak of today's rule, measured).

Tolerances. TOL_BAL = 1e-12: the closure bound of receding_front's check G3 (quasi-steady E is piecewise linear in T and
closes to 3e-15 on remap_uniform). TOL_PRINT = 1e-4: the message prints g as ES12.4, half its last decimal is 5e-5 of a
mantissa >= 1; the step-1 nodes are read back from 16-digit text (a dV error of order 1e-11 of S_1); twice the print
bound. RED_MARGIN = 100.

FUSS_GATE_SELFTEST=1 sets every tolerance to 0 (the proven-red hook).
"""
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "test", "numerics-features", "patch_test"))
from fusstec import read_tec  # noqa: E402

TOL_BAL = 1.0e-12
TOL_PRINT = 1.0e-4
RED_MARGIN = 100.0
if os.environ.get("FUSS_GATE_SELFTEST", "0") == "1":
    TOL_BAL = TOL_PRINT = 0.0

FACE_NODE = [[1, 3, 4, 2], [5, 6, 8, 7], [1, 2, 6, 5], [3, 7, 8, 4], [1, 5, 7, 3], [2, 4, 8, 6]]
bad = []


def check(tag, ok, text):
    print("%-10s %s  %s" % ("(" + tag + ")", "ok  " if ok else "FAIL", text))
    if not ok:
        bad.append(tag)


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def tri_flux(p, q, r):
    u, v = sub(q, p), sub(r, p)
    n = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
    c = ((p[0] + q[0] + r[0]) / 3.0, (p[1] + q[1] + r[1]) / 3.0, (p[2] + q[2] + r[2]) / 3.0)
    return 0.5 * (c[0] * n[0] + c[1] * n[1] + c[2] * n[2])


def quad_flux(a, b, c, d):
    m = tuple(0.25 * (a[e] + b[e] + c[e] + d[e]) for e in range(3))
    return tri_flux(a, b, m) + tri_flux(b, c, m) + tri_flux(c, d, m) + tri_flux(d, a, m)


def swept(xo, xn, f):
    """MORPH's swept volume of face f (1..6) of a cell, nodes in MORPH's gather order (positive outward)"""
    fn = FACE_NODE[f - 1]
    acc = quad_flux(*(xn[fn[e] - 1] for e in range(4))) - quad_flux(*(xo[fn[e] - 1] for e in range(4)))
    for e in range(4):
        n1, n2 = fn[e], fn[0 if e == 3 else e + 1]
        a, b, c, d = xo[n1 - 1], xo[n2 - 1], xn[n2 - 1], xn[n1 - 1]
        acc += quad_flux(a, b, c, d) if n1 < n2 else -quad_flux(d, c, b, a)
    return -acc / 3.0


def nodes(zone):
    I, J, K = zone["dims"]
    return lambda i, j, k: (zone["x"][(k * J + j) * I + i], zone["y"][(k * J + j) * I + i], zone["z"][(k * J + j) * I + i])


def cell_nodes(nd, i, j, k):          # cell (i, j, k) 1-based, MORPH's gather order
    return [nd(i - 1, j - 1, k - 1), nd(i - 1, j - 1, k), nd(i - 1, j, k - 1), nd(i - 1, j, k),
            nd(i, j - 1, k - 1), nd(i, j - 1, k), nd(i, j, k - 1), nd(i, j, k)]


def shared_sweeps(run):
    """S_b of every block: the sum of dV over the block's 101/201 records, MESH/mesh.tec -> OUTPUT/field.tec"""
    old = list(read_tec(os.path.join(run, "MESH", "mesh.tec")).values())
    new = list(read_tec(os.path.join(run, "OUTPUT", "field.tec")).values())
    S = [0.0] * len(old)
    nrec = 0
    for line in open(os.path.join(run, "INPUT", "bc.txt")):
        t = line.split()
        if len(t) == 6 and all(x.lstrip("-").isdigit() for x in t) and int(t[5]) in (101, 201):
            b, i, j, k, f = (int(x) for x in t[:5])
            xo, xn = cell_nodes(nodes(old[b - 1]), i, j, k), cell_nodes(nodes(new[b - 1]), i, j, k)
            if xo != xn:
                S[b - 1] += swept(xo, xn, f)
            nrec += 1
    return S, nrec


def deck(run):
    ic = list(read_tec(os.path.join(run, "INPUT", "ic.tec")).values())
    Tb = []
    for z in ic:
        T = z["T"]
        Tb.append(T[0])
        check("deck", min(T) == max(T) == float(int(T[0])), "block %d: T %s K in its %d cells (uniform, integer)"
              % (len(Tb), "%.1f" % T[0] if min(T) == max(T) else "%.1f..%.1f" % (min(T), max(T)), len(T)))
    hv = {}
    for line in open(os.path.join(run, "INPUT", "virgin.dat")):
        t = line.split()
        if len(t) == 8 and re.match(r"^[0-9.]+$", t[0]):
            hv[float(t[0])] = float(t[2])
    eps, rho = {}, {}
    for line in open(os.path.join(run, "INPUT", "pyrolysis.dat")):
        m = re.match(r"^\s*(epsI|rhoI)\[(\d+)\]\s+(\S+)", line)
        if m:
            (eps if m.group(1) == "epsI" else rho)[m.group(2)] = float(m.group(3))
    rho_v = sum(eps[i] * rho[i] for i in eps)
    ok = len(Tb) == 2 and all(T in hv for T in Tb) and Tb[0] != Tb[1]
    check("deck", ok, "h_v(%s) = %s J/kg; rho_v = %.6g kg/m3" % (
        ", ".join("%.0f" % T for T in Tb), ", ".join("%.9e" % hv.get(T, float("nan")) for T in Tb), rho_v))
    return Tb, hv, rho_v


def closure(run):
    rows = [[float(v) for v in l.split()] for l in open(os.path.join(run, "OUTPUT", "energy-budget.txt"))
            if l.strip() and not l.startswith("#")]
    if len(rows) < 2 or len(rows[0]) != 11:
        return None, None, len(rows)
    bal = [r[1] + r[8] + r[3] - r[6] for r in rows]        # E_tot + E_abl + Q_out - Q_src
    return bal[1] - bal[0], rows[0][1], len(rows)


def main():
    args = sys.argv[1:]
    base = None
    if "--base" in args:
        n = args.index("--base")
        base = args[n + 1]
        del args[n:n + 2]
    halo, own, own_rc = args[0], args[1], int(args[2])

    Tb, hv, rho_v = deck(halo)
    if bad:
        print("RESULT FAIL: deck (not the deck make_jump.py builds)")
        return 1
    log = open(os.path.join(halo, "run.log")).read()
    R, E0, nrow = closure(halo)
    check("halo", "[ERROR]" not in log and R is not None,
          "the run ended without an ERROR line, %d budget rows (the pair audit was silent)" % nrow)
    if R is None:
        return 1
    S, nrec = shared_sweeps(halo)
    LE = rho_v * (hv[Tb[0]] * S[0] + hv[Tb[1]] * S[1])
    print("           S_1 %+.9e  S_2 %+.9e m3 over %d shared-face records; L_E = %+.6e J; E_tot(0) = %.9e J"
          % (S[0], S[1], nrec, LE, E0))
    check("closure", abs(R) <= TOL_BAL * abs(E0), "step 1: E_tot + E_abl + Q_out - Q_src - E_tot(0) = %+.3e J, "
          "%.2e of |E_tot(0)| (<= %.0e)" % (R, abs(R) / abs(E0), TOL_BAL))

    olog = open(os.path.join(own, "run.log")).read()
    m = re.search(r"remap conservation across the shared faces \(101, 201\): the energy carried", olog)
    g = re.search(r"sum over every connection record of q_f dV =\s*(\S+), tolerance\s*(\S+)", olog)
    check("own", own_rc == 1 and m is not None and g is not None,
          "remap-no-reconstruction: exit %d (1 expected), the pair audit's energy message %s"
          % (own_rc, "found" if m and g else "MISSING"))
    tol_audit = 0.0
    if g:
        gv, tol_audit = float(g.group(1)), float(g.group(2))
        rel = abs(gv - LE) / abs(LE)
        check("own", rel <= TOL_PRINT, "the audit's sum %+.4e J against L_E %+.6e J: %.2e relative (<= %.0e)"
              % (gv, LE, rel, TOL_PRINT))
    floor = max(tol_audit, TOL_BAL * abs(E0))
    check("red", abs(LE) >= RED_MARGIN * floor, "|L_E| %.3e J = %.3g x the larger floor %.3e J (>= %.0f)"
          % (abs(LE), abs(LE) / floor if floor > 0 else float("inf"), floor, RED_MARGIN))

    if base:
        Rb, Eb, nb = closure(base)
        if Rb is None:
            check("base", False, "%s: %d budget rows" % (base, nb))
        else:
            Sb, _ = shared_sweeps(base)
            Lb = rho_v * (hv[Tb[0]] * Sb[0] + hv[Tb[1]] * Sb[1])
            check("base", abs(Rb - Lb) <= 2 * TOL_BAL * abs(Eb),
                  "the base binary: step-1 closure residual %+.6e J against its own L_E %+.6e J: |diff| %.2e J (<= %.2e)"
                  % (Rb, Lb, abs(Rb - Lb), 2 * TOL_BAL * abs(Eb)))
            check("base", abs(Rb) >= RED_MARGIN * TOL_BAL * abs(Eb),
                  "the base binary's leak %.3e J = %.3g x its closure floor (>= %.0f)"
                  % (abs(Rb), abs(Rb) / (TOL_BAL * abs(Eb)) if TOL_BAL > 0 else float("inf"), RED_MARGIN))

    print("RESULT %s" % ("PASS" if not bad else "FAIL: " + ", ".join(sorted(set(bad)))))
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
