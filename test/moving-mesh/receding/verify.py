#!/usr/bin/env python3
"""
Receding-surface conduction on a translating mesh.

WHAT IS MEASURED, AND WHY IT IS PREDICTED RATHER THAN OBSERVED
--------------------------------------------------------------
Under rigid translation at v every cell keeps its volume, and the two faces
normal to v sweep -A*v*dt and +A*v*dt, a fraction C = v dt / dx of the cell.
The ALE remap carries through such a face the donor's van Leer
reconstruction integrated over the swept slab: for a mode T_i - T_b = lam^i
of the mesh-frame recurrence the remap multiplies it by

    g_R = 1 + C (1 - 1/lam) (lam - (1 - C)/2 phi(lam) (lam - 1)),
    phi(lam) = 2 lam / (1 + lam)            (van Leer's slope factor)

and the RK3 conduction step by g_D = 1 + z + z^2/2 + z^3/6 with
z = (alpha dt / dx^2) (lam - 2 + 1/lam). The steady state is the decaying root
of g_R g_D = 1, and the DISCRETE decay length is d_num = -dx / ln(lam): known
before any run, no fitted constant (generate.decay_root; the first-order donor-cell
remap, phi = 0 without the RK coupling, gives Pe/ln(1+Pe)). d_num/d - 1
is O(dx^2): the remap is second order, and so is this case.

Three checks are reported because they fail for different reasons:

  * DECAY LENGTH, fitted over 1 <= xi/d <= 5. This isolates the interior
    scheme: the boundary closures change the AMPLITUDE of the exponential, not
    its rate. The tolerance on each grid is a quarter of the scheme's own
    decay-length error, 0.25 (d_num/d - 1): it tells the root from the
    continuum d and from the donor cell's root (5.6 % off at N080); the
    table below prints each grid's difference beside its tolerance.
  * CONVERGENCE of max|T - T_exact| over the grids run, by the convergence
    rule of ../../pyrolysis/tools/conv_rule.py: the error
    falls on every rung and the order on the finest pair lies in
    [0.8 p, 1.2 p] for p = 2. FUSS_GATE_SELFTEST=1 empties the band.
  * POINTWISE ERROR against the analytic profile. It mixes the interior order
    with both boundary closures (the walls' own temperature crosses the wall
    faces), so its predicted size is approximate: perturbing the
    exponential by eps = d_num/d - 1 gives max|T - T_exact| ~= (Tw - Tinf) *
    eps / e; the budget is 1.5 times that.

The exact solution is compared as a CELL AVERAGE, not a centre point value
(the difference is O(dx^2), the order measured here).
"""

import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "pyrolysis", "tools"))
from generate import (ALPHA, DECAY, GRIDS, LX, TINF, TW, VEL,   # noqa: E402
                      decay_root, t_exact_cell_average)
import conv_rule as cr                                                    # noqa: E402

# Acceptance thresholds.
ORDER_P = 2                       # the remap's and the conduction's order in dx (dt = O(dx^2) at fixed vnn)
DECAY_REL_FRAC = 0.25             # decay tolerance = this fraction of the scheme's own d_num/d - 1
POINTWISE_SLACK = 1.5             # budget = SLACK * the perturbation estimate

FIT_LO, FIT_HI = 1.0, 5.0         # fit window in units of the decay length


def read_tec(path):
    """Structured Tecplot BLOCK reader -> (names, dims, {name: [values]})."""
    with open(path) as fh:
        lines = fh.read().split("\n")

    names = [t.strip('"') for t in lines[0].split("=", 1)[-1].split() if t.strip('"')]  # VARIABLES names, quoted (ORION <= v1.6) or bare (ORION >= v1.7.0 writes `VARIABLES = x y z T ...`)
    m = re.search(r"I=(\d+),\s*J=(\d+),\s*K=(\d+)", lines[1])
    if not m:
        raise RuntimeError("could not parse zone dimensions in %s" % path)
    ni, nj, nk = (int(x) for x in m.groups())

    vals = []
    for line in lines[2:]:
        s = line.strip()
        if not s:
            continue
        try:
            vals.append(float(s))
        except ValueError:
            pass

    n_nodal = ni * nj * nk
    n_cell = (ni - 1) * (nj - 1) * max(nk - 1, 1)

    out, off = {}, 0
    for name in names:
        n = n_nodal if name in ("x", "y", "z") else n_cell
        out[name] = vals[off:off + n]
        off += n
    return names, (ni, nj, nk), out


def fit_decay(xi_c, temp):
    """Least-squares slope of ln(T - T_base) against xi over the fit window.

    T_base is the analytic asymptote of the FINITE-domain solution, not Tinf:
    the far Dirichlet condition pulls the profile down by
    (Tw-Tinf) exp(-L/d) / (1 - exp(-L/d)), and leaving that in would bias the
    fitted rate.
    """
    e_l = math.exp(-LX / DECAY)
    t_base = TINF - (TW - TINF) * e_l / (1.0 - e_l)

    xs, ys = [], []
    for x, t in zip(xi_c, temp):
        if not (FIT_LO * DECAY <= x <= FIT_HI * DECAY):
            continue
        d = t - t_base
        if d <= 0.0:
            continue
        xs.append(x)
        ys.append(math.log(d))

    if len(xs) < 4:
        raise RuntimeError("too few points in the decay fit window")

    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    slope = num / den
    return -1.0 / slope, n


def analyse(nx):
    case = os.path.join(HERE, "N%03d" % nx)
    path = os.path.join(case, "OUTPUT", "field.tec")
    _, (ni, nj, nk), data = read_tec(path)

    xs = data["x"][:ni]                       # first i-line of nodes
    temp_all = data["T"]
    # The solution is 1-D; take the first j row (j=0) of the first k plane.
    temp = temp_all[:nx]

    # Mesh-frame coordinate: the whole mesh translated rigidly, so subtracting
    # the first node recovers xi exactly, whatever time the run ended at.
    x0 = xs[0]
    xi_n = [x - x0 for x in xs]
    xi_c = [0.5 * (xi_n[i] + xi_n[i + 1]) for i in range(nx)]

    exact = [t_exact_cell_average(xi_n[i], xi_n[i + 1]) for i in range(nx)]
    err = [t - e for t, e in zip(temp, exact)]

    linf = max(abs(e) for e in err)
    l2 = math.sqrt(sum(e * e for e in err) / nx)

    d_num, n_fit = fit_decay(xi_c, temp)

    dx = LX / nx
    pe = VEL * dx / ALPHA
    d_pred = decay_root(nx)

    return dict(nx=nx, dx=dx, pe=pe, linf=linf, l2=l2,
                d_num=d_num, d_pred=d_pred, n_fit=n_fit,
                xi_max=xi_c[max(range(nx), key=lambda i: abs(err[i]))])


def main():
    print()
    print("=" * 74)
    print(" RECEDING-SURFACE CONDUCTION ON A TRANSLATING MESH")
    print("=" * 74)
    print("  alpha            %.6e m2/s" % ALPHA)
    print("  recession rate   %.6e m/s" % VEL)
    print("  decay length d   %.6g m   (slab is %g d thick)" % (DECAY, LX / DECAY))
    print("  surface / far    %.2f / %.2f K" % (TW, TINF))
    print()

    res = []
    for nx in GRIDS:
        try:
            res.append(analyse(nx))
        except FileNotFoundError:
            print("  ERROR: N%03d has not been run (no OUTPUT/field.tec)" % nx)
            return 1

    print("  DISCRETE DECAY LENGTH  -- isolates the interior scheme")
    print("  %-6s %-9s %-13s %-13s %-13s %s"
          % ("N", "Pe", "d_measured", "d_predicted", "rel.diff", "tol"))
    decay_ok = True
    for r in res:
        rel = abs(r["d_num"] - r["d_pred"]) / r["d_pred"]
        tol = DECAY_REL_FRAC * (r["d_pred"] / DECAY - 1.0)
        if cr.selftest():
            tol = -1.0
        flag = "" if rel <= tol else "   <-- OFF"
        if rel > tol:
            decay_ok = False
        print("  %-6d %-9.5f %-13.6e %-13.6e %-13.2e %.2e%s"
              % (r["nx"], r["pe"], r["d_num"], r["d_pred"], rel, tol, flag))
    print("  prediction: the decaying root of g_R g_D = 1 (van Leer remap, RK3")
    print("  conduction) -- no fitted constant anywhere in it.")
    print()

    print("  POINTWISE ERROR vs the analytic profile (cell averages)")
    print("  %-6s %-12s %-12s %-8s %-12s %-10s %s"
          % ("N", "max|dT| K", "L2 K", "order", "budget K", "meas/pred", "at xi/d"))
    budget_ok = True
    for i, r in enumerate(res):
        eps = r["d_pred"] / DECAY - 1.0
        budget = POINTWISE_SLACK * (TW - TINF) * eps / math.e
        if i == 0:
            order_s = "  --  "
        else:
            order_s = "%6.3f" % cr.order(res[i - 1]["linf"], r["linf"], res[i - 1]["nx"], r["nx"])
        within = "" if r["linf"] <= budget else "   <-- OVER"
        if r["linf"] > budget:
            budget_ok = False
        print("  %-6d %-12.4f %-12.4f %-8s %-12.4f %-10.3f %.2f%s"
              % (r["nx"], r["linf"], r["l2"], order_s, budget,
                 r["linf"] / (budget / POINTWISE_SLACK),
                 r["xi_max"] / DECAY, within))
    print("  budget = %.1f x (Tw-Tinf) * (d_num/d - 1) / e, the leading" % POINTWISE_SLACK)
    print("  perturbation of the exponential by the discrete decay length.")
    print("  meas/pred is against the UNSLACKED estimate.")
    print()

    order_ok, order_text = cr.check("(order) max|dT| [K]", [r["linf"] for r in res], [r["nx"] for r in res], ORDER_P)
    print("  " + order_text)
    print()

    ok = True
    if not decay_ok:
        print("  FAIL: the discrete decay length does not match the predicted root")
        print("        on every grid. The interior ALE/conduction balance is wrong.")
        ok = False
    else:
        print("  PASS: discrete decay length matches the predicted root on every grid")

    if not order_ok:
        print("  FAIL: the convergence rule (falls on every rung, order on the finest")
        print("        pair in [%.1f, %.1f]) is not met. Second order is EXPECTED here"
              % (cr.BAND_LO * ORDER_P, cr.BAND_HI * ORDER_P))
        print("        (the van Leer reconstruction); an order near 1 is the donor cell's.")
        ok = False
    else:
        print("  PASS: the convergence rule holds (second order)")

    if not budget_ok:
        print("  FAIL: pointwise error exceeds the predicted budget")
        ok = False
    else:
        print("  PASS: pointwise error within the predicted budget on every grid")

    print()
    print("  Result: %s" % ("PASS" if ok else "FAIL"))
    print()
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
