#!/usr/bin/env python3
"""
The gate remap_wall_outside: the value the conduction remap carries through a swept wall the table cannot evaluate.

    python3 verify.py RUN

RUN: the deck generate.py writes, after its run. Nothing but the remap can change the uniform 1000 K field (the
cells at the wall conduct no heat, the other faces are symmetry), and a remap whose wall face carries the cell's own
temperature keeps it uniform: max over the cells of |T - 1000| <= TOL.

TOL is an a-priori budget of the roundings and of the geometry, not a measurement. One step moves a cell's
enthalpy h V by at most the discrete GCL residual of the step, |V_old + sum dV - V_new| <= gcl_rel max(V_old, V_new),
which the run checks against gcl-tolerance (Mod_Metrics: a larger residual stops it), plus the roundings of the
remap's sum and of the inversion, and the three stages of RK3 on the conducting cells: 32 eps a step, as in
../linear_deform/verify.py. The enthalpy is 3611000 T (generate.py's table), so a relative change of h is the same
relative change of T. Neither operator amplifies an existing deviation: the remap of a translation is the van
Leer MUSCL scheme of Courant number r < 1, which keeps every face value between neighbouring cell values, and the
conduction is explicit at vnn = 0.25 with SSP RK3, a convex combination of monotone Euler steps. So
TOL = 1.25 steps (gcl-tolerance + 32 eps) 1000 K, the 1.25 covering max(V_old, V_new) / V_new <= 1 / (1 - r) for
r <= 0.2 (a translation keeps every volume to round-off). With 20 steps and gcl-tolerance 1e-10: 2.5e-6 K. A face
that carried the table's end or T_w moves the wall cells by about 100 K in the first step.

Prints "  deviation <max abs(T - 1000) [K]> <TOL> <steps>" and "  Result: PASS" or "  Result: FAIL".
"""
import os
import re
import sys

T0 = 1000.0
EPS = 2.220446049250313e-16


def read_field(path):
    """The one zone of a Tecplot BLOCK file: (I, J, K, {name: [values]}), nodes then cells, i fastest."""
    txt = open(path).read()
    names = txt.split("\n", 1)[0].split("=", 1)[1].replace('"', " ").split()
    head, body = re.split(r"\n\s*ZONE", txt)[1].split("\n", 1)
    I, J, K = (int(v) for v in re.search(r"I=(\d+), J=(\d+), K=(\d+)", head).groups())
    vals = [float(v) for v in re.split(r"(?im)^\s*DATASETAUXDATA", body)[0].split()]
    nn, nc = I * J * K, (I - 1) * (J - 1) * max(K - 1, 1)
    out, off = {}, 0
    for n, nm in enumerate(names):
        size = nn if n < 3 else nc
        out[nm] = vals[off:off + size]
        off += size
    return I, J, K, out


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    run = sys.argv[1]
    I, J, K, z = read_field(os.path.join(run, "OUTPUT", "field.tec"))
    nc = (I - 1) * (J - 1)
    T = z["T"][:nc]
    # NaN-safe: a NaN cell makes the deviation NaN, and "not (dev <= TOL)" fails it
    dev = 0.0
    for t in T:
        d = abs(t - T0)
        if not (d <= dev):
            dev = d
    steps = None
    for line in open(os.path.join(run, "run.log")):
        m = re.match(r"^\s*Iterations\s+(\d+)\s*$", line)
        if m:
            steps = int(m.group(1))
    gcl = None
    for line in open(os.path.join(run, "input.ini")):
        m = re.match(r"^\s*gcl-tolerance\s*=\s*(\S+)", line)
        if m:
            gcl = float(m.group(1))
    if steps is None or gcl is None:
        print("  the run's steps (%s) or the deck's gcl-tolerance (%s) not found" % (steps, gcl))
        print("  Result: FAIL")
        return 1
    tol = 1.25 * steps * (gcl + 32.0 * EPS) * T0
    print("  deviation %.4e %.4e %d" % (dev, tol, steps))
    ok = dev <= tol
    print("  Result: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
