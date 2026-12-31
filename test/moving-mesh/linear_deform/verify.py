#!/usr/bin/env python3
"""
The gate linear_deform: the remap's linear exactness on a mesh deforming in space and time.

    python3 verify.py RUN

RUN: the deck generate.py writes, after its run. The steady profile T = 1000 - 7000 x stays the solution whatever
the mesh does, and a remap that reconstructs the donor's slope in the volume coordinate and integrates it over the
swept slab carries a linear field exactly, so the last field must hold it at round-off: max over the cells of
|T - (1000 - 7000 x_c)|, x_c the centroid of the cell from the field's nodes, <= TOL = 1e-8 K.

TOL is an a-priori budget of the roundings, not a measurement: 491 steps (the deck has one cell in y and in z, so the
solver takes the line as a 1-D mesh, dt = vnn dx^2 / alpha) x 32 eps a step (the remap's two products and the three
stages of RK3 on a field of 1000 K) x 1000 K = 3.5e-9 K, rounded up. A remap that carries each
donor's mean through its faces leaves an error of the deformation's own size (of order 1 K here).

Prints "  <N> <max abs(T - linear) [K]> <TOL>", the steps of the run, then "Result: PASS" or "Result: FAIL".
FUSS_GATE_SELFTEST=1 sets TOL to 0 (the proven-red hook).
"""
import os
import re
import sys

T1, T2, LX = 1000.0, 300.0, 0.1
TOL = 1.0e-8
if os.environ.get("FUSS_GATE_SELFTEST", "0") == "1":
    TOL = 0.0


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


def centroid_x(x, y, I, i, j):
    """x of the centroid of cell (i, j) in the plane k = 0 (the polygon's area centroid; nodes i fastest)."""
    p = [(x[jj * I + ii], y[jj * I + ii]) for ii, jj in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))]
    a = cx = 0.0
    for n in range(4):
        (x0, y0), (x1, y1) = p[n], p[(n + 1) % 4]
        c = x0 * y1 - x1 * y0
        a += c
        cx += (x0 + x1) * c
    return cx / (3.0 * a)


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    run = sys.argv[1]
    I, J, K, z = read_field(os.path.join(run, "OUTPUT", "field.tec"))
    nx, ny = I - 1, J - 1
    err = 0.0
    for j in range(ny):
        for i in range(nx):
            xc = centroid_x(z["x"], z["y"], I, i, j)
            lin = T1 + (T2 - T1) * xc / LX
            err = max(err, abs(z["T"][j * nx + i] - lin))
    steps = None
    for line in open(os.path.join(run, "run.log")):
        m = re.match(r"^\s*Iterations\s+(\d+)\s*$", line)
        if m:
            steps = int(m.group(1))
    print("  %-4s %-28s %s" % ("N", "max abs(T - linear) [K]", "TOL"))
    print("  %-4d %-28.4e %.1e" % (nx, err, TOL))
    print("  steps: %s" % steps)
    ok = err <= TOL
    print("  Result: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
