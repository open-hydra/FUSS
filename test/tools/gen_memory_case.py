#!/usr/bin/env python3
"""gen_memory_case.py VARIANT NI NJ NK OUT_DIR  -- one-block synthetic FUSS case for memory measurements
(test/run_memory_gate.sh).

VARIANT: legacy (static T only, adiabatic 301 walls), moving (legacy + prescribed motion,
taper-to-boundary, as test/moving-mesh/conservation), type2 (type-2 pyrolysis with the
Darcy closure on the TACOT tables of test/pyrolysis/darcy/tensor_linear_2d, uniform
300 K and 101325 Pa, 303 walls at the same pressure: the pressure solve converges in
one sweep). NK = 1: a 2-D slab (faces 5, 6 null, as ATLAS writes them).
The case stops on iter-threshold = 4 and writes a solution every 2 iterations.
Split it afterwards with test/tools/split_blocks.py."""
import math, os, shutil, sys

WT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CONS = WT + "/test/moving-mesh/conservation"
TL = WT + "/test/pyrolysis/darcy/tensor_linear_2d"

variant, ni, nj, nk, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
os.makedirs(out + "/INPUT", exist_ok=True)
L = 0.6; H = 0.6 * nj / ni; W = 0.01 if nk == 1 else 0.6 * nk / ni
dx, dy, dz = L / ni, H / nj, W / nk
z0 = -W / 2 if nk == 1 else 0.0

with open(out + "/INPUT/ic.tec", "w") as f:
    f.write(' VARIABLES ="x" "y" "z" T matID\n')
    f.write(' ZONE  T = B1-SP, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-5]=CELLCENTERED), '
            'SOLUTIONTIME=0.000000000000000E+000, STRANDID = 0\n' % (ni + 1, nj + 1, nk + 1))
    for d in range(3):
        vals = []
        for k in range(nk + 1):
            for j in range(nj + 1):
                for i in range(ni + 1):
                    vals.append((i * dx, j * dy, z0 + k * dz)[d])
        f.write("\n".join(" %.15E" % v for v in vals) + "\n")
    T = []
    for k in range(nk):
        for j in range(nj):
            for i in range(ni):
                if variant == "type2":
                    T.append(300.0)
                else:
                    T.append(300.0 + 100.0 * math.sin(math.pi * (i + 0.5) / ni) * math.sin(math.pi * (j + 0.5) / nj))
    f.write("\n".join(" %.15E" % v for v in T) + "\n")
    f.write("\n".join([" 1.000000000000000E+00"] * (ni * nj * nk)) + "\n")

wall = "301" if variant != "type2" else "303"
wline = "    0.000000E+00," if variant != "type2" else \
        "     0.000000E+00,  0.000000E+00,  3.000000E+02, 1.013250000000000E+05,"
with open(out + "/INPUT/bc.txt", "w") as f:
    rec = []
    def face(fc, cells, t):
        for (i, j, k) in cells:
            rec.append("%8d%8d%8d%8d%8d%8d" % (1, i, j, k, fc, t))
            if t != 0:
                rec.append(wline)
    face(1, [(1, j, k) for k in range(1, nk + 1) for j in range(1, nj + 1)], int(wall))
    face(2, [(ni, j, k) for k in range(1, nk + 1) for j in range(1, nj + 1)], int(wall))
    face(3, [(i, 1, k) for k in range(1, nk + 1) for i in range(1, ni + 1)], int(wall))
    face(4, [(i, nj, k) for k in range(1, nk + 1) for i in range(1, ni + 1)], int(wall))
    t56 = 0 if nk == 1 else int(wall)
    face(5, [(i, j, 1) for j in range(1, nj + 1) for i in range(1, ni + 1)], t56)
    face(6, [(i, j, nk) for j in range(1, nj + 1) for i in range(1, ni + 1)], t56)
    f.write("\n".join(rec) + "\n")

if variant == "type2":
    for fn in ("phase.txt", "properties.dat", "pyrolysis.dat", "virgin.dat", "char.dat", "gas.dat"):
        shutil.copy(TL + "/INPUT/" + fn, out + "/INPUT/" + fn)
else:
    for fn in ("phase.txt", "properties.dat"):
        shutil.copy(CONS + "/INPUT/" + fn, out + "/INPUT/" + fn)
shutil.copy(CONS + "/FUSS.sh", out + "/FUSS.sh")

ini = ["; synthetic memory-measurement case (gen_memory_case.py %s %d %d %d)" % (variant, ni, nj, nk), "",
       "[FUSS-Parameters]", "newrun = true", "res-threshold = 1e-30", "iter-threshold = 4", "",
       "[FUSS-Numerics]", "time-scheme = RK3", "vnn = 0.5", "time-accurate = true",
       "integration-variables = cons", ""]
if variant == "moving":
    ini += ["[FUSS-MeshMotion]", "law = prescribed", "taper-to-boundary = true", "amp = 2.0e-3 1.6e-3 0.0",
            "kx  = 31.0 13.0 0.0", "ky  = 17.0 23.0 0.0", "kz  = 0.0  0.0  0.0", "omega = 0.02",
            "gcl-tolerance = 1.0e-10", ""]
if variant == "type2":
    ini += ["[FUSS-Pyrolysis]", "gas-closure = type2", "",
            "[FUSS-Darcy]", "solver = pseudo", "tol = 1e-13", "max-iter = 1000000", "p-init = 101325.0",
            "p-wall = 101325.0", "quasi-steady = true", "pi-source = 0", "pseudo-vnn = 0.25", ""]
ini += ["[FUSS-IO]", "sol-diter     = 2", "sol-overwrite = true", "sol-format    = tecplot ascii",
        "ini-diter     = 100000", ""]
open(out + "/input.ini", "w").write("\n".join(ini) + "\n")
print("wrote", out, "cells", ni * nj * nk)
