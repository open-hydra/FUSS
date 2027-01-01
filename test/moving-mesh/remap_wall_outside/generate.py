#!/usr/bin/env python3
"""
Generate the deck of the gate remap_wall_outside (no committed deck: the gate writes it into its work folder).

    python3 generate.py DIR [T_W]

A line of 20 x 2 cells (x in [0, 0.05] m, two cells of 0.0025 m in y, one of 0.01 m in z), the whole field at
1000 K, moving as one body along -x at 5 mm/s (law translation), so every face sweeps. Face 1 (x = 0) is a 302 wall at
T_W = 2000 K, the last row of the properties table (rows 1 .. 2000 K): the table cannot evaluate it (co_H reads the
rows int(T) and int(T) + 1), and the face sweeps a slab into its cell at every step. Faces 2, 3, 4 are symmetry
(300), faces 5, 6 null. Two materials with the same Cp, Density and Energy columns (the steel of ../freestream, Energy
= 3611000 T exactly): the two columns of cells at the wall (i = 1, 2) are "still", Conductivity 0, the rest is "mat",
52 W/m/K, which sets the time step. A material of Conductivity 0 conducts no heat (Load_Table), the wall's flux is
k of its cell times the gradient (Wall_Conduction), so the 302 wall cannot change the field: only the remap can. 20
steps, one field file at the end.

The remap carries, through the wall face, the cell's own temperature (the table has no state at T_W): the field
stays uniform to round-off, the gate's verify.py holds max |T - 1000| to its budget. A face that carried the
table's end, or T_W itself, moves the wall cells by about r (T_W - 1000) = 100 K in the first step (r about 0.11,
the fraction of the cell the wall face sweeps).

T_W given: the wall at that temperature (the gate's proven-red hook puts it inside the table, 1999.5 K).

Writers copied from ../linear_deform/generate.py; the material from ../freestream's properties.dat.
"""
import os
import shutil
import stat
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DONOR = os.path.abspath(os.path.join(HERE, "..", "freestream"))

NX, NY = 20, 2
LX = 0.05                                 # line length         [m]
HY = 0.005                                # two cells in y      [m]
WZ = 0.01                                 # one cell in z       [m]
T0 = 1000.0                               # the field           [K]
TW_DEFAULT = 2000.0                       # the wall: the table's last row [K]
NSTILL = 2                                # columns of "still" cells at the wall
VEL = -0.005                              # the translation     [m/s]
STEPS = 20
VNN = 0.25


def fmt(v):
    return " %.15E" % v


def write_ic(path, zone_name, with_vars):
    ni, nj, nk = NX + 1, NY + 1, 2
    xs = [LX * i / NX for i in range(ni)]
    ys = [HY * j / NY for j in range(nj)]
    zs = [0.0, WZ]

    lines = []
    if with_vars:
        lines.append(' VARIABLES ="x" "y" "z" T matID')
        varloc = "VARLOCATION=([1-3]=NODAL,[4-5]=CELLCENTERED)"
    else:
        lines.append(' VARIABLES ="x" "y" "z"')
        varloc = "VARLOCATION=([1-3]=NODAL)"
    lines.append(
        " ZONE  T = %s, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, %s,"
        " SOLUTIONTIME=0.000000000000000E+000, STRANDID = 0"
        % (zone_name, ni, nj, nk, varloc)
    )
    for axis in range(3):
        for k in range(nk):
            for j in range(nj):
                for i in range(ni):
                    lines.append(fmt((xs[i], ys[j], zs[k])[axis]))
    if with_vars:
        for _ in range(NY * NX):
            lines.append(fmt(T0))
        for _j in range(NY):
            for i in range(NX):
                lines.append(fmt(2.0 if i < NSTILL else 1.0))
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def write_bc(path, tw):
    """Face 1 (x = 0) 302 at tw, faces 2, 3, 4 symmetry (300), faces 5, 6 null; face order 1..6, the record count
    2 nj nk + 2 ni nk + 2 ni nj of Allocate_BC."""
    nk = 1
    out = []

    def rec(i, j, k, f, typ, val=None):
        out.append("%8d%8d%8d%8d%8d%8d" % (1, i, j, k, f, typ))
        if val is not None:
            out.append("    %13.6E," % val)

    for j in range(1, NY + 1):
        for k in range(1, nk + 1):
            rec(1, j, k, 1, 302, tw)
    for j in range(1, NY + 1):
        for k in range(1, nk + 1):
            rec(NX, j, k, 2, 300)
    for i in range(1, NX + 1):
        for k in range(1, nk + 1):
            rec(i, 1, k, 3, 300)
    for i in range(1, NX + 1):
        for k in range(1, nk + 1):
            rec(i, NY, k, 4, 300)
    for j in range(1, NY + 1):
        for i in range(1, NX + 1):
            rec(i, j, 1, 5, 0)
    for j in range(1, NY + 1):
        for i in range(1, NX + 1):
            rec(i, j, 1, 6, 0)
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def write_materials(inp):
    """phase.txt with the two materials; properties.dat: ../freestream's zone "mat", then the same rows as "still"
    with Conductivity 0."""
    with open(os.path.join(DONOR, "INPUT", "phase.txt")) as fh:
        phase = fh.read().rstrip("\n").split("\n")
    with open(os.path.join(inp, "phase.txt"), "w") as fh:
        fh.write("\n".join(phase + ["still 1"]) + "\n")
    with open(os.path.join(DONOR, "INPUT", "properties.dat")) as fh:
        rows = fh.read().rstrip("\n").split("\n")
    head, zone, data = rows[:2], rows[2:4], rows[4:]
    still = []
    for line in data:
        tok = line.split()
        tok[3] = "0.000000"
        still.append(" ".join(tok))
    out = head + zone + data + [zone[0].replace('"mat"', '"still"'), zone[1]] + still
    with open(os.path.join(inp, "properties.dat"), "w") as fh:
        fh.write("\n".join(out) + "\n")


INI = """\
; =============================================================================
;  The conduction remap at a wall outside the properties table
;
;  Generated by test/moving-mesh/remap_wall_outside/generate.py -- edit that, not this.
;
;  A uniform field translating along -x; the 302 wall at {tw!r} K on the face
;  that sweeps; the cells at the wall conduct no heat.
; =============================================================================

[FUSS-Parameters]
newrun = true
res-threshold = 1e-30
time-threshold = 1e30
iter-threshold = {steps}

[FUSS-Numerics]
time-scheme = RK3
vnn = {vnn}
time-accurate = true
integration-variables = cons

[FUSS-MeshMotion]
law = translation
vel = {vel!r} 0.0 0.0
gcl-tolerance = 1.0e-10

[FUSS-IO]
sol-diter     = 100000000
sol-overwrite = true
sol-format    = tecplot ascii
ini-diter     = 100000000
"""


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit("usage: generate.py DIR [T_W]")
    case = os.path.abspath(sys.argv[1])
    tw = float(sys.argv[2]) if len(sys.argv) == 3 else TW_DEFAULT
    for d in ("INPUT", "MESH", "OUTPUT"):
        os.makedirs(os.path.join(case, d), exist_ok=True)
    write_ic(os.path.join(case, "INPUT", "ic.tec"), "B1-SP", True)
    write_ic(os.path.join(case, "MESH", "mesh.tec"), "Block1", False)
    write_bc(os.path.join(case, "INPUT", "bc.txt"), tw)
    write_materials(os.path.join(case, "INPUT"))
    with open(os.path.join(case, "input.ini"), "w") as fh:
        fh.write(INI.format(tw=tw, steps=STEPS, vnn=VNN, vel=VEL))
    with open(os.path.join(DONOR, "FUSS.sh")) as fh:
        sh = fh.read().replace("MASTERDIR=../../..", "MASTERDIR=../../../..")
    dst = os.path.join(case, "FUSS.sh")
    with open(dst, "w") as fh:
        fh.write(sh)
    os.chmod(dst, os.stat(dst).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    print("remap_wall_outside: %d x %d cells, T0 %r K, T_w %r K, vel %r m/s, %d steps" % (NX, NY, T0, tw, VEL, STEPS))


if __name__ == "__main__":
    main()
