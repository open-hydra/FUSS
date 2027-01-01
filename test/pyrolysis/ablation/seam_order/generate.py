#!/usr/bin/env python3
"""
Generate one level of the series seam_order (no committed deck: the gate writes the levels into its work folder).

    python3 generate.py DIR 16                   # the coarsest level: stops at the first step at or past T_END
    python3 generate.py DIR N --judge-at T16     # N = 32, 64: stops at T16 (N16's end time), one numbered field before
    either of them with --gas-frozen last: the frozen-gas leg's parameter set (below)

The order of the pyrolysis remap across a face two blocks share while that face sweeps a volume. Two blocks side by
side in i, each N x N x 1 cells, block 1 at (xi, eta) in [0, W] x [0, H], block 2 at [W, 2W] x [0, H], W = H = 0.01 m,
mapped to x = xi + a sin(pi eta / H), y = eta, a = 0.2 H: every grid line along j is the same curve, the seam xi = W
included. Faces: the ablating wall 306 on face 4 (j high) of both blocks at the TEST ONLY sdot-override (a constant
recession, law nodeshift), an adiabatic 301 on face 3, a symmetry 300 on block 1's face 1 and block 2's face 2, the
seam a 101 pair (block 1's face 2 with block 2's face 1), the k faces null (2-D plane, one cell in k).

Why the seam sweeps: nodeshift moves every node of a j line by the surface displacement scaled by s/L along one
straight vector (from the surface node toward its neighbour on the line), and the lines are curved, so the seam's
nodes leave the seam curve: a real swept volume at every N, of the same length at every N (at the recession of 5 % of
H: 1.76e-4 m, 0.28, 0.57 and 1.14 cells of N16, N32, N64, measured on the last field of each level).

Material: TACOT under the type-2 closure, the tables of ../periodic_receding/INPUT with the kinetics frozen (A = 0 for
every reaction, as ../receding_front: chi stays 0, the reactive masses are carried), the optics zeroed (emissivity 0,
absorptivity 1, as ../receding_front) and every component of K_v and K_c times K_FACTOR. At TACOT's own permeability the
Darcy iteration's sweeps a step grow with N^2 and N64 does not complete its steps within the gate's time limit; at
K_FACTOR = 3e-4 they average 132, 132 and 124 a step at N16, N32, N64 (measured on this deck). The 306 environment
brings no heat (no convection, no radiation) at p_w = p-init: with the adiabatic 301 the two j walls take no heat.
[FUSS-Darcy] as ../periodic_receding.

Initial field: T(x, y) = 600 + 150 sin(pi x / (5 W)) K as the exact averages over the cells (4 x 4 Gauss points on
each cell's bilinear map), p uniform at p-init, the gas histories from the equation of state (a new run). The field
depends on x alone: the seam is an i face and its signal is the x derivative; the j walls agree with the field. Along
a j line, x and so the field are largest at the bow's apex (eta = H / 2): a smooth extremum on every swept line, where
the limited reconstruction sets the slope to 0 (README.md: the order this leaves, and the second leg). The x
term has no extremum along i in either block (the nodes span x in [0, 2.2 W], its maximum lies at x = 2.5 W), so every
line of constant j, both blocks joined, is strictly monotone: the limiter does not clip the reconstruction across the
seam.

Recession: sdot-override = SHARE H / T_END at every level (one rate, 5 % of H by 0.74 s). FUSS stops after the first
step at or past time-threshold, so the levels cannot end at one time; they are judged at one: N16 runs to T_END and
its end time t_16 (its OUTPUT/field.tec) is every level's judging time. N32 and N64 take time-threshold = t_16,
sol-overwrite = false and sol-dtime = t_16 - 1.5 d_N, where d_N = MARGIN x the level's first step, computed here from
the vnn rule at the level's initial field (src/lib/numerics/time/Mod_dt.f90, pyrolysis branch: dt = vnn / max over the
cells of alpha G, alpha = k / (rho_v cp) of the virgin table at the cell's initial T, chi = 0; G = the sum over the two
in-plane directions of |grad xi_d|^2 from the cell's averaged edge vectors, as MORPH's cell metric). No later step of
this deck is longer than the first (measured at every level; MARGIN leaves 2 %), so each finer level writes one
numbered field, field1.tec, in [t_16 - 1.5 d_N, t_16 - 0.5 d_N), and its field.tec in [t_16, t_16 + d_N): verify.py
interpolates the two in time to t_16 and refuses a pair that does not bracket it.

--gas-frozen, the gate's second leg: K_v and K_c times K_FACTOR_FROZEN instead of K_FACTOR, and the molar
mass of gas.dat made a straight line below W_TMAX K. At 1e-8 the pressure's diffusion length sqrt(D t), D = K p /
(mu eps), is 3.4e-5 m by 0.74 s (derived), under half a cell of N64: the gas is frozen, p follows T through the equation
of state and is carried by the remap alone, so the Darcy flow, whose diffusion length at K_FACTOR is 5.9 mm, does not
hide the seam's order. Frozen, p carries the slope breaks of TACOT's molar mass (every 25 K; verify.py's band spans
688 .. 709 K of the initial field at N16, across the one at 700 K) as a jump of its gradient within a cell: with the
table as it is, the static self-convergence of p_pg (no recession) is of order 0.167 by verify.py (measured). In every
zone of gas.dat the rows T <= W_TMAX take the line through that zone's rows at W_KNOTS (the static order 2.041 then,
measured); the initial field lies within 600 .. 747.4 K (derived) and the slab is adiabatic (612.7 .. 745.2 K in the
fields about t_16, measured).
"""
import math
import os
import re
import shutil
import stat
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
TABLES = os.path.join(HERE, "..", "periodic_receding", "INPUT")
DONOR_FUSS_SH = os.path.join(REPO, "test", "moving-mesh", "freestream", "FUSS.sh")

K_FACTOR = 3.0e-4                        # every component of K_v and K_c of pyrolysis.dat times this
K_FACTOR_FROZEN = 1.0e-8                 # --gas-frozen: the same, times this instead
W_KNOTS = (600.0, 700.0)                 # --gas-frozen: the two rows of each zone of gas.dat the line passes [K]
W_TMAX = 1000.0                          # --gas-frozen: the rows of a zone, up to this T, that take that line [K]
W = H = 0.01                             # block width and height [m]
A_BOW = 0.2 * H                          # the lines' bow [m]
DZ = 0.01                                # one cell in k [m]
PW = 101325.0                            # p-init = p_w [Pa]
SHARE = 0.05                             # recession by T_END, a fraction of H
T_END = 0.74                             # N16's time-threshold and the recession's time base [s]
VNN = 0.25                               # [FUSS-Numerics] vnn
MARGIN = 1.02                            # d_N = MARGIN x the level's first step
ENV = "env_seam.dat"
LINE306 = "     0.0, 300.0, none, %s" % ENV
GAUSS = ((-0.8611363115940526, 0.3478548451374538), (-0.3399810435848563, 0.6521451548625461),
         (0.3399810435848563, 0.6521451548625461), (0.8611363115940526, 0.3478548451374538))

INI = """\
; =============================================================================
;  The order of the pyrolysis remap across a swept seam, N %(n)d
;
;  Generated by test/pyrolysis/ablation/seam_order/generate.py -- edit that, not this.
; =============================================================================

[FUSS-Parameters]
newrun = true
res-threshold = 1e-30
time-threshold = %(t_stop)s
iter-threshold = 100000000

[FUSS-Numerics]
time-scheme = RK3
vnn = %(vnn)r
time-accurate = true
integration-variables = cons

[FUSS-MeshMotion]
law = nodeshift

[FUSS-Ablation]
sdot-override = %(sdot)r

[FUSS-Pyrolysis]
gas-closure = type2

[FUSS-Darcy]
solver = tridiag
p-init = 101325.0
p-wall = 101325.0
tol = 1.0e-10

[FUSS-IO]
sol-diter     = 100000000
%(io)ssol-format    = tecplot ascii
ini-diter     = 100000000
"""


def t_init(x, y):
    return 600.0 + 150.0 * math.sin(math.pi * x / (5.0 * W))


def node(b, n, i, j):
    """Node (i, j), 0..n, of block b (1 or 2) on N = n: x = xi + a sin(pi eta / H), y = eta."""
    xi = (b - 1) * W + W * i / n
    eta = H * j / n
    return xi + A_BOW * math.sin(math.pi * eta / H), eta


def corners(b, n, i, j):
    """The four corners of cell (i, j), 0-based, counter-clockwise from (i, j)."""
    return [node(b, n, i, j), node(b, n, i + 1, j), node(b, n, i + 1, j + 1), node(b, n, i, j + 1)]


def cell_average(p):
    """The average of t_init over the bilinear quad p (four corners counter-clockwise), 4 x 4 Gauss points."""
    num = den = 0.0
    for u, wu in GAUSS:
        for v, wv in GAUSS:
            s, t = 0.5 * (u + 1.0), 0.5 * (v + 1.0)
            n = ((1 - s) * (1 - t), s * (1 - t), s * t, (1 - s) * t)
            x = sum(n[c] * p[c][0] for c in range(4))
            y = sum(n[c] * p[c][1] for c in range(4))
            dxs = (1 - t) * (p[1][0] - p[0][0]) + t * (p[2][0] - p[3][0])
            dys = (1 - t) * (p[1][1] - p[0][1]) + t * (p[2][1] - p[3][1])
            dxt = (1 - s) * (p[3][0] - p[0][0]) + s * (p[2][0] - p[1][0])
            dyt = (1 - s) * (p[3][1] - p[0][1]) + s * (p[2][1] - p[1][1])
            jac = dxs * dyt - dxt * dys
            num += wu * wv * jac * t_init(x, y)
            den += wu * wv * jac
    return num / den


def metric_g(p):
    """sum over the two in-plane directions of |grad xi_d|^2 of the quad p: the averaged edge vectors a1 (along i) and
    a2 (along j) are the rows of the inverse metric (the k row is (0, 0, DZ)); grad xi_d is column d of its inverse."""
    a1 = (0.5 * ((p[1][0] - p[0][0]) + (p[2][0] - p[3][0])), 0.5 * ((p[1][1] - p[0][1]) + (p[2][1] - p[3][1])))
    a2 = (0.5 * ((p[3][0] - p[0][0]) + (p[2][0] - p[1][0])), 0.5 * ((p[3][1] - p[0][1]) + (p[2][1] - p[1][1])))
    det = a1[0] * a2[1] - a1[1] * a2[0]
    return (a2[1] ** 2 + a2[0] ** 2 + a1[1] ** 2 + a1[0] ** 2) / det ** 2


def first_step(n, inp):
    """The vnn rule's first step of level n: (dt, the cell (b, i, j) that sets it), from INPUT's virgin table and
    constants."""
    rows = {}
    for line in open(os.path.join(inp, "virgin.dat")):
        toks = line.split()
        try:
            v = [float(t) for t in toks]
        except ValueError:
            continue
        if len(v) == 8:
            rows[int(round(v[0]))] = (v[1], v[3])          # cp, ki
    const = {}
    for line in open(os.path.join(inp, "pyrolysis.dat")):
        toks = line.split()
        if len(toks) >= 2 and not toks[0].startswith("//"):
            const[toks[0]] = toks[1]
    rho_v = sum(float(const["epsI[%d]" % s]) * float(const["rhoI[%d]" % s])
                for s in range(1, int(const["nSolidPhases"]) + 1))

    def look(T, c):
        tm = int(T)
        return rows[tm][c] + (T - tm) * (rows[tm + 1][c] - rows[tm][c])

    top, at = 0.0, None
    for b in (1, 2):
        for j in range(n):
            for i in range(n):
                p = corners(b, n, i, j)
                T = cell_average(p)
                v = look(T, 1) / (rho_v * look(T, 0)) * metric_g(p)
                if v > top:
                    top, at = v, (b, i + 1, j + 1)
    return VNN / top, at


def write_zones(path, n, with_vars):
    lines = [' VARIABLES ="x" "y" "z" T matID' if with_vars else ' VARIABLES ="x" "y" "z"']
    for b in (1, 2):
        title = ("B%d-SP" if with_vars else "Block%d") % b
        varloc = "VARLOCATION=([1-3]=NODAL,[4-5]=CELLCENTERED)" if with_vars else "VARLOCATION=([1-3]=NODAL)"
        lines.append(" ZONE  T = %s, I=%d, J=%d, K=2, DATAPACKING=BLOCK, %s, SOLUTIONTIME=0.000000000000000E+000,"
                     " STRANDID = 0" % (title, n + 1, n + 1, varloc))
        for axis in range(3):
            for k in range(2):
                for j in range(n + 1):
                    for i in range(n + 1):
                        x, y = node(b, n, i, j)
                        lines.append(fmt((x, y, DZ * k)[axis]))
        if with_vars:
            for j in range(n):
                for i in range(n):
                    lines.append(fmt(cell_average(corners(b, n, i, j))))
            lines += [fmt(1.0)] * (n * n)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def fmt(v):
    return " %.15E" % v


def write_bc(path, n):
    """Block-major, faces 1..6 in order; the 101 line names the partner's cell and face, identity orientation."""
    out = []

    def rec(b, i, j, f, typ, line=None):
        out.append("%8d%8d%8d%8d%8d%8d" % (b, i, j, 1, f, typ))
        if line is not None:
            out.append(line)

    for b in (1, 2):
        for j in range(1, n + 1):
            if b == 1:
                rec(1, 1, j, 1, 300)
            else:
                rec(2, 1, j, 1, 101, "%8d%8d%8d%8d%8d%8d%8d%8d%8d" % (1, n, j, 1, 2, 1, 0, 0, 1))
        for j in range(1, n + 1):
            if b == 1:
                rec(1, n, j, 2, 101, "%8d%8d%8d%8d%8d%8d%8d%8d%8d" % (2, 1, j, 1, 1, 1, 0, 0, 1))
            else:
                rec(2, n, j, 2, 300)
        for i in range(1, n + 1):
            rec(b, i, 1, 3, 301, "    %13.6E," % 0.0)
        for i in range(1, n + 1):
            rec(b, i, n, 4, 306, LINE306)
        for f in (5, 6):
            for j in range(1, n + 1):
                for i in range(1, n + 1):
                    rec(b, i, j, f, 0)
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")
    return 2 * (4 * n + 2 * n * n)


def freeze_kinetics(path):
    out, k = [], 0
    for line in open(path):
        m = re.match(r"^(A\[\d+\]\[\d+\])\s+\S+", line)
        if m:
            line = "%s 0\n" % m.group(1)
            k += 1
        out.append(line)
    if k == 0:
        sys.exit("generate.py: %s has no A[i][r] line to freeze" % path)
    with open(path, "w") as fh:
        fh.write("// seam_order/generate.py: every A[i][r] set to 0 (frozen kinetics, chi = 0)\n" + "".join(out))
    return k


def scale_permeability(path, factor):
    """Every component of the K_v and K_c lines of pyrolysis.dat times factor; both lines must be there, once each."""
    s = open(path).read()

    def scaled(m):
        return m.group(1) + " ".join(repr(float(v) * factor) for v in m.group(2).split())

    s, k = re.subn(r"^(K_[vc] )(.*)$", scaled, s, flags=re.M)
    if k != 2 or len(re.findall(r"^K_v ", s, flags=re.M)) != 1:
        sys.exit("generate.py: %s: %d K_v / K_c lines, one of each expected" % (path, k))
    with open(path, "w") as fh:
        fh.write(s)


def smooth_molar_mass(path):
    """In every zone of gas.dat the molar mass (column 3 of 5) of the rows T <= W_TMAX replaced by the straight line
    through that zone's rows at T = W_KNOTS, every other byte unchanged. Returns (rows rewritten, zones)."""
    lines = open(path).read().split("\n")
    zones = []
    for k, line in enumerate(lines):
        if line.startswith("ZONE"):
            zones.append({})
            continue
        parts = line.split(" ")
        try:
            v = [float(t) for t in parts]
        except ValueError:
            continue
        if zones and len(v) == 5:
            zones[-1][v[0]] = (k, parts)
    if not zones:
        sys.exit("generate.py: %s: no zone" % path)
    nrow = 0
    for z in zones:
        if any(t not in z for t in W_KNOTS):
            sys.exit("generate.py: %s: a zone without the rows T = %r" % (path, W_KNOTS))
        (t0, t1), (w0, w1) = W_KNOTS, (float(z[t][1][2]) for t in W_KNOTS)
        for t, (k, parts) in z.items():
            if t <= W_TMAX:
                parts[2] = "%.9E" % (w0 + (w1 - w0) * (t - t0) / (t1 - t0))
                lines[k] = " ".join(parts)
                nrow += 1
    with open(path, "w") as fh:
        fh.write("\n".join(lines))
    return nrow, len(zones)


def set_optics(path, eps, ab):
    """The emissivity and absorptivity columns (7 and 8 of 8) of a pyrolysis table, every other byte unchanged."""
    out, k = [], 0
    for line in open(path):
        toks = line.split()
        try:
            [float(t) for t in toks]
            is_row = len(toks) == 8
        except ValueError:
            is_row = False
        if is_row:
            parts = line.rstrip("\n").split(" ")
            if len(parts) != 8:
                sys.exit("generate.py: %s: a data row not separated by single blanks" % path)
            parts[6], parts[7] = "%.9E" % eps, "%.9E" % ab
            line = " ".join(parts) + "\n"
            k += 1
        out.append(line)
    if k == 0:
        sys.exit("generate.py: %s: no 8-column rows" % path)
    with open(path, "w") as fh:
        fh.write("".join(out))


def main():
    a = sys.argv[1:]
    frozen = a[-1:] == ["--gas-frozen"]
    if frozen:
        a = a[:-1]
    if not (len(a) == 2 and a[1] == "16") and not (len(a) == 4 and a[1] in ("32", "64") and a[2] == "--judge-at"):
        sys.exit(__doc__)
    factor = K_FACTOR_FROZEN if frozen else K_FACTOR
    case, n = os.path.abspath(a[0]), int(a[1])
    for d in ("INPUT", "MESH", "OUTPUT"):
        os.makedirs(os.path.join(case, d), exist_ok=True)
    inp = os.path.join(case, "INPUT")
    for f in ("pyrolysis.dat", "virgin.dat", "char.dat", "gas.dat", "phase.txt", "properties.dat"):
        shutil.copy(os.path.join(TABLES, f), os.path.join(inp, f))
    nfrozen = freeze_kinetics(os.path.join(inp, "pyrolysis.dat"))
    scale_permeability(os.path.join(inp, "pyrolysis.dat"), factor)
    smooth = "; molar mass a line below %r K: %d rows of %d zones" % ((W_TMAX,) + smooth_molar_mass(
        os.path.join(inp, "gas.dat"))) if frozen else ""
    for f in ("virgin.dat", "char.dat"):
        set_optics(os.path.join(inp, f), 0.0, 1.0)
    dt1, at = first_step(n, inp)
    d_n = MARGIN * dt1
    cfg = dict(n=n, vnn=VNN, sdot=SHARE * H / T_END)
    if n == 16:
        cfg.update(t_stop=repr(T_END), io="sol-overwrite = true\n")
        judged = "stops at the first step at or past %r s" % T_END
    else:
        t16 = float(a[3])
        if not (math.isfinite(t16) and t16 >= T_END):
            sys.exit("generate.py: --judge-at %s: N16's end time is a finite time at or past %r s" % (a[3], T_END))
        cfg.update(t_stop=repr(t16), io="sol-overwrite = false\nsol-dtime     = %r\n" % (t16 - 1.5 * d_n))
        judged = "stops at the first step at or past t_16 %r s, sol-dtime %r s" % (t16, t16 - 1.5 * d_n)
    with open(os.path.join(inp, ENV), "w") as fh:
        fh.write("// t p_w rhoeUeCH0 h_r q_rad chem hconv T_edge   (SI, linear in t, clamped)\n")
        for t in (0.0, 1.0e6):
            fh.write(" ".join(repr(v) for v in (t, PW, 0.0, 0.0, 0.0, 0.0, 0.0, 300.0)) + "\n")
    write_zones(os.path.join(inp, "ic.tec"), n, True)
    write_zones(os.path.join(case, "MESH", "mesh.tec"), n, False)
    nrec = write_bc(os.path.join(inp, "bc.txt"), n)
    with open(os.path.join(case, "input.ini"), "w") as fh:
        fh.write(INI % cfg)
    with open(DONOR_FUSS_SH) as fh:
        sh = fh.read()
    dst = os.path.join(case, "FUSS.sh")
    with open(dst, "w") as fh:
        fh.write(sh.replace("MASTERDIR=../../..", "MASTERDIR=../../../../..", 1))
    os.chmod(dst, os.stat(dst).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    print("seam_order N%d: %d bc records, %d cells, %d reactions frozen, K x %r%s, sdot-override %r m/s; first step"
          " (vnn rule) %.9e s at cell %s, d_N %.9e s; %s" % (n, nrec, 2 * n * n, nfrozen, factor, smooth, cfg["sdot"],
                                                             dt1, at, d_n, judged))


if __name__ == "__main__":
    main()
