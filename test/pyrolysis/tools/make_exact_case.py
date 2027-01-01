#!/usr/bin/env python3
"""
make_exact_case.py -- write a FUSS case whose exact solution is in darcy_exact.py.

Exact-solution benchmarks of the type-2 (Darcy) closure (2026-10-10), the three problems of
darcy_exact.py, on a 1-D slab of L = 0.05 m (nx cells along i, 2 along j, 1 along k, as every
1-D pyrolysis case), with the --isothermal table set of make_tacot_tables.py (solid cp 1000,
k 0.4, rho_v 280; gas M 0.022, mu 3e-5, h = 1000 (T - 298.15), eps_g 0.8):

  pressure_transient  sealed at x = 0 (301 q 0), open at x = L (303 hconv 0, p_w = p0 + dp),
                      kinetics off, T0 = 298.15 K (h_g = 0), p0 = 101325 Pa; K chosen so that the
                      pressure diffusivity D = K p0/(eps mu) is --diff-ratio times alpha = k/(rho c);
                      run to --tend-frac of L^2/D with --nout snapshots. Small dp: the linear limit.
  transpiration       both faces open (303, per-face p_w): p_in at x = 0, p_out at x = L, Robin heat
                      exchange (h1, Tref1) and (h2, Tref2); kinetics off; T(0) = the exact steady
                      profile, run for --tend (default 20 slow e-folding times) to the discrete steady state.
  sharp_front         semi-infinite virgin slab at T0, face 1 held at Ts (302, open to the gas), face
                      2 sealed (301 q 0); ONE reaction, phase 2, F = 0.5 (rho_c = 220), E = 0, A = --A,
                      order 1, threshold T = Tp: the solid decomposes at once where T >= Tp. --closure
                      type2 (K_c, K_v, open-bc-types 302) or type1 (outflow-direction -i).
  kinetic_slab        the dt-ladder slab (no exact solution: its reference is darcy_ref.py): 16 cells,
                      isothermal at T0 = 298.15 K (h_g = 0), face 1 open (302 at T0, or --face1 303 with no heat
                      exchange and its own p_w), face 2 sealed; ONE reaction of phase 2 running from t = 0 in
                      every cell (threshold 250 K, A --A, E 0, order 1, F --F); the solid tables frozen
                      (factor 1e12); --pi-source the TEST ONLY constant production; K_v = K_c = 1.27e-9
                      unless given; --eps-c the char porosity eps_g_c (the virgin one stays the tables' 0.8: the
                      storage coefficient eta = eps(chi) W/(R T) moves with the reaction), --char-k a factor of the
                      char table's k (the step dt = vnn rho_s cp_s/(k_s G) shrinks as the solid chars). --nblocks N writes N unconnected copies of the slab in one deck, at the
                      same coordinates (so every copy's geometry, and its time step, is the one-block slab's
                      bit for bit); --join 1-2 puts block 2 after block 1 along x, joined by a 101 face
                      (block 2's face 2 sealed).

Usage: make_exact_case.py <case-dir> --kind KIND --tables <iso-dir> [options, see --help]
Python 3.6, no third-party modules; imports make_case.py, make_darcy_case.py, darcy_exact.py.
"""
import argparse
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_case as mc          # noqa: E402
import make_darcy_case as mdc   # noqa: E402
import darcy_exact as dx        # noqa: E402

L = 0.05
P0 = 101325.0
NY, DY, DZ = 2, 0.1, 0.1


def die(msg):
    sys.stderr.write("[ERROR] make_exact_case: %s\n" % msg)
    sys.exit(1)


def read_key(path, key):
    for s in open(path):
        tok = s.split("//", 1)[0].split()
        if len(tok) >= 2 and tok[0] == key:
            return tok[1]
    die("%s has no key %s" % (path, key))


def gas_consts(path):
    """M, mu and cp_g (from two h rows) of the first zone of an isothermal gas.dat."""
    rows = []
    for s in open(path):
        tok = s.split()
        if len(tok) == 5:
            try:
                rows.append([float(v) for v in tok])
            except ValueError:
                pass
        if len(rows) == 2:
            break
    (T1, _, M, h1, mu), (T2, _, _, h2, _) = rows
    return M, mu, (h2 - h1) / (T2 - T1)


def write_ic_T(path, xs, ys, zs, Tcells):
    """ic.tec with a per-cell T along i (the same in every j, k)."""
    ni, nj, nk = len(xs), len(ys), len(zs)
    out = [' VARIABLES ="x" "y" "z" T matID',
           " ZONE  T = B1-SP, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-5]=CELLCENTERED),"
           " SOLUTIONTIME=0.000000000000000E+000, STRANDID = 0" % (ni, nj, nk)]
    for axis in range(3):
        for k in range(nk):
            for j in range(nj):
                for i in range(ni):
                    out.append(" %.15E" % (xs[i], ys[j], zs[k])[axis])
    for k in range(nk - 1):
        for j in range(nj - 1):
            for i in range(ni - 1):
                out.append(" %.15E" % Tcells[i])
    for _ in range((ni - 1) * (nj - 1) * (nk - 1)):
        out.append(" %.15E" % 1.0)
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def freeze_solid(path, factor):
    """Scale cp, h and k of every row of a solid table by `factor`: alpha = k/(rho cp) is unchanged (so the VNN time
    step is), while rho cp grows by `factor` and the temperature no longer responds to the pressure work eps dp."""
    out = []
    for s in open(path):
        tok = s.split()
        if len(tok) == 8:
            try:
                v = [float(t) for t in tok]
            except ValueError:
                out.append(s)
                continue
            v[1] *= factor; v[2] *= factor; v[3] *= factor; v[4] *= factor; v[5] *= factor
            out.append(" ".join("%.9E" % x if i else "%.1f" % x for i, x in enumerate(v)) + "\n")
        else:
            out.append(s)
    with open(path, "w") as fh:
        fh.write("".join(out))


def set_key(path, key, value):
    """Replace the value of the one `key value` line of a pyrolysis.dat"""
    out, n = [], 0
    for s in open(path):
        tok = s.split("//", 1)[0].split()
        if len(tok) >= 2 and tok[0] == key:
            out.append("%s %r\n" % (key, value))
            n += 1
        else:
            out.append(s)
    if n != 1:
        die("%s: %d lines of key %s (want 1)" % (path, n, key))
    with open(path, "w") as fh:
        fh.write("".join(out))


def scale_k(path, factor):
    """Scale the k columns (ki kj kk) of every row of a solid table by `factor`"""
    out, n = [], 0
    for s in open(path):
        tok = s.split()
        if len(tok) == 8:
            try:
                v = [float(t) for t in tok]
            except ValueError:
                out.append(s)
                continue
            v[3] *= factor; v[4] *= factor; v[5] *= factor
            out.append(" ".join("%.9E" % x if i else "%.1f" % x for i, x in enumerate(v)) + "\n")
            n += 1
        else:
            out.append(s)
    if n == 0:
        die("%s: no table row" % path)
    with open(path, "w") as fh:
        fh.write("".join(out))


def shift_gas_datum(path, C):
    """Add C [J/kg] to the h column of every row of a gas table (a datum shift: the same gas, h_g + C). The shifted
    values are written as the table's own (%.9E) and must be exact there (C and the rows multiples of 50 J/kg below
    1e10 are): a shift the format would round is refused"""
    out = []
    for s in open(path):
        tok = s.split()
        try:
            v = [float(t) for t in tok]
        except ValueError:
            v = None
        if v is None or len(v) != 5:
            out.append(s)
            continue
        h = v[3] + C
        if float("%.9E" % h) != h or h - C != v[3]:
            die("--h-datum %r: h %r + C is not exact in the table's format" % (C, v[3]))
        out.append("%s %s %s %s %s\n" % (tok[0], tok[1], tok[2], "%.9E" % h, tok[4]))
    with open(path, "w") as fh:
        fh.write("".join(out))


def single_reaction(path, Tp, A, F):
    """Replace every reaction of pyrolysis.dat by ONE reaction of phase 2: F, A, E = 0, order 1, threshold Tp."""
    out = []
    for s in open(path):
        tok = s.split("//", 1)[0].split()
        k = tok[0] if tok else ""
        if k.startswith("nPyroReac["):
            out.append("%s %d\n" % (k, 1 if k == "nPyroReac[2]" else 0))
        elif k[:2] in ("F[", "A[", "E[", "m[", "n[", "T[", "h[") and "][" in k:
            continue
        else:
            out.append(s)
    out += ["F[2][1] %.15g\n" % F, "A[2][1] %.15g\n" % A, "E[2][1] 0\n", "m[2][1] 1\n", "n[2][1] 0\n",
            "T[2][1] %.15g\n" % Tp, "h[2][1] 0\n"]
    with open(path, "w") as fh:
        fh.write("".join(out))


def phase2_eps_rho(path):
    """epsI[2] rhoI[2] of a pyrolysis.dat: the gas mass one unit of reaction progress of phase 2 releases per volume / F"""
    return float(read_key(path, "epsI[2]")) * float(read_key(path, "rhoI[2]"))


def write_tec_blocks(path, blocks, cell_vars):
    """a Tecplot BLOCK file with one zone per block: blocks[b] = (title, xs, ys, zs); cell_vars = [(name, value)]"""
    if cell_vars:
        out = [' VARIABLES ="x" "y" "z" %s' % " ".join(n for n, v in cell_vars)]
        varloc = "VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED)" % (3 + len(cell_vars))
    else:
        out = [' VARIABLES ="x" "y" "z"']
        varloc = "VARLOCATION=([1-3]=NODAL)"
    for title, xs, ys, zs in blocks:
        ni, nj, nk = len(xs), len(ys), len(zs)
        out.append(" ZONE  T = %s, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, %s,"
                   " SOLUTIONTIME=0.000000000000000E+000, STRANDID = 0" % (title, ni, nj, nk, varloc))
        for axis in range(3):
            for k in range(nk):
                for j in range(nj):
                    for i in range(ni):
                        out.append(" %.15E" % (xs[i], ys[j], zs[k])[axis])
        for n, v in cell_vars:
            for _ in range((ni - 1) * (nj - 1) * (nk - 1)):
                out.append(" %.15E" % v)
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def write_bc_blocks(path, nx, ny, specs):
    """bc.txt of several blocks, block-major, faces 1..6 in order (mdc.write_bc's record order per block);
    specs[b-1][f] = function(i, j, k) -> (type, value-line or None)"""
    out = []
    for b, spec in enumerate(specs, 1):
        def rec(i, j, k, f):
            typ, line = spec[f](i, j, k)
            out.append("%8d%8d%8d%8d%8d%8d" % (b, i, j, k, f, typ))
            if line is not None:
                out.append(line)
        for j in range(1, ny + 1):
            rec(1, j, 1, 1)
        for j in range(1, ny + 1):
            rec(nx, j, 1, 2)
        for i in range(1, nx + 1):
            rec(i, 1, 1, 3)
        for i in range(1, nx + 1):
            rec(i, ny, 1, 4)
        for f in (5, 6):
            for j in range(1, ny + 1):
                for i in range(1, nx + 1):
                    rec(i, j, 1, f)
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def kinetic_slab(args, case, pyro, eps, W, mu, k_s, cp_s, rho_v, alpha):
    """the kinetic_slab kind: INPUT/, MESH/ and the [FUSS-*] sections; returns (head, sections, meta)"""
    T0 = 298.15
    nx = args.ncells
    nb = args.nblocks
    single_reaction(pyro, 250.0, args.A, args.F)
    mdc.write_permeability(pyro, [args.Kv, 0, 0, 0, args.Kv, 0, 0, 0, args.Kv],
                           [args.Kc, 0, 0, 0, args.Kc, 0, 0, 0, args.Kc])
    if args.freeze != 1.0:
        for f in ("virgin.dat", "char.dat"):
            freeze_solid(os.path.join(case, "INPUT", f), args.freeze)
    if args.h_datum != 0.0:
        shift_gas_datum(os.path.join(case, "INPUT", "gas.dat"), args.h_datum)
    # with F = 0, rho_c = rho_v and FUSS holds tau = 1 (Tau_Of, hbar_guard): the char porosity and the char k would be
    # silently unused
    if (args.eps_c is not None or args.char_k != 1.0) and args.F <= 0.0:
        die("--eps-c and --char-k need --F > 0 (with F = 0 FUSS holds the virgin state, tau = 1)")
    eps_c = eps
    if args.eps_c is not None:
        if not 0.0 < args.eps_c <= 1.0:
            die("--eps-c %r is not in (0, 1]" % args.eps_c)
        eps_c = args.eps_c
        set_key(pyro, "eps_g_c", eps_c)
    if args.char_k != 1.0:
        if args.char_k <= 0.0:
            die("--char-k %r is not > 0" % args.char_k)
        scale_k(os.path.join(case, "INPUT", "char.dat"), args.char_k)
    pws = [float(v) for v in args.pw.split(",")] if args.pw else [args.p_wall] * nb
    if len(pws) != nb:
        die("--pw gives %d values for %d blocks" % (len(pws), nb))
    if args.face1 != 303 and args.pw:
        die("--pw needs --face1 303 (a 302 face takes [FUSS-Darcy] p-wall, 306/307 their tables)")
    tend = args.tend if args.tend is not None else 60.8
    env_rows = None
    if args.face1 in (306, 307):
        if nb != 1:
            die("--face1 %d is written for one block" % args.face1)
        amp, per, dtt = (float(v) for v in args.pw_wave.split(","))
        # tabulated to t_end + 5 s: the last step overshoots time-threshold by < dt (1.7 s at vnn 0.25), and a table
        # that ended inside the run would kink p_w (clamped) where the ladders are compared
        # DT 1e-4 s: the solver interpolates the rows linearly, |p_w - table| <= DT^2/8 max|p_w''| = 2.5e-7 Pa for
        # the default wave (A p0 (2 pi/P)^2 = 200 Pa/s^2), 2 % of the finest tr-bdf2 error the replica predicts (1e-5
        # Pa); at DT 1e-2 s a stiff slab follows each segment's slope and the ladder stalls at ~2e-4 Pa against the
        # table, measured 2026-12-22
        nrow = int(math.ceil((tend + 5.0) / dtt)) + 1
        env_rows = [(k * dtt, args.p_wall * (1.0 + amp * math.sin(2.0 * math.pi * k * dtt / per))) for k in range(nrow)]
        # a NEUTRAL B' table (a 307 face always runs its chemistry, chem = 1): B'c = 0 and h_w = the gas table's
        # h_g = 1000 (T - T0) J/kg at T0 - 100, T0, T0 + 100 K, the same in two p-blocks and two B'g sub-blocks; at
        # T_w = T0 (a grid value) every term of the surface balance is 0 (h_r = 0, q_rad = 0, T_inf = T0), so the face
        # moves only p_w. (TACOT's table carries h_w ~ -9.2e6 J/kg at 300 K: the balance has no root near T0.)
        with open(os.path.join(case, "INPUT", "bprime_neutral.dat"), "w") as fh:
            fh.write("// kind: equilibrium\n// p B'g B'c T h_w   (kinetic_slab: neutral test table, B'c = 0, h_w = h_g)\n")
            for pp in (1.0e7, 1.0e-2):
                for bg in (1.0e3, 0.0):
                    for tt in (T0 - 100.0, T0, T0 + 100.0):
                        fh.write("%.17g %.17g 0.0 %.17g %.17g\n" % (pp, bg, tt, 1000.0 * (tt - T0)))
        with open(os.path.join(case, "INPUT", "env%d.dat" % args.face1), "w") as fh:
            if args.face1 == 306:
                fh.write("// t p_w rhoeUeCH0 h_r q_rad chem hconv T_edge   (kinetic_slab: p_w moves, nothing else acts)\n")
                fh.write("".join("%.15g %.17g 0.0 0.0 0.0 0.0 0.0 %.15g\n" % (t, pw, T0) for t, pw in env_rows))
            else:
                fh.write("// t p_w rhoeUeCH h_r q_rad   (kinetic_slab: TEST ONLY exchange values, p_w moves only)\n")
                fh.write("".join("%.15g %.17g 0.0 0.0 0.0\n" % (t, pw) for t, pw in env_rows))
    join = None
    if args.join:
        join = tuple(int(v) for v in args.join.split("-"))
        if join != (1, 2) or nb < 2:
            die("--join supports 1-2 with --nblocks >= 2")
    sealed = (301, mdc.VAL_FMT % 0.0)
    xs0 = [L * i / nx for i in range(nx + 1)]
    xs0[-1] = L
    blocks, specs = [], []
    for b in range(1, nb + 1):
        if join and b == 2:
            xs = [L + x for x in xs0]
        else:
            xs = list(xs0)
        ys = [DY * j for j in range(NY + 1)]
        blocks.append((xs, ys, [0.0, DZ]))
        if args.face1 == 302:
            f1 = (302, mdc.VAL_FMT % T0)
        elif args.face1 == 306:
            f1 = (306, "     0.0, %.15g, bprime_neutral.dat, env306.dat" % T0)
        elif args.face1 == 307:
            f1 = (307, "     1 1 1 1 1 1 0 0 1  %.15g, bprime_neutral.dat" % T0)
        else:
            f1 = (303, mdc.VAL4_FMT % (0.0, 0.0, T0, pws[b - 1]))
        spec = {1: (lambda i, j, k, v=f1: v), 2: (lambda i, j, k: sealed),
                3: (lambda i, j, k: (300, None)), 4: (lambda i, j, k: (300, None)),
                5: (lambda i, j, k: (0, None)), 6: (lambda i, j, k: (0, None))}
        if join and b == 1:
            spec[2] = lambda i, j, k: (101, "%8d%8d%8d%8d%8d%8d%8d%8d%8d" % (2, 1, j, k, 1, 1, 0, 0, 1))
        if join and b == 2:
            spec[1] = lambda i, j, k: (101, "%8d%8d%8d%8d%8d%8d%8d%8d%8d" % (1, nx, j, k, 2, 1, 0, 0, 1))
        specs.append(spec)
    if nb == 1:
        xs, ys, zs = blocks[0]
        write_ic_T(os.path.join(case, "INPUT", "ic.tec"), xs, ys, zs, [T0] * nx)
        mdc.write_ic(os.path.join(case, "MESH", "mesh.tec"), xs, ys, zs, "Block1", False, 0.0)
        mdc.write_bc(os.path.join(case, "INPUT", "bc.txt"), nx, NY, specs[0])
    else:
        write_tec_blocks(os.path.join(case, "INPUT", "ic.tec"),
                         [("B%d-SP" % b, xs, ys, zs) for b, (xs, ys, zs) in enumerate(blocks, 1)],
                         [("T", T0), ("matID", 1.0)])
        write_tec_blocks(os.path.join(case, "MESH", "mesh.tec"),
                         [("Block%d" % b, xs, ys, zs) for b, (xs, ys, zs) in enumerate(blocks, 1)], [])
        write_bc_blocks(os.path.join(case, "INPUT", "bc.txt"), nx, NY, specs)
    darcy = ["[FUSS-Darcy]"]
    if args.pi_source > 0.0:
        darcy.append("pi-source = %r" % args.pi_source)
    for key, v in (("--p-init", args.p_init), ("--p-wall", args.p_wall)):
        if float("%.1f" % v) != v:      # the deck writes both with one decimal: a value it would round is refused
            die("%s %r has more than one decimal (the deck writes %%.1f)" % (key, v))
    darcy += ["solver = tridiag", "tol = 1e-12", "max-iter = 100000", "p-init = %.1f" % args.p_init,
              "p-wall = %.1f" % args.p_wall]
    if args.face1 != 307:     # a 307 face is open whatever open-bc-types says, and is no allowed token of it
        darcy.append("open-bc-types = %d" % args.face1)
    darcy.append("quasi-steady = false")
    timing = ["res-threshold = 1e-30", "time-threshold = %.15g" % tend, "iter-threshold = 100000000"]
    epsrhoF = args.F * phase2_eps_rho(pyro)
    meta = {"p0": args.p_init, "T0": T0, "A": args.A, "F": args.F, "epsrhoF": epsrhoF, "Kv": args.Kv, "Kc": args.Kc,
            "pi_src": args.pi_source, "pw": pws, "p_wall": args.p_wall, "face1": args.face1, "nblocks": nb,
            "join": args.join or "", "t_end": tend, "freeze": args.freeze, "h_datum": args.h_datum,
            "pw_file": "INPUT/env%d.dat" % args.face1 if env_rows else "", "pw_wave": args.pw_wave if env_rows else ""}
    head = ["Isothermal kinetic slab, the dt ladders (reference: test/pyrolysis/tools/darcy_ref.py)",
            "%d block(s) of %d cells, T0 %.2f K (h_g = 0), face 1 open (%d), face 2 sealed%s," % (
                nb, nx, T0, args.face1, ", blocks 1-2 joined by 101" if join else ""),
            "one reaction of phase 2 from t = 0 (A %g /s, E 0, F %g), K_v %g, K_c %g, pi-source %g, to %g s, vnn %g" % (
                args.A, args.F, args.Kv, args.Kc, args.pi_source, tend, args.vnn)]
    if eps_c != eps or args.char_k != 1.0:      # (the decks without them keep their case.json byte for byte)
        head.append("eps_g_v %g, eps_g_c %g, char k x %g" % (eps, eps_c, args.char_k))
        meta.update({"eps_c": eps_c, "char_k": args.char_k})
    io = ["[FUSS-IO]", "sol-diter = 1", "sol-dtime = 1e30", "sol-overwrite = false", "sol-format    = tecplot ascii",
          "ini-diter     = 100000000"]
    if args.face1 == 307:
        io += ["", "[FUSS-Ablation]", "coupled-env-file = env307.dat"]
    return head, timing, darcy, io, meta


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_dir")
    ap.add_argument("--kind", required=True, choices=["pressure_transient", "transpiration", "sharp_front", "kinetic_slab"])
    ap.add_argument("--tables", required=True)
    ap.add_argument("--ncells", type=int, default=None, help="cells along x (default 40; kinetic_slab 16)")
    ap.add_argument("--vnn", type=float, default=0.25)
    ap.add_argument("--fuss-sh", default=mc.DONOR_FUSS_SH)
    ap.add_argument("--masterdir", default=None, help="absolute MASTERDIR for FUSS.sh (a case outside the tree)")
    # pressure_transient
    ap.add_argument("--dp", type=float, default=1.0, help="p_w - p0 [Pa]")
    ap.add_argument("--diff-ratio", type=float, default=1.0, help="D / alpha")
    ap.add_argument("--tend-frac", type=float, default=0.5, help="t_end / (L^2/D)")
    ap.add_argument("--nout", type=int, default=25)
    ap.add_argument("--freeze-factor", type=float, default=1.0e12,
                    help="pressure_transient: solid cp, h and k times this (alpha kept): T frozen against the pressure "
                         "work eps dp (the isothermal series ignores it; 1 = the coupled model)")
    # transpiration
    ap.add_argument("--K", type=float, default=4.7e-13)
    ap.add_argument("--pin", type=float, default=2.0 * P0)
    ap.add_argument("--pout", type=float, default=P0)
    ap.add_argument("--h1", type=float, default=50.0)
    ap.add_argument("--T1", type=float, default=300.0)
    ap.add_argument("--h2", type=float, default=50.0)
    ap.add_argument("--T2", type=float, default=1000.0)
    ap.add_argument("--tend", type=float, default=None)
    # sharp_front
    ap.add_argument("--closure", choices=["type1", "type2"], default="type2")
    ap.add_argument("--T0", type=float, default=300.0)
    ap.add_argument("--Ts", type=float, default=1200.0)
    ap.add_argument("--Tp", type=float, default=600.0)
    ap.add_argument("--A", type=float, default=None, help="pre-exponential factor (default 1e9; kinetic_slab 0.05)")
    ap.add_argument("--Kc", type=float, default=None, help="char permeability (default 1e-11; kinetic_slab 1.27e-9)")
    ap.add_argument("--Kv", type=float, default=None, help="virgin permeability (default 1e-18; kinetic_slab 1.27e-9)")
    # kinetic_slab (also --A, --Kc, --Kv, --tend, --vnn; --ncells defaults to 16 there)
    ap.add_argument("--F", type=float, default=0.5, help="kinetic_slab: the reaction's gas fraction F")
    ap.add_argument("--pi-source", type=float, default=0.0, help="kinetic_slab: [FUSS-Darcy] pi-source (TEST ONLY)")
    ap.add_argument("--p-wall", type=float, default=P0, help="kinetic_slab: [FUSS-Darcy] p-wall (the 302 face's p_w)")
    ap.add_argument("--p-init", type=float, default=P0, help="kinetic_slab: [FUSS-Darcy] p-init (the initial pressure)")
    ap.add_argument("--freeze", type=float, default=1.0e12,
                    help="kinetic_slab: the factor of the solid tables' cp, h, k (freeze_solid; 1 keeps them as tabulated)")
    ap.add_argument("--h-datum", type=float, default=0.0,
                    help="kinetic_slab: a constant added to the gas table's h [J/kg] (a datum shift of the same gas)")
    ap.add_argument("--eps-c", type=float, default=None,
                    help="kinetic_slab: the char porosity eps_g_c (default the tables' eps_g_v: a constant eta)")
    ap.add_argument("--char-k", type=float, default=1.0,
                    help="kinetic_slab: a factor of the char table's k (default 1: the step does not depend on chi)")
    ap.add_argument("--nblocks", type=int, default=1, help="kinetic_slab: copies of the slab in the deck")
    ap.add_argument("--face1", type=int, choices=[302, 303, 306, 307], default=302,
                    help="kinetic_slab: the open face's type (306/307: a wall pressure that moves, --pw-wave)")
    ap.add_argument("--pw-wave", default="0.02,20,1e-4", help="kinetic_slab --face1 306/307: A,P,DT -- p_w(t) = "
                    "p-wall (1 + A sin(2 pi t / P)) tabulated every DT s to t_end + 5 s (FUSS interpolates it linearly)")
    ap.add_argument("--pw", default=None, help="kinetic_slab --face1 303: p_w of each block, comma separated")
    ap.add_argument("--join", default=None, help="kinetic_slab: 1-2 joins block 1's face 2 to block 2's face 1 (101)")
    args = ap.parse_args()
    if args.ncells is None:
        args.ncells = 16 if args.kind == "kinetic_slab" else 40
    if args.A is None:
        args.A = 0.05 if args.kind == "kinetic_slab" else 1.0e9
    if args.Kc is None:
        args.Kc = 1.27e-9 if args.kind == "kinetic_slab" else 1.0e-11
    if args.Kv is None:
        args.Kv = 1.27e-9 if args.kind == "kinetic_slab" else 1.0e-18
    if args.kind != "kinetic_slab" and (args.eps_c is not None or args.char_k != 1.0):
        die("--eps-c and --char-k are kinetic_slab options")

    for f in mc.TABLE_FILES:
        if not os.path.isfile(os.path.join(args.tables, f)):
            die("%s not in --tables %s" % (f, args.tables))
    case = os.path.abspath(args.case_dir)
    for d in ("INPUT", "MESH"):
        os.makedirs(os.path.join(case, d), exist_ok=True)
    for f in mc.TABLE_FILES:
        mc.shutil.copy(os.path.join(args.tables, f), os.path.join(case, "INPUT", f))
    pyro = os.path.join(case, "INPUT", "pyrolysis.dat")
    name, rho_v, _ = mc.read_pyrolysis_dat(pyro)
    virgin = mc.read_table_zone1(os.path.join(case, "INPUT", "virgin.dat"), 7)
    eps = float(read_key(pyro, "eps_g_v"))
    if abs(eps - float(read_key(pyro, "eps_g_c"))) > 0:
        die("the exact problems need eps_g_v = eps_g_c (the --isothermal set)")
    k_s, cp_s = 0.4, 1000.0
    W, mu, cpg = gas_consts(os.path.join(case, "INPUT", "gas.dat"))
    alpha = k_s / (rho_v * cp_s)

    nx = args.ncells
    xs = [L * i / nx for i in range(nx + 1)]
    xs[-1] = L
    xc = [0.5 * (xs[i] + xs[i + 1]) for i in range(nx)]
    ys = [DY * j for j in range(NY + 1)]
    zs = [0.0, DZ]
    kind = args.kind
    meta = {"kind": kind, "L": L, "ncells": nx, "vnn": args.vnn, "p0": P0, "eps": eps, "W": W, "mu": mu,
            "cpg": cpg, "k": k_s, "cp": cp_s, "rho_v": rho_v, "alpha": alpha}
    darcy = None
    pyro_sec = ["[FUSS-Pyrolysis]", "gas-closure = type2"]
    sealed = (301, mdc.VAL_FMT % 0.0)

    if kind == "pressure_transient":
        mc.strip_kinetics(pyro)
        if args.freeze_factor != 1.0:
            for f in ("virgin.dat", "char.dat"):
                freeze_solid(os.path.join(case, "INPUT", f), args.freeze_factor)
        meta["freeze_factor"] = args.freeze_factor
        D = args.diff_ratio * alpha
        K = D * eps * mu / P0
        mdc.write_permeability(pyro, [K, 0, 0, 0, K, 0, 0, 0, K], [K, 0, 0, 0, K, 0, 0, 0, K])
        T0 = 298.15
        tau = L * L / D
        tend = args.tend_frac * tau
        pw = P0 + args.dp
        face2 = (303, mdc.VAL4_FMT % (0.0, 0.0, T0, pw))
        spec = {1: lambda i, j, k: sealed, 2: lambda i, j, k: face2}
        Tcells = [T0] * nx
        darcy = ["[FUSS-Darcy]", "solver = tridiag", "tol = 1e-12", "max-iter = 100000",
                 "p-init = %.1f" % P0, "p-wall = %.1f" % P0, "quasi-steady = false"]
        timing = ["res-threshold = 1e-30", "time-threshold = %.15g" % tend, "iter-threshold = 100000000"]
        sol_dt = tend / args.nout
        meta.update({"T0": T0, "pw": pw, "dp": args.dp, "D": D, "K": K, "tau_p": tau, "t_end": tend})
        head = ["Transient gas pressure in a sealed/open porous slab, small amplitude (exact: darcy_exact.py 1)",
                "%d cells, K %.6g m2, D = K p0/(eps mu) = %.6g m2/s = %g alpha, p_w - p0 = %g Pa," % (nx, K, D, args.diff_ratio, args.dp),
                "T0 %.2f K (h_g = 0), to %.6g s = %g L^2/D, vnn %g" % (T0, tend, args.tend_frac, args.vnn)]
    elif kind == "transpiration":
        mc.strip_kinetics(pyro)
        K = args.K
        mdc.write_permeability(pyro, [K, 0, 0, 0, K, 0, 0, 0, K], [K, 0, 0, 0, K, 0, 0, 0, K])
        md, A, B, Pe, lin = dx.transpiration_steady(L, k_s, cpg, W, mu, K, args.pin, args.pout,
                                                    args.h1, args.T1, args.h2, args.T2)
        f1 = (303, mdc.VAL4_FMT % (args.h1, 0.0, args.T1, args.pin))
        f2 = (303, mdc.VAL4_FMT % (args.h2, 0.0, args.T2, args.pout))
        spec = {1: lambda i, j, k: f1, 2: lambda i, j, k: f2}
        Tcells = [dx.transpiration_T(x, L, A, B, Pe, lin) for x in xc]
        tau_slow = L * L / (math.pi ** 2 * alpha)
        tend = args.tend if args.tend is not None else 20.0 * tau_slow
        darcy = ["[FUSS-Darcy]", "solver = tridiag", "tol = 1e-12", "max-iter = 100000",
                 "p-init = %.15g" % (0.5 * (args.pin + args.pout)), "p-wall = %.1f" % P0, "quasi-steady = false"]
        timing = ["res-threshold = 1e-30", "time-threshold = %.15g" % tend, "iter-threshold = 100000000"]
        sol_dt = tend / 4.0
        meta.update({"K": K, "pin": args.pin, "pout": args.pout, "h1": args.h1, "T1": args.T1, "h2": args.h2,
                     "T2": args.T2, "mdot": md, "Pe": Pe, "t_end": tend})
        head = ["Steady transpiration through a porous slab (exact: darcy_exact.py 2)",
                "%d cells, K %.6g m2, p_in %.6g Pa at x = 0, p_out %.6g Pa at x = L, mdot %.6g kg/m2/s, Pe %.4f," % (nx, K, args.pin, args.pout, md, Pe),
                "Robin (h %g, Tref %g) at x = 0 and (h %g, Tref %g) at x = L; T(0) = the exact profile, to %.6g s" % (args.h1, args.T1, args.h2, args.T2, tend)]
    elif kind == "kinetic_slab":
        head, timing, darcy, io, km = kinetic_slab(args, case, pyro, eps, W, mu, k_s, cp_s, rho_v, alpha)
        meta.update(km)
    else:
        F = 0.5
        single_reaction(pyro, args.Tp, args.A, F)
        rho_c = rho_v - F * 0.1 * 1200.0
        Kc, Kv = args.Kc, args.Kv
        mdc.write_permeability(pyro, [Kv, 0, 0, 0, Kv, 0, 0, 0, Kv], [Kc, 0, 0, 0, Kc, 0, 0, 0, Kc])
        face1 = (302, mdc.VAL_FMT % args.Ts)
        spec = {1: lambda i, j, k: face1, 2: lambda i, j, k: sealed}
        Tcells = [args.T0] * nx
        tend = args.tend if args.tend is not None else 30.0
        if args.closure == "type2":
            darcy = ["[FUSS-Darcy]", "solver = tridiag", "tol = 1e-10", "max-iter = 100000",
                     "p-init = %.1f" % P0, "p-wall = %.1f" % P0, "open-bc-types = 302", "quasi-steady = false"]
        else:
            pyro_sec = ["[FUSS-Pyrolysis]", "gas-closure = type1", "outflow-direction = -i", "p-gas = %.1f" % P0]
        timing = ["res-threshold = 1e-30", "time-threshold = %.15g" % tend, "iter-threshold = 100000000"]
        sol_dt = tend / 60.0
        ac, av = k_s / (rho_c * cp_s), alpha
        lam = dx.sharp_front_lambda(ac, av, k_s, k_s, rho_v, rho_c, cp_s, cpg, args.Ts, args.Tp, args.T0, 0.0)
        meta.update({"closure": args.closure, "T0": args.T0, "Ts": args.Ts, "Tp": args.Tp, "A": args.A, "F": F,
                     "rho_c": rho_c, "Kc": Kc, "Kv": Kv, "alpha_c": ac, "alpha_v": av, "lam": lam, "Q": 0.0,
                     "t_end": tend})
        head = ["Decomposition front with gas transpiration through the char (exact: darcy_exact.py 3)",
                "%d cells, T0 %g K, surface %g K (302) from t = 0, instant decomposition at Tp %g K (A %g, E 0)," % (nx, args.T0, args.Ts, args.Tp, args.A),
                "rho_v %g -> rho_c %g, closure %s, K_c %g, K_v %g, lam %.8f, to %g s" % (rho_v, rho_c, args.closure, Kc, Kv, lam, tend)]

    if kind != "kinetic_slab":
        write_ic_T(os.path.join(case, "INPUT", "ic.tec"), xs, ys, zs, Tcells)
        mdc.write_ic(os.path.join(case, "MESH", "mesh.tec"), xs, ys, zs, "Block1", False, 0.0)
        spec.update({3: lambda i, j, k: (300, None), 4: lambda i, j, k: (300, None),
                     5: lambda i, j, k: (0, None), 6: lambda i, j, k: (0, None)})
        mdc.write_bc(os.path.join(case, "INPUT", "bc.txt"), nx, NY, spec)
    with open(os.path.join(case, "INPUT", "phase.txt"), "w") as fh:
        fh.write("solid phase\n%s 1\n" % name)
    mc.write_properties_dat(os.path.join(case, "INPUT", "properties.dat"), name, virgin, rho_v)

    lines = ["; " + "=" * 77] + [";  " + s for s in head] + [";", ";  Generated by test/pyrolysis/tools/make_exact_case.py -- edit that, not this.", "; " + "=" * 77]
    lines += ["", "[FUSS-Parameters]", "newrun = true"] + timing
    lines += ["", "[FUSS-Numerics]", "time-scheme = RK3", "vnn = %g" % args.vnn, "time-accurate = true",
              "integration-variables = cons", ""] + pyro_sec
    if darcy:
        lines += [""] + darcy
    if kind == "kinetic_slab":
        lines += [""] + io
    else:
        lines += ["", "[FUSS-IO]", "sol-dtime     = %.15g" % sol_dt, "sol-overwrite = false",
                  "sol-format    = tecplot ascii", "ini-diter     = 100000000"]
    with open(os.path.join(case, "input.ini"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    if args.masterdir:
        with open(args.fuss_sh) as fh:
            src = fh.read().split("\n")
        out = []
        for s in src:
            out.append("MASTERDIR=%s" % args.masterdir if s.startswith("MASTERDIR=") else s)
        with open(os.path.join(case, "FUSS.sh"), "w") as fh:
            fh.write("\n".join(out))
        os.chmod(os.path.join(case, "FUSS.sh"), 0o755)
    else:
        depth, _ = mc.case_depth(case, "adiabatic0d", 1000.0, None)
        mc.write_fuss_sh(os.path.join(case, "FUSS.sh"), args.fuss_sh, depth)
    with open(os.path.join(case, "case.json"), "w") as fh:
        json.dump(meta, fh, indent=1, sort_keys=True)
        fh.write("\n")
    print("make_exact_case.py: %s -> %s  (%s)" % (kind, case, "; ".join(h.strip() for h in head[1:])))


if __name__ == "__main__":
    main()
