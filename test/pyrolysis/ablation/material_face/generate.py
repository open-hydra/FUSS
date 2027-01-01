#!/usr/bin/env python3
"""
generate.py DIR -- the deck of the material-face gate, made in DIR from a staged copy of
test/pyrolysis/ablation/periodic_receding (two blocks of a 60 degree sector of 6 x 3 x 4 cells, joined by a 101 face
and a periodic pair 201, the j faces; its jittered receding lines make both sweep a volume):

  - a second material TACOT2, TACOT row for row in virgin.dat, char.dat, gas.dat and properties.dat, its section of
    pyrolysis.dat and its line of phase.txt (one temperature range: the two materials differ only by their name and
    their slots), the material of every cell of block 2 (INPUT/ic.tec);
  - INPUT/ic.tec: block 1 at T_A = 300 K in every cell; block 2 at T_F = 450 K in its cells next to the shared faces
    (j = 1 and j = 3) and at T_B = 600 K at j = 2. Across each shared face T runs T_A | T_F -> T_B: the face cells of
    block 2 have two one-sided changes of one sign, so a reconstruction that read block 1's cells there would have a
    slope that is not 0, while block 1, uniform, has a slope of 0 at its face cells whatever it reads;
  - INPUT/pyrolysis.dat: A = 0 for the three reactions of each material (frozen kinetics: only the remap moves chi);
  - input.ini: [FUSS-Darcy] quasi-steady = true (E = rho_v h_v(T) at chi = 0), the TEST ONLY [FUSS-Ablation]
    sdot-override = 1.0e-5 m/s (the motion of step 1 does not depend on the state), one step and its solution written.

Every edit must happen exactly once; else the script stops with exit code 1 and names it.
"""
import os
import re
import sys

T_A, T_F, T_B = 300.0, 450.0, 600.0


def edit(path, pattern, repl, count, flags=re.M):
    s = open(path).read()
    new, n = re.subn(pattern, repl, s, flags=flags)
    if n != count:
        sys.exit("generate: %s: '%s' matched %d times, expected %d" % (path, pattern, n, count))
    open(path, "w").write(new)


def add_material_tables(inp):
    """TACOT2: a copy of every TACOT zone (its header, its I= line, every row) appended to each table"""
    for f in ("virgin.dat", "char.dat", "gas.dat", "properties.dat"):
        p = os.path.join(inp, f)
        L = open(p).read().rstrip("\n").split("\n")
        z = [i for i, l in enumerate(L) if l.startswith("ZONE")]
        if not z or any('"TACOT' not in L[a] or "TACOT2" in L[a] for a in z):
            sys.exit("generate: %s: expected zones of TACOT only" % p)
        add = []
        for a, e in zip(z, z[1:] + [len(L)]):
            if not re.match(r"^I=\d+", L[a + 1]):
                sys.exit("generate: %s: line %d is not the I= line of its zone" % (p, a + 2))
            add += [L[a].replace('"TACOT', '"TACOT2', 1), L[a + 1]] + L[a + 2:e]
        open(p, "w").write("\n".join(L + add) + "\n")


def add_material_kinetics(inp):
    p = os.path.join(inp, "pyrolysis.dat")
    s = open(p).read()
    if s.count("material TACOT") != 1 or "material TACOT2" in s:
        sys.exit("generate: %s: expected one material, TACOT" % p)
    sec = s[s.index("material TACOT"):]
    if not sec.endswith("\n"):
        sec += "\n"
    open(p, "w").write(s + ("" if s.endswith("\n") else "\n") + sec.replace("material TACOT", "material TACOT2", 1))
    q = os.path.join(inp, "phase.txt")
    t = open(q).read()
    if t.split() != ["solid", "phase", "TACOT", "1"]:
        sys.exit("generate: %s: expected 'solid phase' and 'TACOT 1'" % q)
    open(q, "w").write(t + ("" if t.endswith("\n") else "\n") + "TACOT2 1\n")


def set_ic(path):
    L = open(path).read().rstrip("\n").split("\n")
    names = L[0].split("=", 1)[1].replace('"', " ").split()
    if names != ["x", "y", "z", "T", "matID"]:
        sys.exit("generate: %s: variables %s, expected x y z T matID" % (path, names))
    z = [n for n, l in enumerate(L) if l.lstrip().upper().startswith("ZONE")]
    if len(z) != 2:
        sys.exit("generate: %s holds %d zones, expected 2" % (path, len(z)))
    for b, zl in enumerate(z, start=1):
        I, J, K = (int(re.search(r"\b%s=(\d+)" % c, L[zl]).group(1)) for c in "IJK")
        if (I, J, K) != (7, 4, 5):
            sys.exit("generate: %s: zone %d has %d x %d x %d nodes, expected 7 x 4 x 5" % (path, b, I, J, K))
        nc = (I - 1) * (J - 1) * (K - 1)
        t0 = zl + 1 + 3 * I * J * K                    # one value a line: x, y, z of every node, then T, then matID
        for n in range(nc):
            float(L[t0 + n]); float(L[t0 + nc + n])     # numbers, or the layout is not the one assumed
            j = (n // (I - 1)) % (J - 1) + 1            # cell order: i fastest, then j, then k
            T = T_A if b == 1 else (T_F if j in (1, J - 1) else T_B)
            L[t0 + n] = " %.15E" % T
            L[t0 + nc + n] = " %.15E" % float(b)
    open(path, "w").write("\n".join(L) + "\n")


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    d = sys.argv[1]
    inp = os.path.join(d, "INPUT")
    ini = os.path.join(d, "input.ini")
    edit(ini, r"^iter-threshold = 20$", "iter-threshold = 1", 1)
    edit(ini, r"^sol-diter     = 20$", "sol-diter     = 1", 1)
    edit(ini, r"^\[FUSS-Darcy\]$", "[FUSS-Darcy]\nquasi-steady = true", 1)
    edit(ini, r"^smoothing-width = 5$", "smoothing-width = 5\nsdot-override = 1.0e-5", 1)
    edit(os.path.join(inp, "pyrolysis.dat"), r"^(A\[2\]\[[123]\]) .*$", r"\1 0", 3)   # before the copy: 6 in all
    add_material_tables(inp)
    add_material_kinetics(inp)
    set_ic(os.path.join(inp, "ic.tec"))
    print("generate: %s: TACOT2 (a copy of TACOT) in block 2; T %.0f K in block 1, %.0f K at block 2's shared faces, "
          "%.0f K inside; A = 0; quasi-steady; sdot-override 1e-5 m/s; one step" % (d, T_A, T_F, T_B))


if __name__ == "__main__":
    main()
