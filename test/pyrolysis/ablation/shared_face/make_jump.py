#!/usr/bin/env python3
"""
make_jump.py DIR -- the deck of the shared-face gate, made in DIR from a staged copy of
test/pyrolysis/ablation/periodic_receding (two blocks of a 60 degree sector, joined by a 101 face and a periodic pair
201; its jittered receding lines make both sweep a real volume):

  - INPUT/ic.tec: every cell of block 1 at T_A = 300 K, every cell of block 2 at T_B = 600 K (a jump across both shared
    faces; the state of each block is uniform);
  - INPUT/pyrolysis.dat: A = 0 for the three reactions (frozen kinetics: chi stays 0);
  - input.ini: [FUSS-Darcy] quasi-steady = true (then E = rho_v h_v(T) at chi = 0, Energy_Full2), the TEST ONLY
    [FUSS-Ablation] sdot-override = 1.0e-5 m/s (every surface node moves by the same rate: the motion of step 1 does
    not depend on the state), one step (iter-threshold = 1) and its solution written (sol-diter = 1).

Every edit must happen exactly once; else the script stops with exit code 1 and names it.
"""
import os
import re
import sys

T_A, T_B = 300.0, 600.0


def edit(path, pattern, repl, count, flags=re.M):
    s = open(path).read()
    new, n = re.subn(pattern, repl, s, flags=flags)
    if n != count:
        sys.exit("make_jump: %s: '%s' matched %d times, expected %d" % (path, pattern, n, count))
    open(path, "w").write(new)


def set_ic_temperatures(path):
    lines = open(path).read().split("\n")
    zones = [n for n, l in enumerate(lines) if l.strip().upper().startswith("ZONE")]
    if len(zones) != 2:
        sys.exit("make_jump: %s holds %d zones, expected 2" % (path, len(zones)))
    for z, T in zip(zones, (T_A, T_B)):
        I, J, K = (int(re.search(r"\b%s=(\d+)" % c, lines[z]).group(1)) for c in "IJK")
        first = z + 1 + 3 * I * J * K                     # one value a line: x, y, z of every node, then T of every cell
        ncell = (I - 1) * (J - 1) * (K - 1)
        for n in range(first, first + ncell):
            float(lines[n])                                # a number, or the layout is not the one assumed
            lines[n] = " %.15E" % T
    open(path, "w").write("\n".join(lines))


def main():
    d = sys.argv[1]
    ini = os.path.join(d, "input.ini")
    edit(ini, r"^iter-threshold = 20$", "iter-threshold = 1", 1)
    edit(ini, r"^sol-diter     = 20$", "sol-diter     = 1", 1)
    edit(ini, r"^\[FUSS-Darcy\]$", "[FUSS-Darcy]\nquasi-steady = true", 1)
    edit(ini, r"^smoothing-width = 5$", "smoothing-width = 5\nsdot-override = 1.0e-5", 1)
    edit(os.path.join(d, "INPUT", "pyrolysis.dat"), r"^(A\[2\]\[[123]\]) .*$", r"\1 0", 3)
    set_ic_temperatures(os.path.join(d, "INPUT", "ic.tec"))
    print("make_jump: %s: T_A %.1f K, T_B %.1f K, A = 0, quasi-steady, sdot-override 1e-5 m/s, one step" % (d, T_A, T_B))


if __name__ == "__main__":
    main()
