#!/usr/bin/env python3
# budget_restart.py <straight run> <restarted run>: the gas totals of OUTPUT/energy-budget.txt across a restart.
# The file's Q_* columns count from the start of each run (its header), so the restarted run must start M_gas_out at
# exactly 0 at the restart time, and its value at the end must equal the straight run's end value minus its value at
# the restart time, within the round-off of the two accumulations (bound below, from the code; nothing measured).
#
# Why M_gas_out alone. Each block accumulates its total per Runge-Kutta stage, a = RK_stage(a, a_n, r) with the
# stage coefficients 1, 1/4, 2/3 (Lib_RK): a1 = a + r1, a2 = a + ((a1 - a) + r2)/4, a3 = a + 2/3 ((a2 - a) + r3).
# Its round-off depends on the block's own accumulator and on the stage sums r1..r3, which the file does not carry
# (it holds the sum over the blocks at the step ends). For M_gas_out on this deck both are known: the open-face mass
# flux is set once per step by the pressure solve, so r1 = r2 = r3 = r, and only block 1 has an open face (a 307
# face; no open-bc-types key), so block 2 adds an exact 0 and the file prints block 1's accumulator to 17 digits.
# Q_out and Q_gas_out are not bounded this way: their stage sums change from stage to stage and Q_out's block
# values can cancel across the block connection. Q_src is 0 in this deck.
#
# The bound. One step in exact arithmetic adds r (2/3 (r/2 + r)). In floating point (unit round-off u = 2^-53) its
# deviation from that is at most u (1 + 2/3 + 1/6) (|a| + |r|) from the three accumulator roundings and
# u (1 + 2/3 (3/2 + 1/2) + 1/6 (2 + 1)) |r| = 17/6 u |r| from the increments, so
# |dev| <= 11/6 u |a| + 14/3 u |r|. The two runs add the same r at each step (their states are bit-identical: the
# other files are compared byte for byte), so, summing over the steps after the restart (the sums telescope exactly),
# |(S_end - S_rst) - R_end| <= sum_k [11/6 u (|S_k| + |R_k|) + 28/3 u |r_k|], with |r_k| <= (|S_(k+1) - S_k| +
# 11/6 u |S_k|) / (1 - 14/3 u) from the straight run's own rows. A factor 1.01 covers the O(u^2) terms and the
# bound's own arithmetic. The difference itself is computed exactly (fractions). Python 3.6. Exit 1 on a failure.
import os
import re
import sys
from fractions import Fraction

U = 2.0 ** -53


def rows(run):
    out = []
    for line in open(os.path.join(run, "OUTPUT", "energy-budget.txt")):
        if line.strip() and not line.startswith("#"):
            out.append([float(x) for x in line.split()])
    return out


def deck_facts(run):
    """the faults of the deck facts the bound rests on: no open-bc-types key, the ablating faces on block 1 only"""
    bad = []
    if re.search(r"^\s*open-bc-types\s*=", open(os.path.join(run, "input.ini")).read(), re.M):
        bad.append("input.ini sets open-bc-types")
    blocks = set()
    for line in open(os.path.join(run, "INPUT", "bc.txt")):
        t = line.split()
        if len(t) == 6 and all(x.isdigit() for x in t) and t[5] in ("306", "307"):
            blocks.add(int(t[0]))
    if blocks != {1}:
        bad.append("ablating faces on blocks %s, not on block 1 alone" % sorted(blocks))
    return bad


def main(straight, restarted):
    a, b = rows(straight), rows(restarted)
    bad = deck_facts(restarted)
    tb = [r[0] for r in b]
    rst = [k for k in range(1, len(tb)) if tb[k] == tb[k - 1]]
    if len(rst) != 1:
        print("budget: %d repeated times in the restarted file (want 1, the restart time)" % len(rst))
        return 1
    k0 = rst[0]
    after = b[k0:]                                   # the restarted run's rows: the restart time, then every step
    ta = [r[0] for r in a]
    if after[0][0] not in ta or ta[ta.index(after[0][0]):] != [r[0] for r in after]:
        print("budget: the restarted run's times are not the straight run's from the restart on")
        return 1
    S = [r[5] for r in a[ta.index(after[0][0]):]]
    R = [r[5] for r in after]
    if R[0] != 0.0:
        bad.append("M_gas_out at the restart time is %r, not 0" % R[0])
    bound = 0.0
    for k in range(len(S) - 1):
        rk = (abs(S[k + 1] - S[k]) + 11.0 / 6.0 * U * abs(S[k])) / (1.0 - 14.0 / 3.0 * U)
        bound += 11.0 / 6.0 * U * (abs(S[k]) + abs(R[k])) + 28.0 / 3.0 * U * rk
    bound *= 1.01
    diff = abs(float((Fraction(S[-1]) - Fraction(S[0])) - Fraction(R[-1])))
    if not diff <= bound:                            # NaN-safe: a NaN fails
        bad.append("|(S_end - S_rst) - R_end| = %.3e > %.3e" % (diff, bound))
    if not abs(R[-1]) > 1.0e6 * bound:
        bad.append("vacuous: |R_end| %.3e is not far above the bound %.3e" % (abs(R[-1]), bound))
    print("budget: M_gas_out over %d steps after the restart: straight %.17g - %.17g, restarted %.17g; "
          "|difference| %.3e %s %.3e (round-off bound)%s" % (
              len(S) - 1, S[-1], S[0], R[-1], diff, "<=" if diff <= bound else ">", bound,
              "" if not bad else " -- " + "; ".join(bad)))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
