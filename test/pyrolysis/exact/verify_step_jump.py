#!/usr/bin/env python3
"""verify_step_jump.py -- the tr-bdf2 pressure step across one step-size jump (gate darcy_trbdf2_step_jump).

    verify_step_jump.py <ref> <ref check> <rung dir>... [--window W] [--order P]

Each rung is darcy/heated0d_type2 (the temperature moving under qvol) run to t_r ~ 1.5 s at vnn v, then restarted
(newrun = false) at vnn 2 v with one output per step: the step doubles once, as when a coupler sets FUSS's step. The
rungs come coarsest first (v halved from one to the next); each keeps its first leg's last solution as leg1_field.tec,
whose SOLUTIONTIME is t_r. e = max over the rung's outputs in (t_r, t_r + W] (W = 0.02 s) of max_i |p_pg - p_ref|, the
reference cubic in time over its own outputs (one per step, its time step far below the rungs'). Pass = the order rule
of tools/conv_rule.py with p = --order (2), and:
  validity     max |p_check - p_ref| over the window, at the check's outputs, <= 0.1 x the finest rung's e: the
               reference is the same deck at a step half the check's; for a reference converging at order >= 1 its own
               error is at most that difference, a tenth of the finest e (a margin chosen, not measured). What
               the tenth buys: each e moves by at most the reference's error, so the finest pair's order moves
               by at most log2((1 + 0.1/3) / 0.9) = 0.2 (e_coarse >= 3 e_finest in the band), half of the
               band's 0.2 p on either side;
  non-vacuity  on every rung the step ratio h_n/h_(n-1) at the restart in [1.9, 2.1] (the jump took place).
On this deck the reference's floor is round-off, not its step (two references differ by 2.5e-7 Pa whatever their
steps): the validity line then asks the finest rung's error to stand ten times above that floor.
Python 3.6, no numpy. FUSS_GATE_SELFTEST=1 empties the order band (tools/conv_rule.py).
"""
import argparse
import bisect
import glob
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
import conv_rule            # noqa: E402
import darcy_tools as dt    # noqa: E402


def outputs(case, t_lo=-1.0e300, t_hi=1.0e300):
    """[(t, [p_pg per cell])] of every OUTPUT/field*.tec of case with t_lo < t <= t_hi, by time (one per time)"""
    out = {}
    for f in glob.glob(os.path.join(case, "OUTPUT", "field*.tec")):
        dims, t, d = dt.read_tec(f)
        if t is not None and t_lo < t <= t_hi:
            out[t] = list(d["p_pg"])
    return sorted(out.items())


def interp(ref, t):
    """the reference at t, cubic in time through the four outputs around it"""
    ts = [r[0] for r in ref]
    k = bisect.bisect_left(ts, t)
    lo = max(0, min(k - 2, len(ts) - 4))
    if len(ts) < 4 or not ts[lo] <= t <= ts[lo + 3]:
        sys.exit("verify_step_jump: the reference does not cover t = %r" % t)
    idx = range(lo, lo + 4)
    out = [0.0] * len(ref[0][1])
    for a in idx:
        w = 1.0
        for b in idx:
            if b != a:
                w *= (t - ts[b]) / (ts[a] - ts[b])
        for i in range(len(out)):
            out[i] += w * ref[a][1][i]
    return out


def step_ratio(case, t_r):
    """h_n/h_(n-1) at the restart: the first step after t_r over the last one up to it (darcy.txt's step ends)"""
    ts = []
    for line in open(os.path.join(case, "OUTPUT", "darcy.txt")):
        s = line.split()
        if s and not s[0].startswith("#"):
            t = float(s[1])
            if not ts or t != ts[-1]:
                ts.append(t)
    k = next((n for n, t in enumerate(ts) if t > t_r * (1.0 + 1.0e-12)), None)
    if k is None or k < 2:
        return float("nan")
    return (ts[k] - ts[k - 1]) / (ts[k - 1] - ts[k - 2])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("check")
    ap.add_argument("rungs", nargs="+")
    ap.add_argument("--window", type=float, default=0.02)
    ap.add_argument("--order", type=float, default=2.0)
    a = ap.parse_args()
    if len(a.rungs) < 2:
        sys.exit("verify_step_jump: at least two rungs")
    W, ok = a.window, True
    tr = [dt.read_tec(os.path.join(c, "leg1_field.tec"))[1] for c in a.rungs]
    ref = outputs(a.ref, min(tr) - 0.01, max(tr) + W + 0.01)
    if not ref:
        sys.exit("verify_step_jump: the reference has no output near the jump")
    errs, rat, nout = [], [], []
    for c, t_r in zip(a.rungs, tr):
        outs = outputs(c, t_r, t_r + W)
        if not outs:
            sys.exit("verify_step_jump: %s has no output in (t_r, t_r + W]" % c)
        errs.append(max(max(abs(x - y) for x, y in zip(p, interp(ref, t))) for t, p in outs))
        rat.append(step_ratio(c, t_r))
        nout.append(len(outs))
    print("verify_step_jump: %d rungs, restarts at t_r %s s, outputs in (t_r, t_r + %g s] %s" % (
        len(a.rungs), " ".join("%.6f" % t for t in tr), W, " ".join(str(n) for n in nout)))
    good, text = conv_rule.check("e [Pa]", errs, [2.0 ** n for n in range(len(errs))], a.order)
    ok = ok and good
    print("  (order) %s  %s" % (text, "PASS" if good else "FAIL"))
    chk = outputs(a.check, min(tr), max(tr) + W)
    sd = max(max(abs(x - y) for x, y in zip(p, interp(ref, t))) for t, p in chk) if chk else float("nan")
    good = sd <= 0.1 * errs[-1]
    ok = ok and good
    print("  (validity) max |p_check - p_ref| over %d outputs of the window %.3e Pa <= 0.1 x the finest e = %.3e Pa  %s"
          % (len(chk), sd, 0.1 * errs[-1], "PASS" if good else "FAIL"))
    good = all(1.9 <= r <= 2.1 for r in rat)
    ok = ok and good
    print("  (jump) h_n/h_(n-1) at the restart per rung %s in [1.9, 2.1]  %s" % (
        " ".join("%.4f" % r for r in rat), "PASS" if good else "FAIL"))
    print("verify_step_jump: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
