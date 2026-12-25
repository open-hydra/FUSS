#!/usr/bin/env python3
"""verify_dt_ladder.py -- the time-step ladders of the type-2 pressure step.

    verify_dt_ladder.py <kind> <rung dir>... [--order P] [--be-run DIR] [--tmin T] [--ref-div N] [--self-check]
                        [--steps] [--min-step-change X]

The rungs are one make_exact_case.py case (kind pressure_transient or kinetic_slab) run at successive --vnn, coarsest
first. Per rung, e = max over its field files with t >= t_min of max_i |p - p_ref|, divided by dp = p_w - p0 for
pressure_transient (only its last file: the snapshot every rung writes at the same time), in Pa for kinetic_slab
(t_min 8 s by default). The reference is the python replica's fully implicit TR-BDF2 + Newton (darcy_ref.reference)
at dt_ref = (the finest rung's largest step) / N, N = --ref-div (32), at every time any rung wrote. Pass = the order rule
of tools/conv_rule.py with p = --order (1: backward Euler, 2: tr-bdf2): the error falls on every rung and the order on
the finest pair lies in [0.8 p, 1.2 p].

--be-run DIR (a backward-Euler run of the same case) adds the validity line: the replica's backward Euler on DIR's own
step sequence (darcy_ref.be_seq) against DIR's field files. Its bound is a MEASURED FLOOR, not an a-priori one:
  pressure_transient  1e-6 dp: 3.2 x the largest of the four gaps measured on 2026-11-27 (3.080e-7 dp),
                      the round-off of the line solve (p ~ 1e5 Pa x 1e-16 x a condition ~ 4e4);
  kinetic_slab        1e-7 Pa: 28 x the largest gap measured on the source-label and conductance-lag cases (3.580e-9 Pa).
With it, the non-vacuity line: the finest rung's e must be >= 10 x the validity bound (pressure_transient), so that the
ladder measures the time error and not the replica's distance to FUSS.
--self-check also integrates the reference at dt_ref / 2 and prints the difference (the reference's own error).
--steps prints, per rung, the range of the step ratios h_n/h_(n-1) of its darcy.txt; --min-step-change X (implies
--steps) also requires max_n |h_n/h_(n-1) - 1| >= X on every rung: the condition of a deck built for steps that vary
(a property of the deck, not a tolerance on its solution).
Python 3.6, no numpy. FUSS_GATE_SELFTEST=1 empties the order band (tools/conv_rule.py).
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
import conv_rule          # noqa: E402
import darcy_ref as dr    # noqa: E402
import exact_compare as ec  # noqa: E402

FLOOR = {"pressure_transient": (1.0e-6, "dp", "3.2 x 3.080e-7 dp, the largest gap of 2026-11-27"),
         "kinetic_slab": (1.0e-7, "Pa", "28 x 3.580e-9 Pa, the largest gap of 2026-11-27")}


def rung_data(case, kind, tmin):
    snaps = ec.snapshots(case)
    if kind == "pressure_transient":
        snaps = snaps[-1:]
    out = []
    for t, f, dims, d in snaps:
        if t is None or t < tmin * (1.0 - 1.0e-12) or t <= 0.0:
            continue
        out.append((t, ec.row_i(dims, d, "p_pg")))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("kind", choices=["pressure_transient", "kinetic_slab"])
    ap.add_argument("rungs", nargs="+")
    ap.add_argument("--order", type=float, default=2.0)
    ap.add_argument("--be-run", default=None)
    ap.add_argument("--tmin", type=float, default=None)
    ap.add_argument("--ref-div", type=int, default=32)
    ap.add_argument("--self-check", action="store_true")
    ap.add_argument("--steps", action="store_true")
    ap.add_argument("--min-step-change", type=float, default=None)
    a = ap.parse_args()
    if len(a.rungs) < 2:
        sys.exit("verify_dt_ladder: at least two rungs")
    meta, sl = dr.from_case(a.rungs[0])
    if meta["kind"] != a.kind:
        sys.exit("verify_dt_ladder: %s is a %s case, not %s" % (a.rungs[0], meta["kind"], a.kind))
    tmin = a.tmin if a.tmin is not None else (8.0 if a.kind == "kinetic_slab" else 0.0)
    scale = abs(meta["pw"] - meta["p0"]) if a.kind == "pressure_transient" else 1.0
    unit = "dp" if a.kind == "pressure_transient" else "Pa"
    data, vnn = [], []
    for c in a.rungs:
        m = json.load(open(os.path.join(c, "case.json")))
        vnn.append(m["vnn"])
        data.append(rung_data(c, a.kind, tmin))
        if not data[-1]:
            sys.exit("verify_dt_ladder: %s has no field file at t >= %g" % (c, tmin))
    hmax = max(dr.darcy_steps(a.rungs[-1]))
    dt_ref = hmax / a.ref_div
    times = sorted(set(round(t, 12) for d in data for t, p in d))
    ref = dict(zip(times, dr.reference(sl, times, dt_ref)))
    label = "python replica, fully implicit TR-BDF2 + Newton at dt = %.6g s (the finest rung's largest step / %d)" % (
        dt_ref, a.ref_div)
    print("verify_dt_ladder %s: %d rungs, reference: %s" % (a.kind, len(a.rungs), label))
    if a.self_check:
        ref2 = dict(zip(times, dr.reference(sl, times, 0.5 * dt_ref)))
        sd = max(max(abs(x - y) for x, y in zip(ref[t], ref2[t])) for t in times) / scale
        print("  reference self-difference (dt vs dt/2): %.3e %s" % (sd, unit))
    errs = []
    for c, v, d in zip(a.rungs, vnn, data):
        e = max(max(abs(x - y) for x, y in zip(p, ref[round(t, 12)])) for t, p in d) / scale
        errs.append(e)
        print("  vnn %-9g files %4d (t >= %g)  steps %5d  e %.4e %s" % (v, len(d), tmin, len(dr.darcy_steps(c)), e,
                                                                       unit))
    ok, text = conv_rule.check("e [%s]" % unit, errs, [1.0 / v for v in vnn], a.order)
    print("  (order) %s  %s" % (text, "PASS" if ok else "FAIL"))
    if a.steps or a.min_step_change is not None:
        parts, sok = [], True
        for c, v in zip(a.rungs, vnn):
            h = dr.darcy_steps(c)
            rr = [y / x for x, y in zip(h[:-1], h[1:])]
            if not rr:
                sys.exit("verify_dt_ladder: %s has fewer than two steps" % c)
            dev = max(abs(x - 1.0) for x in rr)
            parts.append("vnn %g [%.6f, %.6f]" % (v, min(rr), max(rr)))
            if a.min_step_change is not None and not dev >= a.min_step_change:
                sok = False
        if a.min_step_change is None:
            print("  (steps) h_n/h_(n-1) per rung: %s" % "; ".join(parts))
        else:
            print("  (steps) h_n/h_(n-1) per rung: %s; max |h_n/h_(n-1) - 1| >= %g on every rung (the deck's "
                  "condition)  %s" % ("; ".join(parts), a.min_step_change, "PASS" if sok else "FAIL"))
            ok = ok and sok
    if a.be_run:
        bound, bunit, why = FLOOR[a.kind]
        # the replica's backward Euler on the forcing the run read (a moving p_w: its face table, interpolated as the
        # solver does; the order above is measured against the exact p_w(t))
        be = dr.be_seq(dr.from_case(a.be_run, table=True)[1], dr.darcy_steps(a.be_run))
        gap, files, hit = 0.0, rung_data(a.be_run, a.kind, tmin), 0
        for t, p in files:
            k = round(t, 9)
            if k in be:
                hit += 1
                gap = max(gap, max(abs(x - y) for x, y in zip(p, be[k])))
        gap /= scale
        vok = gap <= bound and hit == len(files)
        print("  (validity) replica backward Euler on %s's own steps vs FUSS (%d of %d files at a replica step): "
              "%.3e %s <= %.0e %s (measured floor: %s)  %s" % (os.path.basename(os.path.normpath(a.be_run)), hit,
                                                               len(files), gap, bunit, bound, bunit, why,
                                                               "PASS" if vok else "FAIL"))
        ok = ok and vok
        if a.kind == "pressure_transient":
            nok = errs[-1] >= 10.0 * bound
            print("  (non-vacuity) finest e %.3e dp >= 10 x %.0e dp  %s" % (errs[-1], bound, "PASS" if nok else "FAIL"))
            ok = ok and nok
    print("verify_dt_ladder: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
