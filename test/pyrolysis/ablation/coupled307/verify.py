#!/usr/bin/env python3
"""
Plan 08 section 3.5 (ii), FUSS standalone: the coupled ablating wall BC 307 with its exchange values from the TEST ONLY
coupled-env-file must reproduce BC 306 with lambda 0 and the same values as its env table, byte for byte -- one SEB
routine, two input paths; equal table rows interpolate to the row value exactly.

    python3 verify.py RUN307_DIR RUN306_DIR

Compares every file of OUTPUT/ (field files, seb.txt, wall files, bc306-state.dat, energy-budget.txt, darcy.txt, the
probes); the two runs must also write the same set of files. bc306-state.dat is compared row by row: under
time-scheme = tr-bdf2 a 307 face's row carries its exchange history after the 306 run's values (nwh pw_1 pw_2 t_1 t_2:
how many exchange values it holds, the last two, their times), which a 306 face does not have. Its shared values must
be the 306 row's text byte for byte, and the history is checked: with the deck's constant wall pressure, nwh is the
count the steps imply (min(steps, 2)), the held pressures equal that pressure to the bit and the times are the last
step-end times of OUTPUT/darcy.txt. Without tr-bdf2 the file must be identical. Exit 0 on PASS, 1 on FAIL.
FUSS_GATE_SELFTEST=1 is applied by the gate to the run307 input (h_r 1.5000001e6 in env307.dat), which must FAIL.
Python 3.6.
"""
import filecmp
import os
import sys


def ini_value(run, section, key):
    """the value of `key` in section [section] of the run's input.ini (comments stripped), or None"""
    sec = None
    for line in open(os.path.join(run, "input.ini")):
        line = line.split(";", 1)[0].strip()
        if line.startswith("[") and line.endswith("]"):
            sec = line[1:-1].strip()
            continue
        t = line.split("=", 1)
        if sec == section and len(t) == 2 and t[0].strip() == key:
            return t[1].strip()
    return None


def wall_pressure(run):
    """the one p_w of the run's coupled-env-file (column 2 of every row), or None when it is not constant"""
    name = ini_value(run, "FUSS-Ablation", "coupled-env-file")
    vals = set()
    for line in open(os.path.join(run, "INPUT", name)):
        tok = line.split("//", 1)[0].split()
        if len(tok) >= 2:
            vals.add(float(tok[1]))
    return vals.pop() if len(vals) == 1 else None


def step_times(run, b):
    """the step-end times of block b in OUTPUT/darcy.txt (one row per step and block), in order"""
    out = []
    for line in open(os.path.join(run, "OUTPUT", "darcy.txt")):
        tok = line.split()
        if tok and not tok[0].startswith("#") and int(tok[2]) == b:
            out.append(float(tok[1]))
    return out


def history_bad(run, tok):
    """the faults of a 307 row's history (tok: its 5 extra tokens), [] if none"""
    b = int(tok[0])
    nwh, pw1, pw2, t1, t2 = (float(v) for v in tok[-5:])
    pw, ts = wall_pressure(run), step_times(run, b)
    bad = []
    if pw is None:
        return ["the deck's wall pressure is not constant: no history to check against"]
    if nwh != min(len(ts), 2):
        bad.append("nwh %r, the %d steps imply %d" % (nwh, len(ts), min(len(ts), 2)))
    if nwh >= 1 and (pw2 != pw or t2 != ts[-1]):
        bad.append("last value %r at %r, want %r at the last step end %r" % (pw2, t2, pw, ts[-1]))
    if nwh >= 2 and (pw1 != pw or t1 != ts[-2]):
        bad.append("previous value %r at %r, want %r at %r" % (pw1, t1, pw, ts[-2]))
    return bad


def state_rows(f307, f306, run307, trbdf2):
    """(rows checked, faults) of bc306-state.dat: the same lines, a 307 row of a tr-bdf2 run being the 306 row's text
    followed by exactly 5 more values, which history_bad checks"""
    la, lb = open(f307).read().split("\n"), open(f306).read().split("\n")
    if len(la) != len(lb):
        return 0, ["%d lines against %d" % (len(la), len(lb))]
    n, bad = 0, []
    for k, (x, y) in enumerate(zip(la, lb), 1):
        if x == y:
            continue
        extra = x[len(y):].split() if x.startswith(y) else []
        if not (trbdf2 and not y.lstrip().startswith("#") and len(extra) == 5):
            bad.append("line %d differs beyond a history" % k)
            continue
        n += 1
        bad += ["line %d: %s" % (k, m) for m in history_bad(run307, y.split()[:5] + extra)]
    return n, bad


def main():
    a, b = (os.path.join(os.path.abspath(d), "OUTPUT") for d in sys.argv[1:3])
    fa, fb = sorted(os.listdir(a)), sorted(os.listdir(b))
    bad = []
    if fa != fb:
        bad.append("file sets differ: only 307 %s, only 306 %s" % (sorted(set(fa) - set(fb)), sorted(set(fb) - set(fa))))
    same = [f for f in fa if f in fb and filecmp.cmp(os.path.join(a, f), os.path.join(b, f), shallow=False)]
    nhist = 0
    if "bc306-state.dat" in fa and "bc306-state.dat" in fb and "bc306-state.dat" not in same:
        run307 = os.path.dirname(a)
        nhist, hbad = state_rows(os.path.join(a, "bc306-state.dat"), os.path.join(b, "bc306-state.dat"), run307,
                                 ini_value(run307, "FUSS-Darcy", "time-scheme") == "tr-bdf2")
        if hbad:
            bad.append("bc306-state.dat: " + "; ".join(hbad))
        elif nhist:
            same.append("bc306-state.dat")
    diff = [f for f in fa if f in fb and f not in same]
    if diff:
        bad.append("differ: " + " ".join(diff))
    for need in ("seb.txt", "field.tec", "bc306-state.dat"):
        if need not in fa:
            bad.append("missing " + need)
    print("coupled307: %d of %d files identical%s%s" % (
        len(same), len(fa), (" (bc306-state.dat: the shared values; %d 307 rows' exchange history checked)" % nhist)
        if nhist and "bc306-state.dat" in same else "", "" if not bad else " -- " + "; ".join(bad)))
    print("PASS" if not bad else "FAIL")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
