#!/bin/bash
# memgate_rule_check.sh WORKDIR: the rerun rule of test/run_memory_gate.sh on stand-in runs. Each scenario is a set of
# poller files (pm.<rank>, hwm.<rank>, thp.<rank>) for every run the gate makes, built from the model's legs at a
# state of test/memory-bounds.txt (its code state unless the scenario names one): the twins at a floor of 20 MiB (their
# three runs 0.02 MiB apart), every case rank at that floor plus its model (brackets 0.05 MiB wide), and the
# scenario's own changes. The gate runs on them with FUSS_MEMGATE_STANDIN (no solver, no MPI) and its output is
# compared with the outcome written below before any run: the exit status, the failing legs, the case runs added
# ("more" lines), the twin runs made again ("again" lines), the counts of the last line, the selftest's verdict, and
# texts that named legs (their lines and the lines below them), their selftest lines or the log must hold. One line
# per scenario; exit 0 only when every scenario goes as predicted. Run by test/run_memory_gate.sh before it measures.
set -u
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
W=${1:?usage: memgate_rule_check.sh WORKDIR}
rm -rf "$W"; mkdir -p "$W" || exit 1
STATE=$(sed -n 's/^# code-state = \([a-z+-]*\)$/\1/p' "$ROOT/test/memory-bounds.txt")
python3 -I "$ROOT/test/tools/memmodel.py" --gate "$STATE" > "$W/legs.model" || { echo "FAIL  memmodel.py --gate $STATE"; exit 1; }
python3 -I - "$W" "$ROOT/test/memory-bounds.txt" "$STATE" <<'PY' || { echo "FAIL  the stand-in runs could not be written"; exit 1; }
import json, os, statistics, sys
W, bounds_file, code_state = sys.argv[1], sys.argv[2], sys.argv[3]

# The outcomes, written before any run. counts = (legs graded on more than one case run, runs added above the band,
# runs added for a run not judged, twin runs made again); has: leg -> text of its lines, "SELFTEST <leg>" -> text of
# its selftest line, "log" -> text anywhere; lacks: leg -> text its lines must not hold; @RED names the leg of the
# largest margin between the selftest's states.
PREDICT = [
 ("baseline", "every leg at its model: passes on one case run each", dict(rc=0, fail=[], more=0, again=0, counts=(0, 0, 0, 0), has={"gate3d N=8 root": "runs: 1;"})),
 ("one-high", "one high case run (+6 MiB at root, gatet2 at 8 ranks): passes on 2 runs, the minima printed", dict(rc=0, fail=[], more=1, again=0, counts=(2, 1, 0, 0), has={"gatet2 N=8 root": "runs: 2 (run 2: rank 0 (root) above the band by", "gatet2 N=8 other": "graded, each rank's minima over run(s) 1, 2"})),
 ("excess", "5 MiB planted at root in every run of gate3d at 8 ranks: fails after 3 case runs", dict(rc=1, fail=["gate3d N=8 root"], more=2, again=0, counts=(2, 2, 0, 0), has={"gate3d N=8 root": "runs: 3 ("})),
 ("deficit", "a model term 5 MiB too large (gate3d at 1 rank, every run 5 MiB below): fails on the lower edge, no run added", dict(rc=1, fail=["gate3d N=1 root"], more=0, again=0, counts=(0, 0, 0, 0), has={"gate3d N=1 root": "runs: 1;"})),
 ("ranks-apart", "rank 0 high in run 1, rank 3 in run 2 (gate3d at 8 ranks): each rank's own minimum, passes on 2 runs", dict(rc=0, fail=[], more=1, again=0, counts=(2, 1, 0, 0), has={"gate3d N=8 other": "rank 3 [", "gate3d N=8 root": "runs: 2 ("})),
 ("ranks-in-turn", "ranks 3, 5, 6 of the class other high in runs 1, 2, 3 (gate2d at 8 ranks): passes on 2 runs", dict(rc=0, fail=[], more=1, again=0, counts=(2, 1, 0, 0), has={"gate2d N=8 other": "runs: 2 (run 2: rank 3 (other) above the band by"})),
 ("rank-every-run", "rank 3 high in every run (gate2d at 8 ranks): fails after 3 case runs", dict(rc=1, fail=["gate2d N=8 other"], more=2, again=0, counts=(2, 2, 0, 0), has={"gate2d N=8 other": "runs: 3 ("})),
 ("selftest-no-run", "a selftest on runs of an earlier state: its predicted-RED legs add no run, SELFTEST PASS", dict(rc=0, fail=[], more=0, again=0, counts=(0, 0, 0, 0), selftest="PASS", has={"SELFTEST @RED": "RED as predicted", "@RED": "runs: 1;"})),
 ("selftest-repeated", "the same with one high run of the leg of the largest margin: a run added, judged RED on its minima", dict(rc=0, fail=[], more=1, again=0, counts=(-1, 1, 0, 0), selftest="PASS", has={"SELFTEST @RED": "RED as predicted", "@RED": "runs: 2 ("})),
 ("never-judged", "every run of gate3d at 8 ranks not judged at root (bracket 3 MiB wide): fails as not judged after 3 runs", dict(rc=1, fail=["gate3d N=8 root"], more=2, again=0, counts=(2, 0, 2, 0), has={"gate3d N=8 root": "NOT JUDGED (no run of the leg can be judged"})),
 ("high-then-unjudged", "a high run, then two runs not judged (gate3d at 8 ranks, root): fails on the high one", dict(rc=1, fail=["gate3d N=8 root"], more=2, again=0, counts=(2, 2, 0, 0), has={"gate3d N=8 root": "left out, not judged here: run(s) 2, 3"})),
 ("across-edge", "a bracket across the upper edge (0.2 MiB below it to 0.3 above, gatet2 at 1 rank): a run added, passes", dict(rc=0, fail=[], more=1, again=0, counts=(1, 1, 0, 0), has={"gatet2 N=1 root": "runs: 2 (run 2: rank 0 (root) above the band by 0.3"})),
 ("one-class-unjudged", "a high root run, then a run whose class other is not judged (gatet2 at 8 ranks): left out of other only, passes", dict(rc=0, fail=[], more=1, again=0, counts=(2, 1, 0, 0), has={"gatet2 N=8 other": "left out, not judged here: run(s) 2", "gatet2 N=8 root": "graded, each rank's minima over run(s) 1, 2"})),
 ("low-unjudged", "a run 3 MiB wide wholly below the band, the leg's only run (gate3d at 1 rank): fails as below the band, not as not judged; no run added", dict(rc=1, fail=["gate3d N=1 root"], more=0, again=0, counts=(0, 0, 0, 0), has={"gate3d N=1 root": ": run 1 below the band (not judged for its width, its upper end below the edge)"}, lacks={"gate3d N=1 root": "NOT JUDGED"})),
 ("low-with-judged", "the same at root beside a high rank 3 (gate3d at 8 ranks): a run added for other, root fails on run 1", dict(rc=1, fail=["gate3d N=8 root"], more=1, again=0, counts=(2, 1, 0, 0), has={"gate3d N=8 root": ": run 1 below the band (not judged for its width", "gate3d N=8 other": "runs: 2 (run 2: rank 3 (other) above the band by"})),
 ("low-fell", "a run below the band whose shared pages fell before its exit (gate3d at 1 rank): its bounds void, a run added, passes", dict(rc=0, fail=[], more=1, again=0, counts=(1, 0, 1, 0), has={"gate3d N=1 root": "runs: 2 (run 2: root not judged in run(s) 1"})),
 ("wide-across-lower", "a run 4 MiB wide across the lower edge (gate3d at 1 rank): not below the band, a run added, passes", dict(rc=0, fail=[], more=1, again=0, counts=(1, 0, 1, 0), has={"gate3d N=1 root": "runs: 2 (run 2: root not judged in run(s) 1"})),
 ("ends-apart", "class other's ends from two ranks (gate3d at 8 ranks: rank 4 highest lower end, inside; rank 2 0.3 MiB above the upper edge): a run added, passes", dict(rc=0, fail=[], more=1, again=0, counts=(2, 1, 0, 0), has={"gate3d N=8 other": "runs: 2 (run 2: rank 2 (other) above the band by 0.3"})),
 ("not-judged", "a case run not judged (root's bracket 3 MiB wide, gate3d at 8 ranks): a run added, passes on it", dict(rc=0, fail=[], more=1, again=0, counts=(2, 0, 1, 0), has={"gate3d N=8 root": "runs: 2 (run 2: root not judged in run(s) 1"})),
 ("budget", "not judged, then two high runs (gate2d at 8 ranks, root): no fourth run, fails", dict(rc=1, fail=["gate2d N=8 root"], more=2, again=0, counts=(2, 1, 1, 0), has={"gate2d N=8 root": "runs: 3 ("})),
 ("twin-high", "one high twin run (+2.5 MiB at root, twt2 at 8 ranks): the spread check makes it again, passes", dict(rc=0, fail=[], more=0, again=1, counts=(0, 0, 0, 1), has={"gatet2 N=8 root": "twin runs made again 1"})),
 ("twin-two-high", "two high twin runs of three (+2.5 MiB at root, twt2 at 8 ranks): both made again in turn, passes", dict(rc=0, fail=[], more=0, again=2, counts=(0, 0, 0, 2), has={"gatet2 N=8 root": "twin runs made again 2"})),
 ("twin-stays-high", "a twin run high in every making (+2.5 MiB at root, twt2 at 8 ranks): made again twice, still spread, fails", dict(rc=1, fail=[], more=0, again=2, counts=(0, 0, 0, 2), has={"log": "the twin's three runs spread by"})),
 ("twin-unjudged", "a twin run not judged, its bracket 2 MiB wide below an upper end in place (twt2 at 1 rank): made again, passes", dict(rc=0, fail=[], more=0, again=1, counts=(0, 0, 0, 1), has={"gatet2 N=1 root": "twin runs made again 1"})),
 ("twins-high", "three high twin runs (+5 MiB at root, tw2d at 1 rank): fails on the lower edge, no run added", dict(rc=1, fail=["gate2d N=1 root"], more=0, again=0, counts=(0, 0, 0, 0), has={"gate2d N=1 root": "runs: 1;"})),
]
# the inputs: scenario -> (state of the runs, the gate's extra options, {run: {class or rank<r>: change}}); a run is
# <case>.m<N>.<tag>.<making> or <case>.m<N>.default (every run and making not named); a change is (MiB added to lo,
# MiB added to hi), ("edge", lo, hi) for a bracket placed against the upper edge of the leg's band, or ("fell", MiB
# added to lo, to hi) for a rank whose shared pages fell before its exit reading
HIGH, WIDE = (6.0, 6.0), (0.0, 3.0)
EARLY, LATER = "baseline", "local-frees"        # the selftest's states: runs of the first graded against the second
INPUT = {
 "baseline": (None, [], {}),
 "one-high": (None, [], {"gatet2.m8.1.1": {"root": HIGH}}),
 "excess": (None, [], {"gate3d.m8.default": {"root": (5.0, 5.0)}}),
 "deficit": (None, [], {"gate3d.m1.default": {"root": (-5.0, -5.0)}}),
 "ranks-apart": (None, [], {"gate3d.m8.1.1": {"rank0": HIGH}, "gate3d.m8.2.1": {"rank3": HIGH}}),
 "ranks-in-turn": (None, [], {"gate2d.m8.1.1": {"rank3": HIGH}, "gate2d.m8.2.1": {"rank5": HIGH}, "gate2d.m8.3.1": {"rank6": HIGH}}),
 "rank-every-run": (None, [], {"gate2d.m8.default": {"rank3": (5.0, 5.0)}}),
 "selftest-no-run": (EARLY, ["-B", EARLY, "-S", LATER], {}),
 "selftest-repeated": (EARLY, ["-B", EARLY, "-S", LATER], {"@RED.1.1": {"@CLASS": HIGH}}),
 "never-judged": (None, [], {"gate3d.m8.default": {"root": WIDE}}),
 "high-then-unjudged": (None, [], {"gate3d.m8.1.1": {"root": HIGH}, "gate3d.m8.2.1": {"root": WIDE}, "gate3d.m8.3.1": {"root": WIDE}}),
 "across-edge": (None, [], {"gatet2.m1.1.1": {"root": ("edge", -0.2, 0.3)}}),
 "one-class-unjudged": (None, [], {"gatet2.m8.1.1": {"root": HIGH}, "gatet2.m8.2.1": {"rank2": WIDE}}),
 "low-unjudged": (None, [], {"gate3d.m1.1.1": {"root": (-10.0, -7.0)}}),
 "low-with-judged": (None, [], {"gate3d.m8.1.1": {"root": (-10.0, -7.0), "rank3": HIGH}}),
 "low-fell": (None, [], {"gate3d.m1.1.1": {"root": ("fell", -10.0, -10.0)}}),
 "wide-across-lower": (None, [], {"gate3d.m1.1.1": {"root": (-6.0, -2.0)}}),
 "ends-apart": (None, [], {"gate3d.m8.1.1": {"rank4": ("edge", -0.5, -0.45), "rank2": ("edge", -0.9, 0.3)}}),
 "not-judged": (None, [], {"gate3d.m8.1.1": {"root": WIDE}}),
 "budget": (None, [], {"gate2d.m8.1.1": {"root": WIDE}, "gate2d.m8.2.1": {"root": HIGH}, "gate2d.m8.3.1": {"root": HIGH}}),
 "twin-high": (None, [], {"twt2.m8.2.1": {"root": (2.5, 2.5)}}),
 "twin-two-high": (None, [], {"twt2.m8.2.1": {"root": (2.5, 2.5)}, "twt2.m8.3.1": {"root": (2.5, 2.5)}}),
 "twin-stays-high": (None, [], dict(("twt2.m8.2.%d" % m, {"root": (2.5, 2.5)}) for m in (1, 2, 3))),
 "twin-unjudged": (None, [], {"twt2.m1.2.1": {"root": (-2.0, 0.0)}}),
 "twins-high": (None, [], dict(("tw2d.m1.%s" % t, {"root": (5.0, 5.0)}) for t in ("1.1", "2.1", "3.1", "default"))),
}
assert [p[0] for p in PREDICT] == list(INPUT), "every scenario predicted and given its inputs, in one order"

F0, WIDTH, TSTEP, U, PAGE = 20.0, 0.05, 0.02, 4.0, 4.0 / 1024.0    # MiB
CASES = ("gate2d", "gatet2", "gate3d", "gater2")
TWIN = {"gate2d": "tw2d", "gatet2": "twt2", "gate3d": "tw3d", "gater2": "twr2"}
model, nmm = {}, {}
for l in open(os.path.join(W, "legs.model")):
    c, n, cl, s, v, g = l.split()
    model[(c, int(n), cl, s)] = float(v); nmm[(c, int(n), cl, s)] = int(g)
bounds = {}
for l in open(bounds_file):                          # the cases' bands are drawn on the committed bounds
    if l.startswith("#") or not l.strip(): continue
    c, n, cl, v, s = l.split()
    bounds[(c, int(n), cl, s)] = float(v)
def live(c, n, cl, s): return bounds[(c, n, cl, s)] if c in CASES else model[(c, n, cl, s)]
k = lambda x: int(round(x * 1024))                   # MiB -> KiB as the poller writes them
def upper_edge(c, n, cl, s):
    """the upper edge of the leg's band with no other change: F_hi (the twin's middle run) + live + 4 KiB per block of
    the model's middle sizes + the twins' spread at N + U"""
    tw = TWIN[c]
    his = [(k(F0 + TSTEP * i + model[(tw, n, cl, s)]) + k(WIDTH)) / 1024.0 for i in range(3)]
    f_hi = statistics.median(his) - model[(tw, n, cl, s)]
    return f_hi + live(c, n, cl, s) + PAGE * nmm[(c, n, cl, s)] + (TSTEP * 2) + U
def write(d, c, n, base, change, s):
    """the poller files of one run of c at n ranks in state s: rank 0 is root, ranks 1.. the class other"""
    os.makedirs(d)
    for r in range(n):
        cl = "root" if r == 0 else "other"
        ch = change.get("rank%d" % r, change.get(cl, (0.0, 0.0))); fell = 0
        if ch[0] == "fell": fell, ch = 1, ch[1:]
        if ch[0] == "edge":
            b = upper_edge(c, n, cl, s); lo, hi = b + ch[1], b + ch[2]
        else:
            lo = F0 + base + live(c, n, cl, s) + ch[0]; hi = lo + WIDTH + ch[1] - ch[0]
        open(os.path.join(d, "pm.%d" % r), "w").write(
            "lo=%d hi=%d width=%d shm=2048 fell=%d fell_exit=0 tail=0 polls=200 gap_ms=3.0 exit=1 traced=1 hwm_exit=%d "
            "thp=0 mmap=65536 trim=65536\n" % (k(lo), k(hi), k(hi) - k(lo), fell, k(hi) + 2048))
        open(os.path.join(d, "hwm.%d" % r), "w").write("%d\n" % (k(hi) + 2048))
        open(os.path.join(d, "thp.%d" % r), "w").write("THP_enabled:\t0\n")
# the leg of the largest margin between the selftest's two states (the one a later state frees the most of)
red = max(((c, n, cl) for (c, n, cl, s) in bounds if s == EARLY and (c, n, cl, LATER) in bounds),
          key=lambda x: (bounds[x + (EARLY,)] - bounds[x + (LATER,)], x))
RED = "%s N=%d %s" % red
for name, what, expect in PREDICT:
    state, args, changes = INPUT[name]
    state = state or code_state
    changes = dict((r.replace("@RED", "%s.m%d" % red[:2]), dict((t.replace("@CLASS", red[2]), v) for t, v in ch.items()))
                   for r, ch in changes.items())
    d = os.path.join(W, name, "in")
    for c in CASES:
        for n in (1, 8):
            write(os.path.join(d, "%s.m%d.default" % (c, n)), c, n, 0.0, changes.get("%s.m%d.default" % (c, n), {}), state)
            tw = TWIN[c]
            for t in (1, 2, 3):
                write(os.path.join(d, "%s.m%d.%d.1" % (tw, n, t)), tw, n, TSTEP * (t - 1), changes.get("%s.m%d.%d.1" % (tw, n, t), {}), state)
            write(os.path.join(d, "%s.m%d.default" % (tw, n)), tw, n, TSTEP, changes.get("%s.m%d.default" % (tw, n), {}), state)
    for r, ch in changes.items():                    # the other makings named apart
        if r.endswith(".default") or os.path.exists(os.path.join(d, r)): continue
        c, n, t = r.split(".")[0], int(r.split(".")[1][1:]), int(r.split(".")[2])
        write(os.path.join(d, r), c, n, TSTEP * (t - 1) if c not in CASES else 0.0, ch, state)
    has = dict((x.replace("@RED", RED), v) for x, v in expect["has"].items())
    json.dump(dict(what=what, **dict(expect, has=has)), open(os.path.join(W, name, "expect.json"), "w"))
    open(os.path.join(W, name, "args"), "w").write(" ".join(args) + "\n")
open(os.path.join(W, "scenarios"), "w").write("\n".join(p[0] for p in PREDICT) + "\n")
PY
bad=0
while read -r s; do
  # shellcheck disable=SC2046
  FUSS_MEMGATE_STANDIN="$W/$s/in" bash "$ROOT/test/run_memory_gate.sh" -b "$ROOT/test/tools/memgate_rule_check.sh" \
    -w "$W/$s/work" $(cat "$W/$s/args") > "$W/$s/gate.log" 2>&1
  echo "rc $?" >> "$W/$s/gate.log"
  python3 -I - "$W/$s" "$s" <<'PY' || bad=$((bad+1))
import json, os, re, sys
d, name = sys.argv[1], sys.argv[2]
e = json.load(open(os.path.join(d, "expect.json"))); L = open(os.path.join(d, "gate.log")).read().split("\n")
legs, st, cur = {}, {}, None
for l in L:
    m = re.match(r"^  (PASS|FAIL)  (gate\w+ N=\d (?:root|other)) ", l)
    if m: cur = m.group(2); legs[cur] = [m.group(1), l]; continue
    if cur and l.startswith("        "): legs[cur][1] += "\n" + l; continue
    cur = None
    m = re.match(r"^  SELFTEST  (gate\w+ N=\d (?:root|other)) ", l)
    if m: st[m.group(1)] = l
rc = [l for l in L if l.startswith("rc ")]
verdict = [m.group(1) for l in L for m in [re.match(r"^  SELFTEST (PASS|FAIL)", l)] if m]
got = dict(rc=int(rc[-1].split()[1]) if rc else None, fail=sorted(k for k, v in legs.items() if v[0] == "FAIL"),
           more=sum(1 for l in L if l.startswith("  more     : ")), again=sum(1 for l in L if l.startswith("  again    : ")))
why = []
if len(legs) != 12: why.append("%d leg lines, not 12" % len(legs))
for k in ("rc", "more", "again"):
    if got[k] != e[k]: why.append("%s %s, predicted %s" % (k, got[k], e[k]))
if got["fail"] != sorted(e["fail"]): why.append("failing legs %s, predicted %s" % (got["fail"], sorted(e["fail"])))
c = e["counts"]; pat = r"^  case runs repeated: (\d+) of 12 legs \(runs added: (\d+) above the band, (\d+) for a run not judged\); twin runs made again: (\d+)$"
cl = [tuple(int(x) for x in m.groups()) for l in L for m in [re.match(pat, l)] if m]
if len(cl) != 1 or any(w >= 0 and g != w for g, w in zip(cl[0], c)): why.append("counts %s, predicted %s" % (cl, tuple(c)))
if "selftest" in e and verdict != [e["selftest"]]: why.append("selftest %s, predicted %s" % (verdict, e["selftest"]))
if "selftest" not in e and verdict: why.append("a selftest verdict %s, none predicted" % verdict)
for leg, text in e["has"].items():
    if leg == "log": ok = any(text in l for l in L)
    elif leg.startswith("SELFTEST "): ok = text in st.get(leg[len("SELFTEST "):], "")
    else: ok = leg in legs and text in legs[leg][1]
    if not ok: why.append("%s does not print '%s'" % (leg, text))
for leg, text in e.get("lacks", {}).items():
    if leg not in legs: why.append("no line for %s" % leg)
    elif text in legs[leg][1]: why.append("%s prints '%s'" % (leg, text))
print(("PASS  %s: %s" if not why else "FAIL  %s: %s -- " + "; ".join(why) + " (see %s)" % os.path.join(d, "gate.log"))
      % (name, e["what"]))
sys.exit(1 if why else 0)
PY
done < "$W/scenarios"
# the stand-in setting is the self-check's own: with another binary the gate refuses it (exit 1, its message)
mkdir -p "$W/refusal"
FUSS_MEMGATE_STANDIN="$W/baseline/in" bash "$ROOT/test/run_memory_gate.sh" -b /bin/true -w "$W/refusal/work" \
  > "$W/refusal/gate.log" 2>&1
rc=$?
if [ $rc -eq 1 ] && grep -q "^FUSS_MEMGATE_STANDIN is the rule self-check's own setting; refused with a binary (/bin/true)$" "$W/refusal/gate.log"; then
  echo "PASS  refusal: the stand-in setting with another binary (/bin/true) is refused"
else
  echo "FAIL  refusal: the stand-in setting with /bin/true gave exit $rc, not 1 with the refusal (see $W/refusal/gate.log)"
  bad=$((bad+1))
fi
[ "$bad" -eq 0 ] || { echo "the rerun rule: $bad scenario(s) not as predicted"; exit 1; }
