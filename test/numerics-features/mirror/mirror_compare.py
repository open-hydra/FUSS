#!/usr/bin/env python3
"""mirror_compare.py <original> <mirrored> [--flip=x[,v...]] [--axis=x] [--every] [--text=f[,f...]]: the comparison
of a run's OUTPUT folder (or a deck's INPUT or MESH folder) with that of its mirror image.

Every file but those skipped by name (run.log and *.log, *.svg, *.png: timing text) is read line by line:
  * a data line, whose every token is a number: its tokens are compared one by one, each attributed to its Tecplot
    BLOCK variable (VARIABLES line; nodal x y z blocks of I*J*K values, then cell-centred blocks of
    max(I-1,1) max(J-1,1) max(K-1,1): a wall zone has one index = 1):
      same     the same text;
      flipped  the same text but for a leading '-' (same magnitude, other sign), allowed ONLY in a variable named in
               --flip (default: x; give the axis mirror_deck.py mirrored, and the velocity components along it);
      other    anything else: a failure;
  * a text line, any other line (a header, a zone line, aux data, a word): the same text on both sides, and no
    word of it is nan, inf or infinity (any case, a sign before it, also inside quotes: X="NaN", -Inf), which equal
    text would let pass. A word is a run of letters, digits and _ . + - (so L-inf, p.inf and nan.dat are words of
    their own, not the word inf or nan; "1.#INF" ends a word at #).
FAIL (exit 1) unless ALL of these hold:
  * both folders exist, hold at least one compared file each, and the same files (a file on one side only fails);
  * every compared file has at least one data token (but the files named in --text, which hold only text: phase.txt),
    and the same number of data tokens and of text lines on both sides (else STRUCTURE);
  * no token is "other", every text line is equal, and no token on either side is a NaN or an infinity;
  * with --axis=v: at least one token of v flipped over all the files, so that the mirrored side is not a copy; with
    --every also in every file whose VARIABLES line names v (in a deck, every file that holds the coordinates), and
    every token of every --flip variable (v and the velocity components along it) whose value is not zero flipped:
    a mirror image negates each of them (a zero has no sign to compare: it may keep or change its sign), so a
    token kept, a zone or a block left unmirrored, fails.
Prints per file the counts and at the end: files compared, data tokens compared, text lines compared, tokens flipped
per variable. Python 3.6 compatible."""
import math
import os
import re
import sys

SKIP_EXT = {".log", ".svg", ".png"}
WORD = re.compile(r"[A-Za-z0-9_.+\-]+")
NONFINITE = {"nan", "inf", "infinity"}


def nonfinite_words(s):
    """The words of a text line that are nan, inf or infinity (any case, a sign before it, a full stop after it)"""
    return [m.group(0) for m in WORD.finditer(s) if m.group(0).lstrip("+-").rstrip(".").lower() in NONFINITE]


def zones(lines):
    names, out = [], []
    for line in lines:
        if line.lstrip().upper().startswith("VARIABLES"):
            names = [t.strip('"') for t in line.split("=", 1)[-1].split() if t.strip('"')]
        m = re.search(r"I=(\d+),\s*J=(\d+),\s*K=(\d+)", line)
        if m and names:
            I, J, K = (int(x) for x in m.groups())
            out.append((names, I * J * K, max(I - 1, 1) * max(J - 1, 1) * max(K - 1, 1)))
    return out


def where(zs, k):
    """The zone (from 0) and the variable of data token k; (None, '?') past the zones"""
    off = 0
    for zi, (names, nn, nc) in enumerate(zs):
        for name in names:
            n = nn if name in ("x", "y", "z") else nc
            if k < off + n:
                return zi, name
            off += n
    return None, "?"


def number(tok):
    """The token's value, or None if it is not a number"""
    try:
        return float(tok)
    except ValueError:
        return None


def read(path):
    """Variables named by the file's VARIABLES lines, its zones, data tokens, text lines, non-finite tokens"""
    lines = open(path, "rb").read().decode("ascii", "replace").split("\n")
    zs = zones(lines)
    names = set(n for z in zs for n in z[0])
    toks, text, bad = [], [], []
    for no, line in enumerate(lines, 1):
        s = line.strip()
        if not s:
            continue
        parts = s.split()
        values = [number(t) for t in parts]
        for t, v in zip(parts, values):
            if v is None:
                continue
            if not math.isfinite(v):
                bad.append((no, t))
        if all(v is not None for v in values):
            toks += parts
        else:
            text.append(s)
            bad += [(no, w) for w in nonfinite_words(s)]
    return names, zs, toks, text, bad


def listing(root):
    files, skipped = set(), set()
    for r, dirs, names in os.walk(root):
        dirs.sort()
        for name in names:
            rel = os.path.relpath(os.path.join(r, name), root)
            if os.path.splitext(name)[1] in SKIP_EXT or name == "run.log":
                skipped.add(rel)
            else:
                files.add(rel)
    return files, skipped


def compare(rel, a, b, flip, axis, every, text_only):
    """The failures of one file (a list of strings) and its counts"""
    na, zs, ta, xa, ba = read(os.path.join(a, rel))
    _, _, tb, xb, bb = read(os.path.join(b, rel))
    fails = []
    sides = [side for side, bad in (("original", ba), ("mirrored", bb)) if bad]
    if sides:
        no, tok = (ba or bb)[0]
        fails.append("%s: a NaN or an infinity in the %s file (line %d: %s)"
                     % (rel, " and the ".join(sides), no, tok))
    if len(ta) != len(tb) or len(xa) != len(xb):
        fails.append("%s: STRUCTURE (%d vs %d data tokens, %d vs %d text lines)"
                     % (rel, len(ta), len(tb), len(xa), len(xb)))
        return fails, len(ta), len(xa), {}, "STRUCTURE"
    if not ta and rel not in text_only:
        fails.append("%s: no data token (nothing numeric to compare)" % rel)
    same = flipped = other = 0
    per, first = {}, None
    kept = {}   # --flip variable -> [non-zero tokens of it not flipped, the first: (token, zone)]
    for k, (x, y) in enumerate(zip(ta, tb)):
        zi, v = where(zs, k) if zs else (None, "?")
        if x == y:
            same += 1
            if every and v in flip and number(x) != 0.0:
                kept.setdefault(v, [0, (k, None if zi is None else zi + 1)])[0] += 1
        elif x.lstrip("-+") == y.lstrip("-+"):
            flipped += 1
            per[v] = per.get(v, 0) + 1
            if v not in flip and first is None:
                first = (k, v, x, y)
        else:
            other += 1
            if first is None:
                first = (k, v, x, y)
    if first is not None:
        fails.append("%s: first offending token %s" % (rel, first))
    texts = [i for i, (x, y) in enumerate(zip(xa, xb)) if x != y]
    if texts:
        i = texts[0]
        fails.append("%s: %d text lines differ, the first: %r vs %r" % (rel, len(texts), xa[i], xb[i]))
    if every and axis and axis in na and per.get(axis, 0) == 0:
        fails.append("%s: holds %s but no token of %s flipped" % (rel, axis, axis))
    elif every:
        for v in sorted(kept):
            n, (k, zone) = kept[v]
            fails.append("%s: %d non-zero tokens of %s not flipped, the first in zone %s (token %d)"
                         % (rel, n, v, zone, k))
    note = "same %d, flipped %d %s, other %d" % (same, flipped, per, other)
    return fails, len(ta), len(xa), per, note


def main(a, b, flip, axis, every, text_only):
    fails = []
    for d in (a, b):
        if not os.path.isdir(d):
            fails.append("directory missing: %s" % d)
    if fails:
        for f in fails:
            print("FAIL " + f)
        print("RESULT FAIL (files compared 0, data tokens compared 0)")
        return 1
    fa, sa = listing(a)
    fb, sb = listing(b)
    set_fails = []
    if not fa:
        set_fails.append("no file to compare in %s" % a)
    if not fb:
        set_fails.append("no file to compare in %s" % b)
    for rel in sorted(fa - fb):
        set_fails.append("only in the original side: %s" % rel)
    for rel in sorted(fb - fa):
        set_fails.append("only in the mirrored side: %s" % rel)
    fails += set_fails
    nfiles = ntok = ntext = 0
    per_all = {}
    for rel in sorted(fa & fb):
        f, nt, nx, per, note = compare(rel, a, b, flip, axis, every, text_only)
        nfiles += 1
        ntok += nt
        ntext += nx
        for v, n in per.items():
            per_all[v] = per_all.get(v, 0) + n
        fails += f
        print("%s %s: data tokens %d, text lines %d, %s%s"
              % ("PASS" if not f else "FAIL", rel, nt, nx, note, "" if not f else "; " + "; ".join(f)))
    if axis and per_all.get(axis, 0) == 0:
        fails.append("no token of %s flipped in any file: the mirrored side is not a mirror image" % axis)
        print("FAIL no token of %s flipped in any file: the mirrored side is not a mirror image" % axis)
    for f in set_fails:
        print("FAIL " + f)
    print("skipped by name: original %d, mirrored %d" % (len(sa), len(sb)))
    print("RESULT %s (files compared %d, data tokens compared %d, text lines compared %d, flipped per variable %s, "
          "allowed to flip %s, required to flip %s)"
          % ("PASS" if not fails else "FAIL (%d)" % len(fails), nfiles, ntok, ntext, per_all, sorted(flip),
             (axis + (" in every file holding it, and every non-zero token of %s" % ", ".join(sorted(flip))
                      if every else "")) if axis else "nothing"))
    return 0 if not fails else 1


if __name__ == "__main__":
    opts = [x for x in sys.argv[1:] if x.startswith("--")]
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    fl = [x.split("=", 1)[1].split(",") for x in opts if x.startswith("--flip=")]
    ax = [x.split("=", 1)[1] for x in opts if x.startswith("--axis=")]
    tx = [x.split("=", 1)[1].split(",") for x in opts if x.startswith("--text=")]
    unknown = [x for x in opts if not (x.startswith("--flip=") or x.startswith("--axis=") or x.startswith("--text=")
                                       or x == "--every")]
    flip = set(fl[0]) if fl else {"x"}
    if len(args) != 2 or unknown or len(fl) > 1 or len(ax) > 1 or len(tx) > 1 or ("--every" in opts and not ax) \
            or (ax and ax[0] not in flip):
        sys.exit(__doc__)
    sys.exit(main(args[0], args[1], flip, ax[0] if ax else None, "--every" in opts, set(tx[0]) if tx else set()))
