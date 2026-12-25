#!/usr/bin/env python3
"""drop_columns.py -- drop variables from an ORION ASCII Tecplot solution file of FUSS (a restart file without some columns).

    drop_columns.py <in.tec> <out.tec> [name ...]

Removes the named cell-centred variables: their name from the VARIABLES line, their block of values from every zone,
and the zone headers' VARLOCATION range shrinks with them. Every other line (the values of the other variables, the
DATASETAUXDATA records) is copied byte for byte, so with no name the output is the input. A name the file does not
carry, or a nodal coordinate, is refused. Python 3.6, no numpy.
"""
import re
import sys


def die(msg):
    sys.stderr.write("[ERROR] drop_columns: %s\n" % msg)
    sys.exit(1)


def main(argv):
    if len(argv) < 2:
        die("usage: drop_columns.py <in.tec> <out.tec> [name ...]")
    src, dst, names = argv[0], argv[1], argv[2:]
    lines = open(src, newline="").read().splitlines(True)
    if not lines or not lines[0].lstrip().upper().startswith("VARIABLES"):
        die("%s: the first line is not a VARIABLES line" % src)
    var_line = lines[0]
    allv = var_line.split("=", 1)[1].replace('"', " ").split()
    for n in names:
        if n not in allv:
            die("%s carries no variable %s" % (src, n))
        if allv.index(n) < 3:
            die("%s is a nodal coordinate" % n)
    drop = set(allv.index(n) for n in names)
    nvar = len(allv)
    out = [var_line]
    for n in names:
        new = re.sub(r'[ \t]+"?%s"?(?=[ \t\r\n]|$)' % re.escape(n), "", out[0], count=1)
        if new == out[0]:
            die("could not remove %s from the VARIABLES line" % n)
        out[0] = new
    i = 1
    nzone = 0
    while i < len(lines):
        s = lines[i]
        if not s.lstrip().upper().startswith("ZONE"):
            out.append(s)
            i += 1
            continue
        nzone += 1
        m = re.search(r"I=\s*(\d+),\s*J=\s*(\d+),\s*K=\s*(\d+)", s)
        loc = re.search(r"VARLOCATION=\(\[1-3\]=NODAL,\[4-(\d+)\]=CELLCENTERED\)", s)
        if not m or not loc or int(loc.group(1)) != nvar:
            die("zone %d: header not of the form I=, J=, K=, VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED)" % (nzone, nvar))
        I, J, K = (int(x) for x in m.groups())
        nn, nc = I * J * K, (I - 1) * (J - 1) * max(K - 1, 1)
        if names:
            s = s[:loc.start(1)] + str(nvar - len(names)) + s[loc.end(1):]
        out.append(s)
        i += 1
        for v in range(nvar):
            n = nn if v < 3 else nc
            block = lines[i:i + n]
            if len(block) != n:
                die("zone %d: variable %s has %d of %d values" % (nzone, allv[v], len(block), n))
            for b in block:
                try:
                    float(b)
                except ValueError:
                    die("zone %d: variable %s: %r is not a value (one value per line expected)" % (nzone, allv[v], b))
            if v not in drop:
                out.extend(block)
            i += n
    if nzone == 0:
        die("%s has no ZONE" % src)
    with open(dst, "w", newline="") as fh:
        fh.write("".join(out))
    print("drop_columns: %s -> %s, %d zone(s), dropped %s" % (src, dst, nzone, " ".join(names) or "nothing"))


if __name__ == "__main__":
    main(sys.argv[1:])
