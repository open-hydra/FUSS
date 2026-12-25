#!/usr/bin/env python3
"""set_tec_value.py -- replace one value of an ORION ASCII Tecplot solution file of FUSS (a broken restart file).

    set_tec_value.py <file.tec> <variable> <zone> <index> <text>

Writes <text> (e.g. NaN, Infinity) in place of the <index>-th value (1-based, the block's storage order) of the
cell-centred <variable> in zone <zone> (1-based); every other line is kept byte for byte. The file layout is the one
drop_columns.py reads: a VARIABLES line, zones whose header holds I=, J=, K= and VARLOCATION=([1-3]=NODAL,[4-n]=
CELLCENTERED), one value per line. Python 3.6, no numpy.
"""
import re
import sys


def die(msg):
    sys.stderr.write("[ERROR] set_tec_value: %s\n" % msg)
    sys.exit(1)


def main(argv):
    if len(argv) != 5:
        die("usage: set_tec_value.py <file.tec> <variable> <zone> <index> <text>")
    path, name, zone, index, text = argv[0], argv[1], int(argv[2]), int(argv[3]), argv[4]
    lines = open(path, newline="").read().splitlines(True)
    if not lines or not lines[0].lstrip().upper().startswith("VARIABLES"):
        die("%s: the first line is not a VARIABLES line" % path)
    allv = lines[0].split("=", 1)[1].replace('"', " ").split()
    if name not in allv:
        die("%s carries no variable %s" % (path, name))
    var = allv.index(name)
    if var < 3:
        die("%s is a nodal coordinate" % name)
    i, nz = 1, 0
    while i < len(lines):
        if not lines[i].lstrip().upper().startswith("ZONE"):
            i += 1
            continue
        nz += 1
        m = re.search(r"I=\s*(\d+),\s*J=\s*(\d+),\s*K=\s*(\d+)", lines[i])
        if not m:
            die("zone %d: no I=, J=, K= in its header" % nz)
        I, J, K = (int(x) for x in m.groups())
        nn, nc = I * J * K, (I - 1) * (J - 1) * max(K - 1, 1)
        i += 1
        if nz == zone:
            if not 1 <= index <= nc:
                die("zone %d holds %d values of %s: index %d" % (nz, nc, name, index))
            k = i + 3 * nn + (var - 3) * nc + index - 1
            try:
                float(lines[k])
            except (ValueError, IndexError):
                die("zone %d: the line of %s value %d is not a value" % (nz, name, index))
            end = "\r\n" if lines[k].endswith("\r\n") else "\n"
            lines[k] = " " + text + end
            with open(path, "w", newline="") as fh:
                fh.write("".join(lines))
            print("set_tec_value: %s zone %d %s[%d] = %s" % (path, nz, name, index, text))
            return 0
        i += 3 * nn + (len(allv) - 3) * nc
    die("%s has %d zone(s), not %d" % (path, nz, zone))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
