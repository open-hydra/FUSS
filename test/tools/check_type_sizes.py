#!/usr/bin/env python3
"""check_type_sizes.py PROGRAM --fuss DIR --morph DIR --model FILE -- the sizes the memory model takes from the parser
of the type definitions (types_layout.py) against the sizes the compiler gives the same types: PROGRAM (the test
program type_sizes, built with the tests) prints "<type> <bytes>" per type; types_layout.py sizes the same names from
the .f90 files of DIR (--fuss: FUSS's src/lib/base, --morph: the mesh library's src/lib/base, the sources the build
compiled). Every type the model FILE sizes (its tsize("..."), _without("...") and "morph_..." names) must be among
the printed ones. Exit 0 when every size agrees, 1 otherwise, with one line per type."""
import os, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import types_layout as TL

def arg(name):
    if name not in sys.argv or sys.argv.index(name) + 1 >= len(sys.argv):
        sys.exit("check_type_sizes.py: %s DIR missing" % name)
    return sys.argv[sys.argv.index(name) + 1]

prog, fuss, morph, model = sys.argv[1], arg("--fuss"), arg("--morph"), arg("--model")
out = subprocess.run([prog], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
if out.returncode != 0:
    sys.exit("check_type_sizes.py: %s exited %d:\n%s" % (prog, out.returncode, out.stdout))
compiled = {}
for l in out.stdout.splitlines():
    m = re.match(r"^\s*(\w+)\s+(\d+)\s*$", l)
    if not m: sys.exit("check_type_sizes.py: a line of %s is not '<type> <bytes>': %r" % (prog, l))
    compiled[m.group(1)] = int(m.group(2))
if not compiled: sys.exit("check_type_sizes.py: %s printed no type" % prog)
src = open(model, encoding="utf-8").read()
wanted = set(re.findall(r'tsize\("(\w+)"\)', src)) | set(re.findall(r'_without\("(\w+)"', src)) \
    | set(re.findall(r'"(morph_\w+)"', src))
bad = 0
for n in sorted(wanted - set(compiled)):
    print("FAIL %-20s sized by the model, not printed by %s" % (n, os.path.basename(prog))); bad += 1
ftypes, mtypes = TL.load(fuss), TL.load(morph)
for n in sorted(compiled):
    types = mtypes if n.startswith("morph_") else ftypes
    if n not in types:
        print("FAIL %-20s compiled %d B, no definition in %s" % (n, compiled[n], morph if n.startswith("morph_") else fuss))
        bad += 1; continue
    p = TL.type_size(n, types, {})[0]
    print("%s %-20s compiled %5d B, parser %5d B" % ("ok  " if p == compiled[n] else "FAIL", n, compiled[n], p))
    bad += p != compiled[n]
print("TypeSizes: %s (%d types compared, %d sized by the model)" % ("PASS" if bad == 0 else "FAIL", len(compiled), len(wanted)))
sys.exit(1 if bad else 0)
