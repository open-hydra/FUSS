#!/usr/bin/env python3
"""NullWallFace: a null face (type 0) on each of the six wall faces of a block (run_null_face.sh).

  null_face.py case <case dir>     writes input.ini, MESH/mesh.tec, INPUT/{ic.tec,bc.txt,phase.txt,properties.dat}
  null_face.py check <wall.tec>    the checks below: prints each one that fails, exit 1 if any does

One block of 2 x 2 x 2 Cartesian cells of 1 cm, the initial field at 300 K. Each face has a wall (302) at its own
temperature TW (face 1 at 400 K ... face 6 at 900 K) on three of its four cells and a null face on the fourth, NULL; the
six null cells take each of the four places of a face's 2 x 2 cells at least once. One forward-Euler step (the input.ini
of the patch test). The wall file holds a zone per face, B1F1 ... B1F6, of 3 x 3 nodes and 4 cells in the order of the
face's records. In each, the null face's cell must hold Tw = 0 and qw = 0 (each its own check: the two values of a wall
without ablation), the three wall cells their wall's Tw; then no value of the file (coordinates, Tw, qw) may be the fill
of glibc's MALLOC_PERTURB_=165 (every byte 0x5a: 1.78e+127) or NaN.
"""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'patch_test'))
import patch_case as pc  # noqa: E402

N = 2                                                    # cells in each direction
TW = {f: 300.0 + 100.0 * f for f in range(1, 7)}         # wall temperature of face f [K]
NULL = {1: (1, 1, 1), 2: (2, 2, 2), 3: (2, 1, 1), 4: (1, 2, 2), 5: (1, 2, 1), 6: (2, 1, 2)}   # the null cell of face f
T0 = 300.0


def block():
    return pc.Block('Block1', N, N, N, lambda i, j, k: (0.01 * i, 0.01 * j, 0.01 * k))


def write_case(out):
    b = block()
    for sub in ('MESH', 'INPUT', 'OUTPUT'):
        os.makedirs(os.path.join(out, sub), exist_ok=True)
    zone = (' ZONE  T = %s, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL), SOLUTIONTIME=0.0, STRANDID = 0\n'
            % (b.name, N + 1, N + 1, N + 1))
    flat = b.nodes_flat()
    mesh = [' VARIABLES ="x" "y" "z"\n', zone, '\n'.join(pc.e(v) for v in flat) + '\n']
    ic = [' VARIABLES ="x" "y" "z" T matID\n',
          zone.replace(b.name, 'B1-SP').replace('VARLOCATION=([1-3]=NODAL)', 'VARLOCATION=([1-3]=NODAL,[4-5]=CELLCENTERED)'),
          '\n'.join(pc.e(v) for v in flat + [T0] * N ** 3 + [1.0] * N ** 3) + '\n']
    bc = []
    for f in range(1, 7):
        for c in b.face_cells(f):
            bc += [pc.iv(1, *(c + (f, 0)))] if c == NULL[f] else [pc.iv(1, *(c + (f, 302))), pc.rv(TW[f])]
    open(os.path.join(out, 'MESH', 'mesh.tec'), 'w').write(''.join(mesh))
    open(os.path.join(out, 'INPUT', 'ic.tec'), 'w').write(''.join(ic))
    open(os.path.join(out, 'INPUT', 'bc.txt'), 'w').write('\n'.join(bc) + '\n')
    open(os.path.join(out, 'INPUT', 'phase.txt'), 'w').write('solid-bulk\nmat 1\n')
    with open(os.path.join(out, 'INPUT', 'properties.dat'), 'w') as fh:
        fh.write('TITLE = "Mass Thermodynamic Properties"\n'
                 'VARIABLES = "Temperature", "Cp", "Density", "Conductivity", "Energy"\nZONE T="mat"\nI=2500, F=POINT\n')
        fh.writelines('%.1f %.6f %.6f %.6f %.6f\n' % (t, pc.CP, pc.RHO, pc.K, pc.RHO * pc.CP * t) for t in range(1, 2501))
    open(os.path.join(out, 'input.ini'), 'w').write(pc.INI)


def check(path):
    zones, cur = {}, None
    for line in open(path):
        m = re.match(r'\s*ZONE\s+T\s*=\s*(\w+)', line)
        if m:
            cur = zones.setdefault(m.group(1), [])
            continue
        if cur is not None and line.strip() and not line.lstrip().startswith('VARIABLES'):
            cur += [float(v) for v in line.split()]
    b, fail = block(), []
    nn, nc = (N + 1) ** 2, N ** 2
    for f in range(1, 7):
        v, cells = zones.get('B1F%d' % f), b.face_cells(f)
        if v is None or len(v) != 3 * nn + 2 * nc:
            fail.append('wall.tec has no zone B1F%d of %d nodes and %d cells (%s)'
                        % (f, nn, nc, 'absent' if v is None else '%d values' % len(v)))
            continue
        tw, qw = v[3 * nn:3 * nn + nc], v[3 * nn + nc:]
        n = cells.index(NULL[f])
        if tw[n] != 0.0:
            fail.append("face %d: the null face's cell %s holds Tw = %r, not 0" % (f, NULL[f], tw[n]))
        if qw[n] != 0.0:
            fail.append("face %d: the null face's cell %s holds qw = %r, not 0" % (f, NULL[f], qw[n]))
        for m, c in enumerate(cells):
            if m != n and tw[m] != TW[f]:
                fail.append("face %d: the wall cell %s holds Tw = %r, not its wall's %g K" % (f, c, tw[m], TW[f]))
    big = [(z, x) for z, xs in zones.items() for x in xs if not abs(x) < 1e100]
    if big:
        fail.append('values of wall.tec not below 1e100 (the fill is 1.78e+127): %d, the first in zone %s: %r'
                    % (len(big), big[0][0], big[0][1]))
    for s in fail:
        print('FAIL: ' + s)
    if fail:
        sys.exit(1)
    print("faces 1 to 6: each null face's cell Tw = qw = 0, the %d wall cells their wall's Tw (%g to %g K); "
          'no value is the fill or NaN' % (6 * (nc - 1), min(TW.values()), max(TW.values())))


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == 'case':
        write_case(sys.argv[2])
    elif len(sys.argv) == 3 and sys.argv[1] == 'check':
        check(sys.argv[2])
    else:
        sys.exit(__doc__)
