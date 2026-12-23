#!/usr/bin/env python3
"""mirror_deck.py <case dir> --axis x|y|z [--check]: mirrors a FUSS deck IN PLACE (run it on
a scratch copy only) through the plane `axis` = 0, so that the mirrored run is the exact mirror of the original one
bit for bit, or refuses the deck and writes NOTHING (every file is computed in memory first, then all are written).

What is mirrored:
  * MESH/mesh.tec and INPUT/ic.tec (the node coordinates FUSS reads): the sign of every token of the nodal block of
    `axis` in every BLOCK zone, toggled as TEXT (no float round trip; "0.0..." becomes "-0.0..."). The zone must
    declare VARIABLES starting x y z with [1-3]=NODAL, else refused.
  * input.ini, section [FUSS-MeshMotion]. The keys FUSS registers there (src/lib/config/Register_Numerics.f90,
    Register_Mesh_Motion, at b91d481) and what is done with each:
      law                     static | prescribed | translation: kept; nodeshift: REFUSED (the recession computes
                              node moves from the walls, Mod_Recession, not proved mirror-symmetric here)
      vel                     rigid translation, node = node_old + vel*dt (Morph_Motion_Translation): component
                              `axis` toggled. No rule on vel (allowed ''), so a negative value passes.
      amp                     prescribed displacement amplitude, rule '>= 0': the component `axis` MUST BE ZERO, else
                              REFUSED (see below); it is written as -0.0, which the rule passes (Registry.f90
                              validate_numeric: ok = val >= limit, and -0.0 >= 0 is true in IEEE arithmetic).
      kx / ky / kz            the wave numbers multiplying x / y / z (one per displaced component): the key of `axis`
                              (kx for x, ...) has every token toggled; the other two kept.
      omega, gcl-tolerance, taper-to-boundary, skip-bc-metrics-refresh: scalars or logicals, kept.
      any other key           REFUSED.
  * Every other [FUSS-*] key with more than one numeric token: REFUSED (a vector this script does not know).
    The ATLAS sections ([GRIB-*], [GPB-*], [ICB-*], [BCB-*], ...) are kept as written: the solver reads only the files
    ATLAS wrote (MESH/, INPUT/), and the decks' FUSS.sh calls no ATLAS tool.
  * Files: MESH/mesh.tec, INPUT/ic.tec mirrored; INPUT/bc.txt, INPUT/phase.txt, INPUT/properties.dat kept (face
    indices and material data, no coordinate). Any other file under MESH/ or INPUT/: REFUSED.

Why a zero amplitude along `axis` (and not a phase of pi): the prescribed law moves component c of a node to
    xr(c) + w amp(c) sin( kx(c) xr(1) + ky(c) xr(2) + kz(c) xr(3) + omega t + phase(c) )   (Morph_Motion_Prescribed)
With xr(axis) -> -xr(axis) and the `axis` row of k toggled, every product k xr keeps its bits ((-k)(-x) = k x exactly),
so every argument keeps its bits, and the components other than `axis` move exactly as before. The component `axis`
must move to -(its old move): -amp sin(arg). With amp >= 0 that needs sin(arg') = -sin(arg), i.e. a phase of pi on
that component only. FUSS has no phase key (the adapter, Adapter_Morph.f90, never sets MORPH's phase, which keeps its
defaults 0, 2 pi/3, 4 pi/3), and even with one, fl(arg + pi) is not arg + pi, so sin(fl(arg + pi)) /= -sin(arg) in
binary64 on most nodes (`--check` counts them): the mirrored run would differ from the mirror in its last bits for a
reason that has nothing to do with the geometry kernel. A zero amplitude along `axis` moves nothing along it, exactly:
w * (-0.0) * s = -(w * 0.0 * s), so xr' + that = -(xr + w 0 s) bit for bit, signed zeros included.
For a 2-D plane deck the thickness direction z has amp(3) = 0 and kz = 0 in the free-stream deck: --axis z.

--check (after mirroring, or with --dry-run on the computed texts): re-reads the original and the mirrored ini and
node files as FUSS would read their numbers, and verifies bit for bit, at every node and at three times, that the
mirrored law's displacement at the mirrored node equals the mirror of the original one (prescribed: MORPH's formula
transcribed; translation: node_old + vel dt), and reports how many nodes a pi phase would get wrong. Exit 2 on a
refusal (nothing written), 3 on a failed check.
Python 3.6 compatible."""
import math
import os
import re
import sys

AXES = {"x": 0, "y": 1, "z": 2}
KEYS_KEPT = {"omega", "gcl-tolerance", "taper-to-boundary", "skip-bc-metrics-refresh"}
LAWS_OK = {"static", "prescribed", "translation"}
FILES_MIRRORED = {"MESH/mesh.tec", "INPUT/ic.tec"}
FILES_KEPT = {"INPUT/bc.txt", "INPUT/phase.txt", "INPUT/properties.dat"}
PHASE = [0.0, 2.0943951023931953, 4.1887902047863905]     # Morph_Motion_Prescribed defaults
PI_MORPH = 3.14159265358979323846


class Refused(Exception):
    pass


def toggle(v):
    return v[1:] if v.startswith("-") else ("-" + v[1:] if v.startswith("+") else "-" + v)


def mirror_tec_text(text, a, name):
    """The text with the nodal block of axis a toggled in every zone; (new text, tokens toggled)."""
    out, nn, cnt, n_tog, names = [], 0, 0, 0, None
    for line in text.split("\n"):
        s = line.strip()
        if s.upper().startswith("VARIABLES"):
            names = [t.strip('"') for t in s.split("=", 1)[1].split() if t.strip('"')]
            if names[:3] != ["x", "y", "z"]:
                raise Refused("%s: VARIABLES do not start with x y z: %s" % (name, names))
            out.append(line)
            continue
        m = re.search(r"I=(\d+),\s*J=(\d+),\s*K=(\d+)", line)
        if m:
            if names is None:
                raise Refused("%s: a ZONE before any VARIABLES line" % name)
            if "DATAPACKING=BLOCK" not in line.replace(" ", "") or "[1-3]=NODAL" not in line.replace(" ", ""):
                raise Refused("%s: zone is not BLOCK with [1-3]=NODAL: %s" % (name, s[:120]))
            nn, cnt = int(m.group(1)) * int(m.group(2)) * int(m.group(3)), 0
            out.append(line)
            continue
        if nn and s and not s[0].isalpha():
            def f(mo):
                nonlocal cnt, n_tog
                cnt += 1
                if a * nn < cnt <= (a + 1) * nn:
                    n_tog += 1
                    return toggle(mo.group(0))
                return mo.group(0)
            line = re.sub(r"\S+", f, line)
        out.append(line)
    if n_tog == 0:
        raise Refused("%s: no node coordinate found" % name)
    return "\n".join(out), n_tog


def ini_sections(lines):
    sec = ""
    for n, line in enumerate(lines):
        s = line.strip()
        if s.startswith("["):
            sec = s
        yield n, sec, line


def is_num(t):
    try:
        float(t)
        return True
    except ValueError:
        return False


def mirror_ini_text(text, a):
    lines = text.split("\n")
    changed, law = [], "static"
    ktag = ["kx", "ky", "kz"][a]
    for n, sec, line in ini_sections(lines):
        s = line.strip()
        if not s or s.startswith(";") or s.startswith("#") or s.startswith("[") or "=" not in s:
            continue
        if not sec.startswith("[FUSS-"):
            continue
        key, val = [t.strip() for t in line.split("=", 1)]
        body = val.split(";")[0]
        toks = body.split()
        if sec != "[FUSS-MeshMotion]":
            if sum(1 for t in toks if is_num(t)) > 1:
                raise Refused("%s %s = %s: a vector outside [FUSS-MeshMotion], not mirrored by this script" % (sec, key, body.strip()))
            continue
        if key == "law":
            law = toks[0]
            if law not in LAWS_OK:
                raise Refused("[FUSS-MeshMotion] law = %s: not supported (nodeshift: the recession moves nodes from the "
                              "walls, Mod_Recession, not proved mirror-symmetric)" % law)
            continue
        if key in KEYS_KEPT:
            continue
        if key in ("vel", "amp", "kx", "ky", "kz"):
            if not all(is_num(t) for t in toks) or len(toks) not in (1, 3):
                raise Refused("[FUSS-MeshMotion] %s = %s: expected 1 or 3 numbers" % (key, body.strip()))
            if len(toks) == 1:
                if float(toks[0]) != 0.0:
                    raise Refused("[FUSS-MeshMotion] %s = %s: one value for three components, not mirrored" % (key, toks[0]))
                continue                                  # 0.0 for every component: nothing moves along any axis
            new = list(toks)
            if key == "vel":
                new[a] = toggle(toks[a])
            elif key == "amp":
                if float(toks[a]) != 0.0:
                    raise Refused("[FUSS-MeshMotion] amp(%d) = %s along the mirror axis: a nonzero amplitude along the "
                                  "axis cannot be mirrored exactly with amp >= 0 and no phase key (see the docstring); "
                                  "choose an axis whose amplitude is 0" % (a + 1, toks[a]))
                new[a] = toggle(toks[a])
            elif key == ktag:
                new = [toggle(t) for t in toks]
            else:
                continue
            lines[n] = "%s = %s" % (key, " ".join(new))
            changed.append("%s: %s -> %s" % (key, " ".join(toks), " ".join(new)))
            continue
        raise Refused("[FUSS-MeshMotion] %s: a key this script does not know how to mirror" % key)
    return "\n".join(lines), changed, law


def plan(d, a):
    for sub in ("MESH", "INPUT"):
        for f in sorted(os.listdir(os.path.join(d, sub))):
            rel = sub + "/" + f
            if rel not in FILES_MIRRORED and rel not in FILES_KEPT:
                raise Refused("%s: a file this script does not know (coordinates?)" % rel)
    new, report = {}, []
    for rel in sorted(FILES_MIRRORED):
        p = os.path.join(d, rel)
        if not os.path.exists(p):
            raise Refused("%s missing" % rel)
        new[rel], nt = mirror_tec_text(open(p).read(), a, rel)
        report.append("%s: %d %s tokens toggled" % (rel, nt, "xyz"[a]))
    new["input.ini"], changed, law = mirror_ini_text(open(os.path.join(d, "input.ini")).read(), a)
    report.append("input.ini: law %s; %s" % (law, changed if changed else "no key changed"))
    return new, report, law


# ------------------------------------------------------------------ the check
def read_nodes(text):
    """Node coordinates of the first zone, as FUSS reads the numbers: [(x, y, z)] in file order, and (I, J, K)."""
    nn, vals, dims = 0, [], None
    for line in text.split("\n"):
        m = re.search(r"I=(\d+),\s*J=(\d+),\s*K=(\d+)", line)
        if m:
            if dims is not None:
                break
            dims = tuple(int(g) for g in m.groups())
            nn = dims[0] * dims[1] * dims[2]
            continue
        s = line.strip()
        if nn and s and not s[0].isalpha():
            vals += [float(t) for t in s.split()]
            if len(vals) >= 3 * nn:
                break
    return [(vals[n], vals[nn + n], vals[2 * nn + n]) for n in range(nn)], dims


def ini_motion(text):
    v = {"law": "static", "vel": [0.0] * 3, "amp": [0.0] * 3, "kx": [0.0] * 3, "ky": [0.0] * 3, "kz": [0.0] * 3,
         "omega": 0.0, "taper": False}
    for n, sec, line in ini_sections(text.split("\n")):
        s = line.strip()
        if sec != "[FUSS-MeshMotion]" or "=" not in s or s.startswith(";") or s.startswith("["):
            continue
        key, val = [t.strip() for t in line.split("=", 1)]
        toks = val.split(";")[0].split()
        if key == "law":
            v["law"] = toks[0]
        elif key in ("vel", "amp", "kx", "ky", "kz"):
            x = [float(t) for t in toks]
            v[key] = x * 3 if len(x) == 1 else x
        elif key == "omega":
            v["omega"] = float(toks[0])
        elif key == "taper-to-boundary":
            v["taper"] = toks[0].lower() in (".true.", "true", "t")
    return v


def bits(x):
    return math.copysign(1.0, x), x


def check(orig, mirr, a):
    """Bitwise check of the mirrored law against the mirror of the original one; returns (ok, lines)."""
    no, dims = read_nodes(orig["MESH/mesh.tec"])
    nm, dims2 = read_nodes(mirr["MESH/mesh.tec"])
    io, _ = read_nodes(orig["INPUT/ic.tec"])
    im, _ = read_nodes(mirr["INPUT/ic.tec"])
    lo, lm = ini_motion(orig["input.ini"]), ini_motion(mirr["input.ini"])
    S = [1.0, 1.0, 1.0]
    S[a] = -1.0
    bad, out, pi_bad, pi_n = 0, [], 0, 0

    def same(u, v):
        return u == v and math.copysign(1.0, u) == math.copysign(1.0, v)

    for p, q in list(zip(no, nm)) + list(zip(io, im)):
        for c in range(3):
            if not same(q[c], S[c] * p[c]):
                bad += 1
    out.append("nodes: %d mesh + %d ic nodes, mirrored coordinates bit for bit: %s" % (len(no), len(io), bad == 0))
    ni, nj, nk = dims[0] - 1, dims[1] - 1, dims[2] - 1
    times = [0.8680288461, 2.5188082010, 247.6641568]
    dts = [0.8680288461, 0.8253, 0.8254]
    nbad = 0
    if lo["law"] == "prescribed":
        for t in times:
            for idx, (p, q) in enumerate(zip(io, im)):
                i, j, k = idx % (ni + 1), (idx // (ni + 1)) % (nj + 1), idx // ((ni + 1) * (nj + 1))
                w = 1.0
                if lo["taper"]:
                    if ni > 1: w = w * math.sin(PI_MORPH * float(i) / float(ni))
                    if nj > 1: w = w * math.sin(PI_MORPH * float(j) / float(nj))
                    if nk > 1: w = w * math.sin(PI_MORPH * float(k) / float(nk))
                for c in range(3):
                    ao = lo["kx"][c] * p[0] + lo["ky"][c] * p[1] + lo["kz"][c] * p[2] + lo["omega"] * t + PHASE[c]
                    am = lm["kx"][c] * q[0] + lm["ky"][c] * q[1] + lm["kz"][c] * q[2] + lm["omega"] * t + PHASE[c]
                    xo = p[c] + w * lo["amp"][c] * math.sin(ao)
                    xm = q[c] + w * lm["amp"][c] * math.sin(am)
                    if not same(xm, S[c] * xo) or not same(am, ao):
                        nbad += 1
                    if c == a:
                        # the alternative: the amplitude kept, a phase of pi on this component (not a FUSS key)
                        ap = lm["kx"][c] * q[0] + lm["ky"][c] * q[1] + lm["kz"][c] * q[2] + lm["omega"] * t + (PHASE[c] + math.pi)
                        pi_n += 1
                        if not same(math.sin(ap), -math.sin(ao)):
                            pi_bad += 1
        out.append("prescribed law at t = %s: moved nodes equal to the mirror of the original moves bit for bit (and "
                   "every argument identical): %s (%d mismatches over %d node-components)"
                   % (times, nbad == 0, nbad, 3 * len(io) * len(times)))
        out.append("a phase of pi instead (amplitude kept, hypothetical key): sin(fl(arg + phase + pi)) /= -sin(arg) "
                   "on %d of %d node-times of the mirrored component" % (pi_bad, pi_n))
    elif lo["law"] == "translation":
        for dt in dts:
            do = [v * dt for v in lo["vel"]]
            dm = [v * dt for v in lm["vel"]]
            for p, q in zip(io, im):
                for c in range(3):
                    if not same(q[c] + dm[c], S[c] * (p[c] + do[c])):
                        nbad += 1
        out.append("translation law, dt = %s: node_old + vel dt of the mirrored deck equal to the mirror of the original "
                   "bit for bit: %s (%d mismatches)" % (dts, nbad == 0, nbad))
    else:
        out.append("law %s: no motion to check" % lo["law"])
    return bad == 0 and nbad == 0, out


def main(argv):
    if len(argv) < 3 or argv[1] != "--axis" or argv[2] not in AXES:
        sys.exit(__doc__)
    d, a = argv[0], AXES[argv[2]]
    dry = "--dry-run" in argv
    try:
        new, report, law = plan(d, a)
    except Refused as e:
        print("mirror_deck: REFUSED, nothing written: %s" % e)
        return 2
    orig = {rel: open(os.path.join(d, rel)).read() for rel in new}
    if not dry:
        for rel, text in new.items():                     # every file computed and checked before any is written
            tmp = os.path.join(d, rel + ".mirror-tmp")
            open(tmp, "w").write(text)
        for rel in new:
            os.replace(os.path.join(d, rel + ".mirror-tmp"), os.path.join(d, rel))
    print("mirror_deck: %s (axis %s)%s" % (d, argv[2], " [dry run, nothing written]" if dry else ""))
    for r in report:
        print("  " + r)
    if "--check" in argv:
        ok, lines = check(orig, new, a)
        for r in lines:
            print("  check: " + r)
        if not ok:
            print("mirror_deck: CHECK FAILED")
            return 3
        print("mirror_deck: check passed")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
