#!/usr/bin/env python3
"""types_layout.py DIR [TYPE ...] -- storage_size of FUSS derived types by gfortran's layout rules, parsed from the
type definitions in the .f90 files of DIR (the memory model of test/run_memory_gate.sh reads src/lib/base and
lib/MORPH/src/lib/base). No compiler is run here: the sizes are those of the rules below, which are gfortran's; the
test TypeSizes (check_type_sizes.py) compares them with the storage_size of the same types built with the tests, so a
compiler or a type that these rules do not follow fails there.

Rules (gfortran >= 8, x86-64): integer/logical 4 B (align 4), real(8)/real(R8) 8 B (align 8), character(len=n) n B
(align 1); an allocatable array is a descriptor of 40 + 24*rank B (align 8: base, offset, dtype 16, span, rank x
{stride, lbound, ubound}); a derived-type component has its type's size and alignment; a fixed array dims x element;
components in declaration order, each aligned to its alignment; the type padded to its largest alignment;
`extends(P)` puts P first as a component. Type-bound procedures cost nothing (no vtable pointer in a TYPE object)."""
import re, sys, os, glob

INTR = {"integer": (4, 4), "logical": (4, 4), "real(r8)": (8, 8), "real(8)": (8, 8), "real(kind=8)": (8, 8),
        "real(dp)": (8, 8), "real": (4, 4), "integer(i4)": (4, 4), "integer(4)": (4, 4), "integer(i8)": (8, 8),
        "integer(8)": (8, 8), "double precision": (8, 8)}

def strip_comment(l):
    out, q = [], None
    for ch in l:
        if q:
            out.append(ch)
            if ch == q: q = None
        elif ch in "'\"":
            q = ch; out.append(ch)
        elif ch == "!":
            break
        else:
            out.append(ch)
    return "".join(out)

def logical_lines(text):
    buf = ""
    for raw in text.splitlines():
        l = strip_comment(raw).rstrip()
        if l.endswith("&"):
            buf += l[:-1] + " "
            continue
        l2 = l.lstrip()
        if buf and l2.startswith("&"): l2 = l2[1:]
        buf += l2 if buf else l
        yield buf
        buf = ""

def split_top(s, sep=","):
    out, depth, cur = [], 0, ""
    for ch in s:
        if ch in "([": depth += 1
        elif ch in ")]": depth -= 1
        if ch == sep and depth == 0:
            out.append(cur); cur = ""
        else:
            cur += ch
    out.append(cur)
    return [x.strip() for x in out if x.strip()]

def parse_types(files):
    types = {}
    for fn in files:
        txt = open(fn, encoding="utf-8").read()
        cur, contains = None, False
        for l in logical_lines(txt):
            s = l.strip(); low = s.lower()
            m = re.match(r"type\s*(,\s*([^:]*))?::\s*(\w+)\s*$", low)
            if m and cur is None:
                attrs = m.group(2) or ""
                par = re.search(r"extends\s*\(\s*(\w+)\s*\)", attrs)
                cur = {"name": m.group(3), "parent": par.group(1) if par else None, "comps": [], "file": fn}
                contains = False
                continue
            if cur is None: continue
            if re.match(r"end\s*type\b", low):
                types[cur["name"]] = cur; cur = None; continue
            if low == "contains": contains = True; continue
            if contains or "::" not in s or low.startswith("procedure") or low.startswith("generic") \
               or low.startswith("final"):
                continue
            left, right = s.split("::", 1)
            parts = split_top(left)
            tspec = parts[0].strip().lower().replace(" ", "")
            alloc = any(p.strip().lower() in ("allocatable", "pointer") for p in parts[1:])
            dimattr = None
            for p in parts[1:]:
                mm = re.match(r"dimension\s*\((.*)\)\s*$", p.strip(), re.I)
                if mm: dimattr = mm.group(1)
            for ent in split_top(right):
                ent = ent.split("=")[0].strip() if "=" in ent and "(" not in ent.split("=")[0] else ent
                # strip an initializer after the name(dims)
                mm = re.match(r"(\w+)\s*(\(([^=]*?)\))?\s*(=.*)?$", ent)
                if not mm: raise SystemExit("cannot parse component %r in %s" % (ent, fn))
                name, dims = mm.group(1), mm.group(3) if mm.group(2) else dimattr
                cur["comps"].append({"name": name, "tspec": tspec, "alloc": alloc, "dims": dims})
    return types

def ext(d):
    d = d.strip()
    if ":" in d:
        a, b = d.split(":")
        return int(b) - int(a) + 1
    return int(d)

def size_of(tspec, types, memo):
    if tspec in INTR: return INTR[tspec]
    m = re.match(r"character\(len=(\d+)\)", tspec) or re.match(r"character\*(\d+)", tspec)
    if m: return (int(m.group(1)), 1)
    m = re.match(r"(type|class)\((\w+)\)", tspec)
    if m: return type_size(m.group(2).lower(), types, memo)[:2]
    raise SystemExit("unknown type spec %s" % tspec)

def type_size(name, types, memo):
    name = name.lower()
    if name in memo: return memo[name]
    t = types[name]
    off, al, layout = 0, 1, []
    comps = list(t["comps"])
    if t["parent"]:
        ps, pa, _ = type_size(t["parent"], types, memo)
        layout.append(("<parent %s>" % t["parent"], 0, ps)); off = ps; al = max(al, pa)
    for c in comps:
        if c["alloc"]:
            rank = len(split_top(c["dims"])) if c["dims"] else 0
            sz, a = 40 + 24 * rank, 8
        else:
            esz, a = size_of(c["tspec"], types, memo)
            n = 1
            if c["dims"]:
                for d in split_top(c["dims"]): n *= ext(d)
            sz = esz * n
        off = (off + a - 1) // a * a
        layout.append((c["name"], off, sz))
        off += sz; al = max(al, a)
    tot = (off + al - 1) // al * al
    memo[name] = (tot, al, layout)
    return memo[name]

def load(d):
    files = sorted(glob.glob(os.path.join(d, "**", "*.f90"), recursive=True))
    return parse_types(files)

if __name__ == "__main__":
    types = load(sys.argv[1]); memo = {}
    for n in sys.argv[2:] or sorted(types):
        tot, al, lay = type_size(n, types, memo)
        print("== %s: %d B (align %d)" % (n, tot, al))
        if "-v" in os.environ.get("TL_FLAGS", ""):
            for nm, o, s in lay: print("     %-18s off %5d size %5d" % (nm, o, s))
