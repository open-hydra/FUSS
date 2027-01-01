#!/bin/bash
#===============================================================================
#         FILE: test/run_restart_gate.sh
#        USAGE: ./test/run_restart_gate.sh [-w WORKDIR] [-m NRANKS] [-c CASE[:HALF[:TOL[:FORMAT]]]]... [-b FUSS_BINARY]
#  DESCRIPTION: A restarted run must reproduce a continuous one across the
#               restart point.
#
#               For each case it runs 2N iterations straight through, then N
#               iterations followed by a restart for another N, and compares the
#               two solutions field by field.
#
#               Fifteen legs (fourteen run_case calls, heated0d_type2 twice,
#               and the multigrid numbering leg at the end; qs_N100,
#               conjugate_receding, receding_front/front and mg1 are
#               described there), because they fail for unrelated reasons:
#
#                 qvol_Plate         static mesh WITH a volumetric source. The
#                                    source file name used to be assigned only
#                                    on the newrun branch of
#                                    Setup_Input_Solution, so a restart opened
#                                    an undefined filename, the read failed and
#                                    qvol was silently zeroed for the rest of
#                                    the run. Nothing reported it. This case is
#                                    the gate on that.
#
#                 receding/N040      MOVING mesh. The solution file has to carry
#                                    the current node positions, or the restart
#                                    silently resets the geometry to the initial
#                                    condition and continues on the wrong mesh.
#                                    Uses law = translation: it displaces
#                                    incrementally, so the mesh IS the whole
#                                    state. The oscillatory `prescribed` law
#                                    anchors to a cached reference mesh and is
#                                    refused on restart by input validation --
#                                    see Check_Mesh_Motion_Compatibility.
#
#                 pyrolysis/energy_audit  static mesh with the reaction state
#                                    chi_* written to and read back from the
#                                    solution file; the
#                                    gate compares every chi_* column too.
#                 pyrolysis/darcy/mass_balance_1d  the type-2 gas closure
#                                    (time-accurate): the gas
#                                    pressure p_pg, the stored-gas state
#                                    eta_st and the two history fields of the
#                                    extrapolated coefficients (eta_prev,
#                                    T_prev) cross the restart; the gate
#                                    compares them and the gas velocity. T
#                                    is uniform and constant there and pi is a
#                                    constant source, so the two history
#                                    fields cannot matter in this case:
#                 pyrolysis/darcy/heated0d_type2  heated, decomposing, type 2:
#                                    the production of each step is evaluated
#                                    at T* = T^n + (T^n - T^(n-1))/2 and the
#                                    storage coefficient extrapolated from
#                                    eta^(n-1), so a restart that loses or
#                                    shifts T_prev or eta_prev moves the
#                                    answer. A T_prev column holding the
#                                    in-memory value (two steps old at the end
#                                    of a step) instead of TO failed it
#                                    (2026-10-09: rel|dT| 2.7e-8). Fixed, the
#                                    case sits far above the ~1e-15 of the
#                                    others: the type-2 inversion stops at
#                                    |f| <= 1e-13 |E|, so two runs that differ
#                                    by any round-off stop at different Newton
#                                    iterates and drift apart step by step.
#                                    Measured 2026-10-13 by restarting from the
#                                    first leg's file with one unit added to the
#                                    15th digit of T, chi_1, p_pg, T_prev or
#                                    eta_prev: chi ends 0.7e-11 .. 1.9e-11
#                                    apart (T 2e-12 .. 4e-12) on two binaries alike; the plain
#                                    restart is one more draw (6.6e-12 on
#                                    one, 1.24e-11 on the other). Its budget
#                                    is 1e-10, a floor set from measured draws,
#                                    not a physics budget: the argument "one
#                                    Newton stop tolerance per restarted step,
#                                    N_half x NEWTON_REL_F" does not hold. Draws
#                                    on binary b2b68f65 (2026-11-26), one unit
#                                    of the 15th digit of T, chi_1, p_pg,
#                                    T_prev or eta_prev: at N_half 200 (the
#                                    gate) 0 .. 1.54e-11 (chi_2), inside 2e-11;
#                                    at N_half 100 up to 9.73e-10 (chi_2, p_pg
#                                    perturbed) against 1e-11; at N_half 400 at
#                                    most 9.1e-13. It stays 270 times below a
#                                    lost history (restarting with
#                                    T_prev := T: rel|dT| 2.7e-8, chi 1.2e-7;
#                                    with eta_prev := eta_st: 7.7e-8 and
#                                    3.4e-7).
#                 pyrolysis/darcy/heated0d_type2 in vtk raw  the same case
#                                    written and restarted through the binary
#                                    VTK files (field.vtm, vtk/*.vts): the restart there finds chi_* and
#                                    the four type-2 columns by name and
#                                    refuses a file that does not carry them.
#                                    Same fields, same budget as above.
#                 pyrolysis/ablation/seb_closure  the ablating wall BC 306:
#                                    besides field.tec, each face's state
#                                    in OUTPUT/bc306-state.dat -- the Newton
#                                    start T_w, the Picard start beta, the
#                                    lagged B'_pg, the recession and its rate --
#                                    is compared column by column. The restart
#                                    falls in the 1-1.1 s switch-off ramp, so
#                                    beta and B'_pg stay frozen through the
#                                    second leg and must come back bitwise; a
#                                    build that skipped the read failed with
#                                    rel 4.4e-2 (beta) and 1 (B'_pg) on
#                                    2026-10-13, while T moved by 3e-13 only:
#                                    on a static mesh the Newton and Picard
#                                    starts change the converged wall by
#                                    nothing the field shows.
#                 pyrolysis/ablation/ATC22  pyrolysis and the type-2
#                                    gas on the RECEDING mesh with the SEB
#                                    driving the recession: the receded mesh
#                                    (field.tec), the reaction, gas and history
#                                    fields and the face state (bc306-state.dat:
#                                    s_total, the rate sdot of the last step,
#                                    beta, B'_pg) cross the restart inside the
#                                    heating. The *_abl columns of
#                                    energy-budget.txt count from the start of
#                                    each leg, like Q_*, and are not compared.
#                 pyrolysis/ablation/coupled307/run307  the coupled
#                                    ablating wall 307 standalone (its exchange
#                                    values from coupled-env-file): the face
#                                    state crosses the restart as for 306.
#                 pyrolysis/ablation/smoothing/w5  a 2-D receding slab
#                                    with the wall smoothing: the smoothed
#                                    surface (field.tec) and the face state
#                                    cross the restart (the smoothing itself
#                                    keeps no state).
#                 moving-mesh/conjugate_receding_t2  pyrolysis on two
#                                    blocks across an unequal-spacing 101
#                                    face (type 2): both blocks' state
#                                    crosses the restart.
#
#               WHY THE TOLERANCE IS NOT ZERO
#               ----------------------------
#               Bit-identity was the first criterion tried and it is wrong: the
#               restart goes through the ASCII solution file, which carries 15
#               significant decimal digits, so the state is perturbed by ~5e-16
#               relative on the way in. Both cases then differ by a few times
#               1e-15 relative -- the round-trip floor, amplified slightly by
#               the remaining steps -- and not by anything structural.
#
#               The budget below is 1e-11 relative: four orders above that
#               measured floor, and many orders below what losing state costs.
#               For scale, the two defects this gate exists for produce
#               relative differences of 1.6e-1 and 4.6e-3 respectively, both
#               verified by reintroducing them. A case whose own floor is
#               higher passes its budget as run_case's third argument, with
#               the measurement beside it (heated0d_type2 only). The other
#               heated type-2 cases, measured the same way on 2026-10-13:
#               smoothing/w5 up to 5.4e-12 (eta_st), conjugate_receding_t2
#               3.4e-12, ATC22, run307 and seb_closure 1.4e-12 at most.
#
#               field.tec holds one zone per block and every zone is compared.
#               Until 2026-10-13 the reader took the first zone only, so the
#               second block of the two two-block cases was never compared.
#===============================================================================
set -u

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
WORK="${TMPDIR:-/tmp}/fuss-restart-gate.$$"
NMPI=0
ONLY=()
BIN="${FUSS_GATE_BIN:-}"

while test $# -gt 0; do
  case $1 in
    -w | --work) WORK=$2; shift 2 ;;
    -m | --mpi)  NMPI=$2; shift 2 ;;
    -c | --case) ONLY+=("$2"); shift 2 ;;
    -b | --binary) BIN=$2; shift 2 ;;
    -h | --help) echo "usage: $0 [-w WORKDIR] [-m NRANKS] [-c CASE[:HALF[:TOL[:FORMAT]]]]... [-b FUSS_BINARY]"; exit 1 ;;
    *) echo "unknown option: $1" >&2; exit 1 ;;
  esac
done

# -m N: every leg runs the mpi preset's bin/FUSS-mpi on N ranks through Intel MPI's own
# launcher, under timeout 900. -c runs only the cases named (path from the repo root, iterations per
# half, tolerance), instead of the list below: the MPI restart gate is one multi-block case.
SOLVE="./FUSS.sh -p 1 solve"
if [ "$NMPI" -gt 0 ]; then
  [ -n "${I_MPI_ROOT:-}" ] || { echo "-m needs I_MPI_ROOT (the Intel MPI of the mpi preset)"; exit 1; }
  export FUSS_EXE=FUSS-mpi FUSS_MPIRUN="$I_MPI_ROOT/bin/mpirun"
  SOLVE="timeout 900 ./FUSS.sh -p 1 -m $NMPI solve"
fi

mkdir -p "$WORK"
# -b PATH (or FUSS_GATE_BIN): every run takes that executable, copied once into $WORK/.master/bin under the name its
# FUSS.sh looks for (FUSS, or FUSS-mpi under -m), which is then their MASTERDIR; without it, bin/ of this tree as before
MASTERDIR=$ROOT
if [ -n "$BIN" ]; then
  if [ ! -f "$BIN" ] || [ ! -x "$BIN" ]; then echo "no FUSS executable at $BIN"; exit 1; fi
  MASTERDIR="$WORK/.master"
  mkdir -p "$MASTERDIR/bin" && cp "$BIN" "$MASTERDIR/bin/${FUSS_EXE:-FUSS}" || exit 1
fi
fail=0
# the writer of the legs: FUSS_GATE_SYNC=default puts every leg on the default writer, as in run_physics_gates.sh;
# SYNC is the script's own (a value in the environment is not read)
SYNC=; if [ "${FUSS_GATE_SYNC:-}" = default ]; then SYNC=default; fi
pass() { printf '  \033[0;32mPASS\033[0m  %s\n' "$1"; }
bad()  { printf '  \033[0;31mFAIL\033[0m  %s\n' "$1"; fail=$((fail+1)); }

echo "FUSS restart gate"
echo "  work dir : $WORK"
[ -n "$BIN" ] && echo "  binary   : $BIN ($(md5sum < "$BIN" | cut -c1-8))"
echo

# $1 = case path relative to the repo root, $2 = iterations per half
run_case () {
  local case_rel=$1 half=$2 tol=${3:-1.0e-11} fmt=${4:-}   # fmt: a sol-format value, empty = the case's own
  local src="$ROOT/$case_rel"
  local name; name=$(echo "$case_rel${fmt:+ $fmt}" | tr '/ ' '__')
  local cont="$WORK/$name.cont" rst="$WORK/$name.rst"
  local ff=field.tec floor="within the ASCII floor"
  [ "${fmt%% *}" = vtk ] && { ff=field.vtm; floor="within the budget; a binary restart file has no ASCII floor"; }
  if [ -n "$fmt" ] && ! grep -q '^sol-format *=' "$src/input.ini"; then bad "$case_rel: no sol-format key to set to $fmt"; return; fi

  rm -rf "$cont" "$rst"
  for d in "$cont" "$rst"; do
    mkdir -p "$d"
    cp -r "$src/INPUT" "$src/input.ini" "$src/FUSS.sh" "$d/" 2>/dev/null
    [ -d "$src/MESH" ] && cp -r "$src/MESH" "$d/"
    # the BC 302 time file of a pyrolysis case lives at the case root
    cp "$src"/*.dat "$d/" 2>/dev/null || true
    # The copies sit one level deeper than any real case, so point FUSS.sh at
    # the master binary by absolute path instead of counting ../ levels.
    sed -i "s|^MASTERDIR=.*|MASTERDIR=$MASTERDIR|" "$d/FUSS.sh"
    mkdir -p "$d/OUTPUT" "$d/bin"
  done

  set_iters () {  # $1 = dir, $2 = iterations, $3 = newrun
    python3 - "$1/input.ini" "$2" "$3" "$fmt" "${SYNC:-}" <<'PY'
import re, sys
p, it, newrun, fmt, sync = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
s = open(p).read()
def setkey(s, key, val):
    pat = re.compile(r"^(%s\s*=).*$" % re.escape(key), re.M)
    return pat.sub(r"\1 " + val, s) if pat.search(s) else s
s = setkey(s, "newrun", newrun)
s = setkey(s, "iter-threshold", it)
# Convergence and wall-clock limits must not end a leg early, or the two runs
# would stop at different points and the comparison would be meaningless.
s = setkey(s, "res-threshold", "1e-30")
s = setkey(s, "time-threshold", "1e30")
s = setkey(s, "sol-overwrite", "true")
if fmt:
    s = setkey(s, "sol-format", fmt)
if "iter-threshold" not in s:
    s = s.replace("[FUSS-Parameters]", "[FUSS-Parameters]\niter-threshold = " + it, 1)
# many outputs: the legs write without the sync of the default (atomic-output = nosync), which changes no content,
# unless the deck names the key; SYNC=default keeps the default writer
if sync != "default" and not re.search(r"^[ \t]*atomic-output[ \t]*=", s, re.M):
    s, n = re.subn(r"^([ \t]*\[FUSS-IO\].*)$", r"\1\natomic-output = nosync", s, count=1, flags=re.M)
    if n == 0:
        s = s.rstrip("\n") + "\n\n[FUSS-IO]\natomic-output = nosync\n"
open(p, "w").write(s)
PY
  }

  set_iters "$cont" "$((2*half))" "true"
  ( cd "$cont" && $SOLVE ) > "$cont/run.log" 2>&1 \
    || { bad "$case_rel${fmt:+ ($fmt)}: continuous run failed (see $cont/run.log)"; return; }

  set_iters "$rst" "$half" "true"
  ( cd "$rst" && $SOLVE ) > "$rst/run1.log" 2>&1 \
    || { bad "$case_rel${fmt:+ ($fmt)}: first leg failed (see $rst/run1.log)"; return; }

  set_iters "$rst" "$half" "false"
  ( cd "$rst" && $SOLVE ) > "$rst/run2.log" 2>&1 \
    || { bad "$case_rel${fmt:+ ($fmt)}: restarted leg failed (see $rst/run2.log)"; return; }

  local out rc
  out=$(python3 - "$cont/OUTPUT/$ff" "$rst/OUTPUT/$ff" "$tol" <<'PY'
import re, struct, sys

def read_tec(path):
    # every zone (one per block), each variable's values concatenated block after block
    lines = open(path).read().split("\n")
    names = [t.strip('"') for t in lines[0].split("=", 1)[-1].split() if t.strip('"')]  # VARIABLES names, quoted (ORION <= v1.6) or bare (ORION >= v1.7.0 writes `VARIABLES = x y z T ...`)
    zones = [i for i, line in enumerate(lines) if line.lstrip().startswith("ZONE")]
    out = {name: [] for name in names}
    for z, first in enumerate(zones):
        m = re.search(r"I=(\d+),\s*J=(\d+),\s*K=(\d+)", lines[first])
        ni, nj, nk = (int(x) for x in m.groups())
        last = zones[z + 1] if z + 1 < len(zones) else len(lines)
        vals = [float(line) for line in lines[first + 1:last] if line.strip() and not line.lstrip().startswith("DATASETAUXDATA")]
        n_nodal = ni * nj * nk
        n_cell = (ni - 1) * (nj - 1) * max(nk - 1, 1)
        off = 0
        for name in names:
            n = n_nodal if name in ("x", "y", "z") else n_cell
            out[name] += vals[off:off + n]
            off += n
        if off != len(vals):
            print("ZONE-SIZE %s zone %d: %d values for %d expected" % (path, z + 1, len(vals), off))
            sys.exit(2)
    return out, len(zones)

def read_vtm(path):
    # field.vtm lists one StructuredGrid file per block; each holds Points (x y z interleaved) and the cell arrays,
    # raw appended (a byte-count header, then the values), as read_tec returns them
    out, nz = {}, 0
    for f in re.findall(r'file="([^"]+)"', open(path).read()):
        b = open(path[:path.rfind("/") + 1] + f, "rb").read()
        i = b.find(b'<AppendedData encoding="raw">')
        head, base = b[:i].decode(), b.index(b"_", i) + 1
        e = ">" if 'byte_order="BigEndian"' in head else "<"
        hl, hc = (8, "Q") if 'header_type="UInt64"' in head else (4, "I")
        ext = [int(x) for x in re.search(r'<Piece Extent="([^"]+)"', head).group(1).split()]
        ni, nj, nk = ext[1] - ext[0] + 1, ext[3] - ext[2] + 1, ext[5] - ext[4] + 1
        n_nodal, n_cell = ni * nj * nk, (ni - 1) * (nj - 1) * max(nk - 1, 1)
        def arr(tag):
            a = dict(re.findall(r'(\w+)="([^"]*)"', tag))
            if a.get("type") != "Float64" or a.get("format") != "appended":
                print("VTK-ARRAY %s %s: %s %s, expected Float64 appended" % (f, a.get("Name"), a.get("type"), a.get("format")))
                sys.exit(2)
            o = base + int(a["offset"])
            n = struct.unpack(e + hc, b[o:o + hl])[0] // 8
            return a["Name"], list(struct.unpack(e + "%dd" % n, b[o + hl:o + hl + 8 * n]))
        pts = re.search(r"<Points>(.*?)</Points>", head, re.S).group(1)
        _, v = arr(re.search(r"<DataArray[^>]*>", pts).group(0))
        if len(v) != 3 * n_nodal:
            print("ZONE-SIZE %s: %d point values for %d expected" % (f, len(v), 3 * n_nodal))
            sys.exit(2)
        for c, k in enumerate(("x", "y", "z")):
            out.setdefault(k, []).extend(v[c::3])
        for tag in re.findall(r"<DataArray[^>]*>", re.search(r"<CellData>(.*?)</CellData>", head, re.S).group(1)):
            k, v = arr(tag)
            if len(v) != n_cell:
                print("ZONE-SIZE %s %s: %d values for %d expected" % (f, k, len(v), n_cell))
                sys.exit(2)
            out.setdefault(k, []).extend(v)
        nz += 1
    return out, nz

def read_field(path):
    return read_vtm(path) if path.endswith(".vtm") else read_tec(path)

REL_TOL = float(sys.argv[3])   # 1e-11 unless the case passes its own (see the header): the ASCII round-trip floor is ~1e-15

(a, nza), (b, nzb) = read_field(sys.argv[1]), read_field(sys.argv[2])
if nza != nzb or nza == 0:
    print("ZONE-COUNT %d vs %d" % (nza, nzb))
    sys.exit(2)
worst, ok = [], True
compared = set()
# Keys from the header itself, not a literal list: a misspelt literal would pass
# silently. The pyrolysis state (chi_*) and the gas flux travel through the same
# file and are compared whenever they are present; so
# is the type-2 state (p_pg, eta_st, eta_prev, T_prev). Under type 2
# the gas flux mdot_pg and the velocity u_pg_* are DERIVED from differences of
# p (Darcy), and their round-trip floor is the 15-digit quantum of p over the
# cell-to-cell difference: ~5e-12 on mass_balance_1d (dp_cell/p ~ 2e-4), ~1e-8
# on heated0d_type2 (dp_cell/p ~ 1e-7, measured 1.4e-10). They are printed as
# info there, not gated; type 1's mdot_pg (an integral of the production) stays
# gated.
type2 = "p_pg" in a
derived = [k for k in a if type2 and (k == "mdot_pg" or k.startswith("u_pg_"))]
keys = [k for k in a if k not in derived and (k in ("T", "qvol", "x", "y", "z") or k.startswith("chi_")
        or k == "mdot_pg" or k in ("p_pg", "eta_st", "eta_prev", "T_prev"))]
info = []
for key in keys + derived:
    if key not in a or key not in b:
        continue
    compared.add(key)
    if len(a[key]) != len(b[key]):
        print("SIZE-MISMATCH %s" % key)
        sys.exit(2)
    d = max((abs(u - v) for u, v in zip(a[key], b[key])), default=0.0)
    if key.startswith("u_pg_"):
        # a velocity component is scaled by the whole vector: the y and z
        # components of a 1-D case are round-off, and scaled by themselves
        # their round-trip difference reads as O(1)
        scale = max((abs(v) for k2 in a if k2.startswith("u_pg_") for v in a[k2]), default=0.0)
    else:
        scale = max((abs(v) for v in a[key]), default=0.0)
    if key.startswith("chi_") and scale < 1.0e-12:
        # a reaction advancement that never left round-off (frozen kinetics: the
        # remap returns F (1 - chi) to a few ulp, receding_front, 3e-15)
        # is a zero field: compared absolutely, as an all-zero field is
        scale = 0.0
    rel = d / scale if scale > 0.0 else d
    if key in derived:
        info.append((key, rel))
        continue
    worst.append((key, rel))
    if rel > REL_TOL:
        ok = False

# Reported so a zero source is visible as a zero source rather than as a
# coincidental match: two runs that BOTH lost qvol would agree perfectly.
qmax = max((abs(v) for v in a.get("qvol", [0.0])), default=0.0)

if "T" not in compared or "x" not in compared:
    print("MISSING-NAMES: compared %s -- the VARIABLES header was not parsed" % sorted(compared))
    sys.exit(2)
print("  ".join("rel|d%s|=%.2e" % kv for kv in worst) + "   qvol_peak=%.3e" % qmax
      + ("   (%d blocks)" % nza if nza > 1 else "") + ("   budget %.0e" % REL_TOL if REL_TOL != 1.0e-11 else "")
      + ("   info (derived from p, not gated): " + "  ".join("rel|d%s|=%.2e" % kv for kv in info) if info else ""))
sys.exit(0 if ok else 1)
PY
)
  rc=$?
  printf '        %s\n' "$out"
  # The ablating wall (BC 306, R3): each face's recession, wall temperature (the Newton start),
  # recession rate, blowing correction (the Picard start) and lagged B'_pg cross the restart in
  # OUTPUT/bc306-state.dat (17 digits). Compared column by column with the same relative budget, but for B'_pg
  # under type 2 while the chemistry is on: B'_pg = mdot_pg / (rhoeUeCH0 beta) is recomputed every step from the
  # open-face Darcy flux, a difference of p, and so sits at the round-trip floor of the derived fields above (ATC22
  # 1.9e-11 on 2026-10-13, heated0d_type2's mdot_pg 1.4e-10); 1e-9 there, still far below a lost read (4e-2 .. 1).
  # The 1e-9 is a floor set from measured draws, not a physics budget (the 15-digit quantum of p over the cell
  # difference of p, the header's argument, is not computed per case).
  if [ $rc -eq 0 ] && [ -f "$cont/OUTPUT/bc306-state.dat" ]; then
    out=$(python3 - "$cont/OUTPUT/bc306-state.dat" "$rst/OUTPUT/bc306-state.dat" "$cont/OUTPUT/field.tec" <<'PY'
import sys
REL_TOL = 1.0e-11
names = ["s_total", "Tw_prev", "sdot", "beta", "Bpg_lag"]
type2 = "p_pg" in open(sys.argv[3]).readline().split()
tols = {"Bpg_lag": 1.0e-9} if type2 else {}
def rd(path):
    rows = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        t = line.split()
        rows[tuple(int(x) for x in t[:5])] = [float(x) for x in t[5:]]
    return rows
a, b = rd(sys.argv[1]), rd(sys.argv[2])
if sorted(a) != sorted(b) or not a:
    print("FACE-MISMATCH %s vs %s" % (sorted(a), sorted(b)))
    sys.exit(2)
ok, worst = True, []
for c, n in enumerate(names):
    d = max(abs(a[k][c] - b[k][c]) for k in a)
    scale = max(abs(a[k][c]) for k in a)
    rel = d / scale if scale > 0.0 else d
    worst.append((n, rel))
    ok &= rel <= tols.get(n, REL_TOL)
print("bc306-state: " + "  ".join("rel|d%s|=%.2e" % kv for kv in worst) + "   (%d faces%s)" % (len(a),
      ", type 2: B'_pg to 1e-9" if type2 else ""))
sys.exit(0 if ok else 1)
PY
)
    rc=$?
    printf '        %s\n' "$out"
  fi
  if [ $rc -eq 0 ]; then
    pass "$case_rel${fmt:+ ($fmt)}: restart reproduces the continuous run ($floor)"
  else
    bad "$case_rel${fmt:+ ($fmt)}: restarted run differs from the continuous run"
  fi
}

if [ "${#ONLY[@]}" -gt 0 ]; then
  for spec in "${ONLY[@]}"; do
    IFS=: read -r c_rel c_half c_tol c_fmt <<< "$spec"
    SYNC=default run_case "$c_rel" "${c_half:-200}" "${c_tol:-1.0e-11}" "${c_fmt:-}"
  done
else
# The legs write without the sync of the default writer (the same files); qvol_Plate keeps the default (SYNC=default),
# a restart that reads the files the default writer replaced, and so do the -c legs above (the MPI restart gate's) and
# the multigrid numbering leg, whose deck run_label_case edits itself. The binary VTK restart on the default writer is
# the Restart test's (its nominal splits).
SYNC=default run_case "test/steady-state/qvol_Plate"      200
run_case "test/moving-mesh/receding/N040"    200
# pyrolysis: the reaction state chi_* must travel through the restart
# file with T; the budget accumulators restart from zero by design and are not
# compared. 100 iterations per half: the legs run to ~34 s of simulated time
# (the case itself stops at 10 s; the time file holds 1644 K to 60 s).
run_case "test/pyrolysis/energy_audit"       100
# Darcy (mass_balance_1d): time-accurate (quasi-steady = false),
# so the gas pressure carries history across the restart; 200 steps per half
# run to ~17 s, far past the case's own 2 s.
run_case "test/pyrolysis/darcy/mass_balance_1d" 200
# the history fields of the type-2 step (T_prev, eta_prev) under heating and
# kinetics: 200 steps per half (~0.56 s each; 827 K at the restart, 1236 K at the end, reacting); its own
# budget 1e-10, a floor set from measured draws (header): one-digit perturbations of the restart file end 0 ..
# 1.54e-11 apart at this N_half, a lost T_prev or eta_prev 2.7e-8 .. 3.4e-7
TOL_H0D_T2=1.0e-10
run_case "test/pyrolysis/darcy/heated0d_type2"  200 "$TOL_H0D_T2"
# the same case through the binary VTK restart: field.vtm must carry chi_* and the four type-2 columns
# by name (a renamed chi_1 or T_prev is refused now, accepted silently before)
run_case "test/pyrolysis/darcy/heated0d_type2"  200 "$TOL_H0D_T2" "vtk raw"
# quasi-steady type 2 with threshold kinetics (2026-10-13): the gas the stages
# released beyond the prediction waits in (eta_st - eta_prev) p_pg, all three
# restart columns; 800 steps per half (~136 s each, inside the 300 s case) cross many cell fronts
run_case "test/pyrolysis/lit/baum_atreya2007/qs_N100" 800
# the ablating wall BC 306 on a static mesh: the face state of bc306-state.dat (Newton and Picard
# starts, the lagged B'_pg) crosses the restart beside the type-2 fields. 300 steps per half (~1.02 s each) put the
# restart in the 1-1.1 s switch-off ramp, so the second leg never solves with the chemistry on: beta and B'_pg stay
# frozen at the values the file carried and must come back bitwise (a build that skips the read: rel 4e-2 and 1).
# A restart inside the heating would recompute both from the pressure field, whose round-trip floor under type 2
# is ~1e-10 (the derived mdot_pg below), and heal a lost state to ~1e-12 -- measured 2026-10-13, see the header.
run_case "test/pyrolysis/ablation/seb_closure" 300
# law = nodeshift: the receded mesh travels in field.tec, the recession so far (s_total) and the
# resolved min-thickness in bc306-state.dat; 100 steps per half of the receding conjugate case
run_case "test/moving-mesh/conjugate_receding" 100
# pyrolysis on the receding mesh: ATC 2.2's setup, 200 steps per half (~0.74 s each, inside the
# heating, the SEB driving the recession); the case is .slow for the physics suite, not here
run_case "test/pyrolysis/ablation/ATC22" 200
# the coupled ablating wall BC 307 standalone: its exchange values come from the TEST ONLY
# coupled-env-file, its face state crosses the restart in bc306-state.dat as a 306 face's does
run_case "test/pyrolysis/ablation/coupled307/run307" 100
# a 2-D receding slab with the wall smoothing: the receded, smoothed surface and the pyrolysis
# state cross the restart; 6 steps per half (~1 s steps, the case runs 20 s)
run_case "test/pyrolysis/ablation/smoothing/w5" 6
# pyrolysis across a block connection (R5's type-2 variant): chi, p and the gas state of two blocks
# cross the restart; 50 steps per half
run_case "test/moving-mesh/conjugate_receding_t2" 50
# the wall state a receding face sweeps out: Tw_prev crosses the restart in bc306-state.dat, and
# the next step sweeps the solid at it; 140 steps per half of the 280-step front (a restart that loses Tw_prev
# sweeps the surface cell's T at its first step: T 1.6e-4 relative, T_w 0.12 K)
run_case "test/pyrolysis/ablation/receding_front/front" 140

# A two-level multigrid restart. Only level 1 reads the restart file, and every level used to take
# its start time and iteration from its own IOfield, which nothing assigns above level 1: a restarted two-level run
# numbered its iterations from 1 again (measured 2026-10-15 on 2982fc7: 30050 -> 1). Its fields cannot be compared
# with a continuous run -- a restart now goes on at the grid level of its solution (upstream 34b48cb), the
# fine one here -- so this checks the numbering: after the coarse + fine iterations of leg 1 and the fine ones of leg 2
# the iteration column of residual-history.dat runs 1 .. coarse + 2*fine without a
# break, and field.tec's SOLUTIONTIME is -(coarse + 2*fine). $2 = coarse iterations, $3 = fine iterations per leg.
run_label_case () {
  local case_rel=$1 coarse=$2 fine=$3
  local src="$ROOT/$case_rel"
  local name; name=$(echo "$case_rel" | tr '/' '_')
  local d="$WORK/$name.mg" n=$(( coarse + 2 * fine ))
  rm -rf "$d"; mkdir -p "$d"
  cp -r "$src/INPUT" "$src/input.ini" "$src/FUSS.sh" "$d/"
  [ -d "$src/MESH" ] && cp -r "$src/MESH" "$d/"
  sed -i "s|^MASTERDIR=.*|MASTERDIR=$MASTERDIR|" "$d/FUSS.sh"
  mkdir -p "$d/OUTPUT" "$d/bin"
  sed -i "s/^level1-iter = .*/level1-iter = $fine/; s/^level2-iter = .*/level2-iter = $coarse/; \
          s/^res-threshold = .*/res-threshold = 1e-30/; s/^newrun = .*/newrun = true/" "$d/input.ini"
  ( cd "$d" && $SOLVE ) > "$d/run1.log" 2>&1 || { bad "$case_rel: first leg failed (see $d/run1.log)"; return; }
  sed -i "s/^newrun = .*/newrun = false/" "$d/input.ini"
  ( cd "$d" && $SOLVE ) > "$d/run2.log" 2>&1 || { bad "$case_rel: restarted leg failed (see $d/run2.log)"; return; }
  local out rc
  out=$(python3 - "$d/OUTPUT/residual-history.dat" "$d/OUTPUT/field.tec" "$n" <<'PY'
import re, sys
hist, field, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
its = [int(l.split()[0]) for l in open(hist) if l.strip() and not l.lstrip().startswith("#")]
st = [float(x) for x in re.findall(r"SOLUTIONTIME=([-+0-9.Ee]+)", open(field).read())]
ok = its == list(range(1, n + 1)) and st and all(abs(abs(t) - n) < 0.5 for t in st)   # steady: -n from ORION a978930 on
brk = next((k for k in range(1, len(its)) if its[k] != its[k - 1] + 1), None)
print("%d iterations numbered %s .. %s%s; SOLUTIONTIME %s (expected 1 .. %d and %d)"
      % (len(its), its[0] if its else "-", its[-1] if its else "-",
         "" if brk is None else ", break %d -> %d at row %d" % (its[brk - 1], its[brk], brk + 1),
         sorted(set(st)), n, n))
sys.exit(0 if ok else 1)
PY
)
  rc=$?
  printf '        %s\n' "$out"
  if [ $rc -eq 0 ]; then
    pass "$case_rel: a two-level restart continues the iteration count"
  else
    bad "$case_rel: a two-level restart does not continue the iteration count"
  fi
}
run_label_case "test/numerics-features/residual_convergence/mg1" 20 100
fi

echo
if [ "$fail" -eq 0 ]; then
  echo "restart gate passed"
else
  echo "$fail restart check(s) FAILED"
  exit 1
fi
