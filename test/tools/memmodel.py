#!/usr/bin/env python3
"""memmodel.py [--bounds | --gate | CASE ...] -- the array model of FUSS's per-rank memory, the oracle of
the memory gate (test/run_memory_gate.sh): the bounds of every rank's peak come from this model, never from a value
FUSS was measured at.

Every term is an allocation of the tree (the event list below names its site), its bytes = count (from the case:
blocks, cells, nodes, faces, records by type) x bytes per element. Element sizes of derived types come from
types_layout.py, which parses the type definitions with gfortran's layout rules: FUSS's from src/lib/base of this
tree, MORPH's (the packed nodes and the geometry bundle of the metrics) from src/lib/base of the MORPH tree the build
compiled (FUSS_MORPH_TREE, which run_memory_gate.sh -M sets and the test Gate_Memory gives MORPH_PATH; lib/MORPH
when unset), the sources the test TypeSizes parses; the
ghost layers of every block array are gc of src/lib/base/Global_m.f90. Plain reals 8 B, integers and logicals 4 B.

The model REPLAYS the set-up and the first output of one rank (on the receding case gater2 also the two steps before
that output, sol-diter = 2: the remap's and the mesh update's arrays, the face metrics' cell centres; and the step
after it, whose mesh update comes on top of what the output leaves: root's output arrays of every block) as an event
list (alloc / touch / free) and counts the
bytes the rank holds written at each event (live); its bound is their peak, the private resident peak above the floor
of binary + MPI, with glibc's allocator set as the gate runs it (MALLOC_MMAP_THRESHOLD_ = MALLOC_TRIM_THRESHOLD_ =
65536):
  * an array costs RSS only once written (allocate alone touches no page: dir of remote blocks is never written);
  * a block whose chunk (n + 8 rounded up to 16 B) is 192 KiB or more is a mapping of its own, returned at its free,
    and costs the 4 KiB pages its writes touch, its 16 B header's page included: a block written whole costs
    n + 16 B rounded up to pages; an array of the gathers to root, allocated with ghost layers and written on its
    cells only, costs the pages of its cells (Mod_GhostExchange gather_T/matID/qvol_to_root), until IO_Wall's restore
    writes T and matID whole. An allocation whose next statement zero-fills the array (allocate (x(n)); x = 0) may
    be compiled to calloc, and glibc's calloc takes a fresh mapping as it is (its pages are zero already): the
    block then costs the pages the code writes later. The build the gate measures (gfortran 12, -O3 -flto, the mpi
    preset) does so at ccon and c101 of Mod_Darcy.f90, which the code writes at the 101 records only, and at
    arrays the model does not count (below 64 KiB, the time loop's, the 306 records'): the calloc calls of its
    binary. The model counts the pages of those two, the records in bc order. Every other zero fill it counts
    (Allocate_Block, Field_Allocate's source = 0, the Darcy work arrays, root's wall values) is malloc and memset in
    that build, written whole; a build that does not merge the two statements writes ccon and c101 whole too:
    on the type-2 case up to 2.5 MiB more in the baseline state, 1.2 MiB in the two states after it, none
    from compact-null-faces on (derived from this model).
    A block of 64 to 192 KiB is mapped, or carved from the heap's top, which glibc keeps up to
    M_TOP_PAD (128 KiB) above the trim threshold (both seen in traced runs): it is counted in bytes, and the gate's
    page term allows 4 KiB for each (--gate's last column). A smaller block is a heap chunk, its freed space reused
    or, at the top of the heap above 64 KiB, returned. With glibc's defaults neither holds (the mapping threshold
    rises at each free of a mapped block, up to 32 MiB, and freed heap stays resident: mallopt(3)), and a rank holds
    more than its live bytes;
  * the buffer of a file read with nonadvancing input (libgfortran's: ORION's read_whole_line for the initial field,
    IO_BC.f90 Read_Line for the boundary file) doubles up to the file's size, each step freed before the next: one
    block of the next power of two above the size (at least 64 KiB), the sizes of the gate's case files computed here
    (--files; the gate checks them against the files it generates). It lives through the read of the initial field
    (until its zones are in IOinit) and for a moment at the read of the boundary file (after Allocate_BC).
Not modelled (the gate's stated tolerance U covers them): the ghost schedule (Mod_GhostExchange build_ghost_schedule,
kept for the run: its lists, 48 B per connection record across ranks in each direction, and its buffers, gc reals
for T, 4 for Tg and gc per component of each exchanged field in the halo, per such record and direction; on the
gate cases at 8 ranks up to 0.66 MiB of lists and 1.54 MiB in all, on gate3d, derived from this model's partition),
the face metrics a rank allocates, and never writes, for a chimera donor of another rank (Mod_Allocate_Data
Allocate_Remote_Block; no gate case has a chimera face), O(nb) and O(1) arrays, ORION's line buffers, Fortran
temporaries, MPI's own buffers (in the floor, measured by the gate on a twin of each case); on the receding
case, the receding surface's node list and windows (Mod_Recession.f90 smap, win, fc_set), the 306 records' wall
tables, the laws' records, the node-plane exchange and the 306 state's gathers (arrays of the 306 surface's nodes
and faces, or of the blocks), and the mesh update's small work arrays (the face-metric refresh's connection maps
and masks, the nodal rates).

Classes: rank 0 ('root') and the largest other rank ('other', the max over ranks 1..N-1).
States of the code (in the order of the work that makes each rank hold only what it needs; each holds the reductions
of the ones before it; test/memory-bounds.txt names the state its tree is in, on its code-state line):
  baseline            the starting point;
  local-frees         root frees the remote blocks' metrics, a remote neighbour keeps a bounding box of what is read,
                      the 306/307 buffers and the wall copies sized by their records, chig on 101 records only;
  partition-first     the partition before the block arrays, root alone reads the initial field;
  compact-null-faces  the null faces stored apart as 20 B entries;
  blockwise-writes    MORPH's geometry bundle freed on a static mesh, root writes block by block;
  slim-records        a record keeps what every face has, the values of the walls, the connections, the chimera faces
                      and the ablating walls are rows of tables beside the records, one per record of their codes;
  own-values          the ghost stencil, the ghost metric and the fluxes of a record are a row of a table that a rank
                      holds, after the partition, for the records it works on only;
  own-rows            the rows of the walls and of the connections likewise: after the partition a rank holds those of
                      the records it works on only.
Each state is made of items, one per commit (ITEMS); a tree between two states holds the items of the next one up to
its commit and names them on its code-state line, STATE+ITEM+... (--bounds and --gate then add its rows).

  --bounds [STATE+ITEM...]  the bounds file (test/memory-bounds.txt is this output plus its code-state line), with
                the rows of the code state named after it when that lies between two states
  --gate [STATE+ITEM...]  one line per leg: case N class state live blocks-of-64-to-192-KiB (the gate's page
                term), with the legs of the code state named after it as --bounds
  --states      the states, in order, one line
  --files       the bytes of the gate's case files (INPUT/ic.tec, INPUT/bc.txt), one line per case
  CASE ...      the peaks of the named cases at N = 1, 4, 8, in every state, and the phase of each"""
import sys, math, os, copy, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import types_layout as TL

HERE = os.path.dirname(os.path.abspath(__file__))
TYPES = TL.load(os.path.join(HERE, "..", "..", "src", "lib", "base"))
_memo = {}
def tsize(n): return TL.type_size(n, TYPES, _memo)[0]
REC = tsize("fuss_bc_type")         # the boundary record (derived from the declarations: 112 B)
VAL = tsize("bc_val_type")          # the values of a record, a row of the table beside the records (152 B)
BC = REC + VAL                      # before own-values the record held its values: 264 B
def _without(typ, comps, of):       # the size of type `of` with the components `comps` of type `typ` left out
    T2 = copy.deepcopy(TYPES); T2[typ]["comps"] = [c for c in T2[typ]["comps"] if c["name"] not in comps]
    return TL.type_size(of, T2, {})[0]
# compact-null-faces: the record's number in bc.txt (bc_type's rec) is in every stored record; before compact-null-faces
# the record without it. rec fills a 4-byte gap of the record (after the nine integers of a connection): REC_ORD = 0 B
BC0 = (_without("bc_type", ("rec",), "fuss_bc_type") + VAL
       if any(c["name"] == "rec" for c in TYPES["bc_type"]["comps"]) else BC)
REC_ORD = BC - BC0
TENS = tsize("fuss_tensor_3d_type") # 72
VEC = tsize("fuss_vector_3d_type")  # 24
FMET = tsize("fuss_f_metrics_type") # 32
# slim-records: a row of each table beside the records (Advanced_Types_m.f90: the walls 301-305, the connections 101,
# the chimera faces 102 and 104, the ablating walls 306 and 307: 200, 88, 160 and 472 B) and of the tr-bdf2 table of
# the open faces (248 B)
WALL_ROW, CONN_ROW = tsize("bc_wall_type"), tsize("bc_conn_type")
CHIM_ROW, ABL_ROW = tsize("bc_chim_type"), tsize("bc_abl_type")
TR_ROW = tsize("fuss_bc_tr_type")
# before slim-records every record held all of it: today's record without its row indices (aux, tro, val), with its
# values, a row of each table (the ablating walls' without the exchange history of the tr-bdf2 step, which was a part of that step's
# row), the ghost pressure stencil of a connection (6 reals), and the metric of the second ghost cell with both ghost
# cells' lengths and volumes (a tensor, two vectors, two reals), which nothing read: 1320 B. The tr-bdf2 step had a row
# per stored record: today's row of an open face, the two halves of a connection's face flow and that history (304 B)
TR_HIST = ABL_ROW - _without("bc_abl_type", ("pwh", "twh", "nwh"), "bc_abl_type")
BC_FULL = (_without("fuss_bc_type", ("aux", "tro", "val"), "fuss_bc_type") + VAL
           + WALL_ROW + CONN_ROW + CHIM_ROW + ABL_ROW - TR_HIST
           + 6 * 8 + TENS + 2 * VEC + 2 * 8)
TR_REC = TR_ROW + 2 * 8 + TR_HIST
OPEN = (303, 305, 306, 307, 103)    # Darcy_Is_Open: 306, 307 and open-bc-types, whose default the gate's cases keep
# MORPH's types (Morph_Types_m.f90 in the MORPH tree's src/lib/base): the packed nodes and the metrics' bundle
MORPH_TREE = os.environ.get("FUSS_MORPH_TREE") or os.path.join(HERE, "..", "..", "lib", "MORPH")
MORPH_TYPES = TL.load(os.path.join(MORPH_TREE, "src", "lib", "base"))
if not all(t in MORPH_TYPES for t in ("morph_vec3_t", "morph_tens3_t", "morph_face_t")):
    raise SystemExit("memmodel.py: no MORPH types in %s/src/lib/base (the library checked out?)" % MORPH_TREE)
MVEC, MTENS, MFACE = (TL.type_size(t, MORPH_TYPES, {})[0]    # 24, 72, 32
                      for t in ("morph_vec3_t", "morph_tens3_t", "morph_face_t"))
NULL_REC = tsize("bc_null_type") if "bc_null_type" in TYPES else 20  # compact-null-faces: a null face, (b, i, j, k, f): 20 B
STATES = ("baseline", "local-frees", "partition-first", "compact-null-faces", "blockwise-writes", "slim-records",
          "own-values", "own-rows")
# the items of each state, in the order of the commits that bring them; a tree between two states holds the items of
# the next one up to its own commit and names them on its code-state line: STATE+ITEM+...
ITEMS = (("chi-on-connections", "local-frees"),         # chig on 101 records only
         ("root-frees-metrics", "local-frees"),         # root frees the remote blocks' metrics, as every rank does
         ("buffers-by-records", "local-frees"),         # ccon and the wall copies (and the 306/307 buffers) by records
         ("remap-arrays-local", "local-frees"),         # the ALE remap's work arrays: nothing on a static mesh
         ("bounding-boxes", "local-frees"),             # a remote neighbour keeps the bounding box of what is read
         ("partition-before-arrays", "partition-first"),
         ("root-reads-field", "partition-first"),
         ("null-faces-apart", "compact-null-faces"),
         ("blockwise-output", "blockwise-writes"),
         ("static-bundle-free", "blockwise-writes"),
         ("record-tables", "slim-records"),             # the values of some codes' records in tables beside the records
         ("values-by-rank", "own-values"),              # a record's values on the ranks that work on it
         ("rows-by-rank", "own-rows"))                  # the walls' and the connections' rows likewise
def items_of(state):
    """the items of a code state: those of its state and of the states before it, and the items it names"""
    s, extra = state.split("+")[0], state.split("+")[1:]
    if s not in STATES:
        raise ValueError("state %s: the model knows %s" % (state, ", ".join(STATES)))
    nxt = STATES[STATES.index(s) + 1] if s != STATES[-1] else None
    for e in extra:
        if (e, nxt) not in ITEMS:
            raise ValueError("state %s: %s is not an item of %s (its items: %s)"
                             % (state, e, nxt, " ".join(i for (i, m) in ITEMS if m == nxt)))
    return {i for (i, m) in ITEMS if STATES.index(m) <= STATES.index(s)} | set(extra)
def has(state, item):
    """the code in `state` does what `item` brought"""
    if item not in dict(ITEMS): raise ValueError("item %s: the model knows %s" % (item, " ".join(dict(ITEMS))))
    return item in items_of(state)
def _ghost_layers():  # gc of src/lib/base/Global_m.f90: the ghost layers of every block array
    with open(os.path.join(HERE, "..", "..", "src", "lib", "base", "Global_m.f90")) as fh:
        m = re.search(r"^\s*integer\s*::\s*gc\s*=\s*(\d+)", fh.read(), re.M | re.I)
    if not m: raise SystemExit("memmodel.py: no 'integer :: gc = N' in src/lib/base/Global_m.f90")
    return int(m.group(1))
GC = _ghost_layers()
KiB, MiB = 1024.0, 1024.0 ** 2
CHUNK_MIN = 32                      # glibc: smallest chunk (malloc(0..24))

def chunk(n):                        # glibc chunk of a malloc(n): n + 8 rounded up to 16, at least 32
    return max(CHUNK_MIN, (n + 8 + 15) // 16 * 16)
FIXED_THR = 64 * 1024                # MALLOC_MMAP_THRESHOLD_ (and MALLOC_TRIM_THRESHOLD_) as the gate sets them
MAPPED = 192 * 1024                  # a chunk this large is always mapped: the heap's top holds less
def pages(n):                        # the pages of a mapped block of n bytes written whole (its header first)
    return (n + 16 + 4095) // 4096 * 4096
_cells_memo = {}
def cells_pages(dim):
    """the pages a mapped array of 8 B values with ghost layers (1-GC:n+GC each way) touches when written on its cells
    only: its header's page and those of each row of cells"""
    if dim not in _cells_memo:
        ni, nj, nk = dim; I, J = ni + 2 * GC, nj + 2 * GC; pg = {0}
        for k in range(GC, GC + nk):
            for j in range(GC, GC + nj):
                a = 16 + 8 * (GC + I * (j + J * k)); pg.update(range(a // 4096, (a + 8 * ni - 1) // 4096 + 1))
        _cells_memo[dim] = 4096 * len(pg)
    return _cells_memo[dim]

# ---------------------------------------------------------------- cases (gen_memory_case.py + split_blocks.py 4 x 4)
def grid_case(name, NI, NJ, NK, nbi, nbj, flags):
    bi_n, bj_n = NI // nbi, NJ // nbj
    blocks = []
    for bj in range(nbj):
        for bi in range(nbi):
            blocks.append(dict(b=1 + bi + nbi * bj, bi=bi, bj=bj, dim=(bi_n, bj_n, NK)))
    recs = []   # per block: list of (face, ncells, type)
    for B in blocks:
        ni, nj, nk = B["dim"]
        nbrs = {}
        for f, (di, dj) in {1: (-1, 0), 2: (1, 0), 3: (0, -1), 4: (0, 1)}.items():
            ci, cj = B["bi"] + di, B["bj"] + dj
            if 0 <= ci < nbi and 0 <= cj < nbj: nbrs[f] = 1 + ci + nbi * cj
        B["nbrs"] = nbrs
        wall = 303 if "darcy" in flags else 301
        fr = []
        for f in (1, 2, 3, 4, 5, 6):
            n = {1: nj * nk, 2: nj * nk, 3: ni * nk, 4: ni * nk, 5: ni * nj, 6: ni * nj}[f]
            if f in nbrs: t = 101
            elif f in (5, 6) and NK == 1: t = 0
            elif f == 4 and "receding" in flags: t = 306   # the top face ablates, its blocks recede
            else: t = wall
            fr.append((f, n, t))
        B["faces"] = fr
    return dict(name=name, blocks=blocks, flags=set(flags), NK=NK)

# ---------------------------------------------------------------- the case files (gen_memory_case.py, split_blocks.py)
IC_HEAD = ' VARIABLES ="x" "y" "z" T matID'
IC_ZONE = (' ZONE  T = B%d-SP, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-5]=CELLCENTERED), '
           'SOLUTIONTIME=0.000000000000000E+000, STRANDID = 0')
WALL_LINE = {301: 17, 303: 71, 306: 33}   # characters of a wall record's value line (gen_memory_case.py, wline, w306)

def file_sizes(case):
    """bytes of the split case's INPUT/ic.tec (one value per line, ' %.15E': 23 B with its line feed, 24 B with a
    minus sign: z = -W/2 on the first node layer of a slab) and INPUT/bc.txt (a record's first line 49 B, then a
    connection's line 73 B or a wall's value line)"""
    ic = len(IC_HEAD) + 1
    for B in case["blocks"]:
        ni, nj, nk = B["dim"]
        nn, nc = (ni + 1) * (nj + 1) * (nk + 1), ni * nj * nk
        ic += len(IC_ZONE % (B["b"], ni + 1, nj + 1, nk + 1)) + 1 + 23 * (3 * nn + 2 * nc)
        if case["NK"] == 1: ic += (ni + 1) * (nj + 1)
    bc = sum(n * (49 + (73 if t == 101 else (0 if t == 0 else WALL_LINE[t] + 1)))
             for B in case["blocks"] for (f, n, t) in B["faces"])
    return dict(ic=ic, bc=bc)

CASES = {   # the gate's cases and their floor twins (run_memory_gate.sh: gen_memory_case.py, then split 4 x 4)
    "gate2d": grid_case("gate2d", 400, 400, 1, 4, 4, []),
    "gatet2": grid_case("gatet2", 400, 400, 1, 4, 4, ["pyro", "darcy"]),
    "gate3d": grid_case("gate3d", 64, 64, 64, 4, 4, []),
    "tw2d":   grid_case("tw2d", 16, 16, 1, 4, 4, []),
    "twt2":   grid_case("twt2", 16, 16, 1, 4, 4, ["pyro", "darcy"]),
    "tw3d":   grid_case("tw3d", 16, 16, 16, 4, 4, []),
    "gater2": grid_case("gater2", 400, 400, 1, 4, 4, ["pyro", "darcy", "receding"]),   # gatet2, receding
    "twr2":   grid_case("twr2", 16, 16, 1, 4, 4, ["pyro", "darcy", "receding"]),
}
NSUB = 0     # the type-2 cases take tensor_linear_2d's pyrolysis.dat: nPyroReac[1] = nPyroReac[2] = 0

def counts(dim):
    ni, nj, nk = dim
    return dict(G=(ni + 2 * GC) * (nj + 2 * GC) * (nk + 2 * GC), C=ni * nj * nk, Nn=(ni + 1) * (nj + 1) * (nk + 1),
                F1=(ni + 1) * nj * nk, F2=ni * (nj + 1) * nk, F3=ni * nj * (nk + 1), Gm=(ni + 2) * (nj + 2) * (nk + 2),
                FM=max(ni - 1, 0) * nj * nk + ni * max(nj - 1, 0) * nk + ni * nj * max(nk - 1, 0))

def lpt(case, N):    # partition_blocks: largest first, ties in mesh order, rank with the least load (first minimum)
    load = [0] * N; own = {}
    order = sorted(case["blocks"], key=lambda B: (-counts(B["dim"])["C"], B["b"]))
    for B in order:
        r = min(range(N), key=lambda x: (load[x], x)); own[B["b"]] = r; load[r] += counts(B["dim"])["C"]
    return own

# ---------------------------------------------------------------- the allocator
class Heap:
    def __init__(s):
        s.live = {}; s.mm = {}; s.touched = {}
        s.lo = 0.0; s.peak_lo = 0.0; s.where_lo = ""; s.phase = ""
        s.nalloc = 0; s.nmm = 0
    def alloc(s, key, n, touch=True, part=None):
        if n <= 0: n = 0
        s.nalloc += 1
        mm = chunk(n) >= MAPPED
        s.live[key] = n; s.mm[key] = mm
        if FIXED_THR <= chunk(n) < MAPPED: s.nmm += 1   # mapped or carved from the heap's top: the page term
        if touch: s.touch(key, part)
    def touch(s, key, part=None):
        """the block written (whole, or the pages part of a mapped block): its written size counted once"""
        if key not in s.live: return
        full = pages(s.live[key]) if s.mm[key] else chunk(s.live[key])
        new = min(full, part) if (part is not None and s.mm[key]) else full
        old = s.touched.get(key, 0)
        if new <= old: return
        s.touched[key] = new
        s.lo += new - old       # the live, written bytes
        s._peak()
    def free(s, key):
        if key not in s.live: return
        s.live.pop(key); s.mm.pop(key)
        s.lo -= s.touched.pop(key, 0)                  # unmapped at once, or a heap chunk free again
    def _peak(s):
        if s.lo > s.peak_lo: s.peak_lo, s.where_lo = s.lo, s.phase

# ---------------------------------------------------------------- one rank's set-up and first output
def replay(case, N, rank, state, detail=False):
    H = Heap(); fl = case["flags"]; own = lpt(case, N)
    blocks = case["blocks"]; nb = len(blocks)
    local = {B["b"] for B in blocks if own[B["b"]] == rank}
    is_root = rank == 0
    pyro, darcy = "pyro" in fl, "darcy" in fl
    moving = "receding" in fl                # law = nodeshift, the 306 face's blocks recede
    tr = darcy and "tr" in fl
    nchi = NSUB if pyro else 0; ndar = (7 if tr else 4) if darcy else 0
    allrec = [(B["b"], f, n, t) for B in blocks for (f, n, t) in B["faces"]]
    nrec = sum(n for (_, _, n, _) in allrec)
    nnull = sum(n for (_, _, n, t) in allrec if t == 0)
    nstored = nrec - nnull if has(state, "null-faces-apart") else nrec
    n101 = sum(n for (_, _, n, t) in allrec if t == 101)
    nwall = sum(n for (_, _, n, t) in allrec if 301 <= t <= 307)
    # the rows of the tables beside the records (Check_BC counts them; Table_Of of IO_BC.f90 names each code's table)
    nrow_w = sum(n for (_, _, n, t) in allrec if 301 <= t <= 305)
    nrow_h = sum(n for (_, _, n, t) in allrec if t in (102, 104))
    nrow_a = sum(n for (_, _, n, t) in allrec if t in (306, 307))
    nopen = sum(n for (_, _, n, t) in allrec if t in OPEN)
    n_local = sum(n for (b, _, n, t) in allrec if b in local and (not has(state, "null-faces-apart") or t != 0))
    # the connections into a block of another rank whose source block is local (Fill_Ghost_Cell's local_bs_idx)
    nbsx = sum(n for B in blocks for (f, n, t) in B["faces"] if t == 101 and B["b"] not in local and B["nbrs"][f] in local)
    # the 101 records in record order (bc: block by block, face by face, as Assemble's loop over n_bf reads it),
    # as runs (first, count): their indices among the stored records, and their ordinals among the 101 records
    run101, run101_local, ord101_local, i, o = [], [], [], 1, 1
    for (b, f, n, t) in allrec:
        if t == 0 and has(state, "null-faces-apart"): continue
        if t == 101:
            run101.append((i, n))
            if b in local: run101_local.append((i, n)); ord101_local.append((o, n))
            o += n
        i += n
    terms = {}
    def A(key, n, touch=True, cls="", part=None):
        H.alloc(key, n, touch, part); terms[key] = (n, cls)
    sizes = file_sizes(case)
    def readbuf(tag, size):
        # the buffer of a file read with nonadvancing input: one block of the next power of two above the file's size
        n = 65536
        while n < size: n *= 2
        A(("readbuf", tag), n)
    # remote neighbours of local blocks (across 101) and the source blocks of their connections
    rnb = sorted({B2 for B in blocks if B["b"] in local for B2 in B["nbrs"].values() if B2 not in local})

    # 1. Read_IC (IO_Solution.f90: ORION reads every zone into IOinit, copied into IOfield, IOinit freed at return)
    H.phase = "read"
    reads = [B for B in blocks] if (not has(state, "root-reads-field") or is_root) else []
    if reads: readbuf("ic", sizes["ic"])
    for B in reads:
        c = counts(B["dim"])
        A(("IOinit.mesh", B["b"]), 24 * c["Nn"]); A(("IOinit.vars", B["b"]), 8 * 2 * c["C"])
    H.free(("readbuf", "ic"))
    for B in reads:
        c = counts(B["dim"])
        A(("IOfield.mesh", B["b"]), 24 * c["Nn"]); A(("IOfield.vars", B["b"]), 8 * (3 + nchi + ndar) * c["C"])
    for B in reads:
        H.free(("IOinit.mesh", B["b"])); H.free(("IOinit.vars", B["b"]))
    nv = 3 + nchi + ndar                                            # the variables of IOfield (Read_vtk_tec)
    rx = has(state, "root-reads-field") and N > 1 and not is_root  # partition-first: root alone reads, the others receive

    def geometry():
        # partition-first: Setup_Block_Geometry (Mod_Allocate_Data.f90), before the boundary conditions: every block's
        # nodes on every rank; a rank other than root lands each block's nodes from root's broadcast in a block-sized
        # buffer
        H.phase = "geometry"
        for B in blocks:
            c = counts(B["dim"])
            A(("node", B["b"]), VEC * c["Nn"], cls="ALL")
            if rx:
                A(("meshbuf", B["b"]), 24 * c["Nn"]); H.free(("meshbuf", B["b"]))

    def data():
        # 2. Setup_Data_Structure (Mod_Allocate_Data.f90): before partition-first Allocate_Block for every block on
        # every rank (nodes included), arrays zeroed; from partition-first on, after the partition, block by block:
        # Allocate_Block for a local block, for a remote one what the rank reads of it (Allocate_Remote_Block: gam_pg
        # over the bounding box of the source cells of the local 101 records, connection_source_boxes); a rank other
        # than root receives a local block's values from root in a block-sized buffer (IOfield%block(b)%vars), freed
        # after the copy
        H.phase = "data"
        for B in blocks:
            b = B["b"]; c = counts(B["dim"]); full = (not has(state, "partition-before-arrays")) or (b in local)
            if not has(state, "partition-before-arrays"): A(("node", b), VEC * c["Nn"], cls="ALL")
            if not full:
                if has(state, "partition-before-arrays") and darcy and b in rnb:
                    A(("gam_pg.box", b), 8 * 9 * source_box(B, local))
                if moving:   # Allocate_Remote_Block: node_disp of every remote block, zeroed; a 306 owner keeps
                    # its face metrics over the box of its 306 faces (Keep_306_Dir_Boxes), zeroed
                    A(("node_disp", b), VEC * c["Nn"])
                    for (f, n, t) in B["faces"]:
                        if t == 306: A(("dirbox306", b, f), FMET * n)
                continue
            if rx: A(("rx", b), 8 * nv * c["C"])
            arrays(B, b, c)
            if rx: H.free(("rx", b))

    def arrays(B, b, c):
        A(("M", b), TENS * c["G"]); A(("dl", b), VEC * c["G"]); A(("vol", b), 8 * c["G"])
        for d in (1, 2, 3):
            A(("dir%d" % d, b), FMET * c["F%d" % d], touch=False)   # written by MORPH's copy-back on local blocks only
        for v in ("T", "TO", "R", "matID", "qvol"): A((v, b), 8 * c["G"])
        A(("dtlocal", b), 8 * c["C"])
        if moving:   # Allocate_Block: the previous volumes, the swept volumes, the nodes' displacement, zeroed
            A(("vol_old.f", b), 8 * c["G"]); A(("dV_swept.f", b), 8 * 6 * c["C"]); A(("node_disp", b), VEC * c["Nn"])
        if pyro:
            for v in ("rho_s", "k_s", "cp_s", "mdot_pg"): A((v, b), 8 * c["C"])
            for v in ("chi",): A((v, b), 8 * nchi * c["G"])
            for v in ("chiO", "dchi"): A((v, b), 8 * nchi * c["C"])
        if darcy:
            A(("p_pg", b), 8 * c["G"])
            for v in ("p_pgO", "p_new", "eta_pg", "eta_prev", "eta_st", "eta_stO", "pi_pg", "T_prev"):
                A((v, b), 8 * c["C"])
            A(("u_pg", b), 8 * 3 * c["C"]); A(("gam_pg", b), 8 * 9 * c["C"])
            if tr:  # Allocate_Block: the managed rows of the tr-bdf2 option
                for v in ("p_prev", "eta_st_prev", "dt_prev"): A((v, b), 8 * c["C"])

    def bc():
        # 3. Setup_BC (IO_BC.f90: Allocate_BC bc(nbound); chig per record under pyrolysis)
        H.phase = "bc"
        items_of(state)                                                  # refuses a state the model does not know
        slim = has(state, "record-tables")
        byrank = has(state, "values-by-rank")
        A(("bc",), ((BC0 - (VAL if byrank else 0) if slim else BC_FULL - REC_ORD)
                    + (REC_ORD if has(state, "null-faces-apart") else 0)) * nstored, cls="ALL")
        # own-values (Allocate_BC): the values of the records in a table of their own, a row for every record until
        # the partition
        if byrank: A(("bcv",), VAL * nstored, cls="ALL")
        if slim:
            # slim-records (Allocate_BC): the tables beside the records, a row per record of their codes, every row
            # given its default values (written whole); under the Darcy closure the ghost pressure stencil of the
            # connections, zeroed (malloc and memset in the gate's build: no calloc call of its binary is in IO_BC.f90);
            # under the tr-bdf2 option (no gate case sets it) the two halves of a connection's face flow, zeroed
            A(("bcw",), WALL_ROW * nrow_w, cls="ALL"); A(("bcc",), CONN_ROW * n101, cls="ALL")
            A(("bch",), CHIM_ROW * nrow_h, cls="ALL"); A(("bca",), ABL_ROW * nrow_a, cls="ALL")
            if darcy: A(("bcpg",), 8 * 6 * n101, cls="ALL")
            if tr: A(("bcaif",), 8 * 2 * n101, cls="ALL")
        elif tr: A(("bc.tr",), TR_REC * nstored, cls="ALL")  # bctr, a row per stored record under the tr-bdf2 option only
        if has(state, "null-faces-apart"):
            A(("nul",), NULL_REC * nnull, cls="ALL")
        readbuf("bc", sizes["bc"]); H.free(("readbuf", "bc"))   # Read_BCfile, after Allocate_BC
        if slim and tr: A(("bc.tr",), TR_ROW * nopen, cls="ALL")  # bctr, a row per open face, once the records are read
        if pyro:
            nchig = (n101 if has(state, "chi-on-connections") else nstored)
            H.nalloc += nchig
            A(("chig",), CHIG_TOTAL(nchig), cls="ALL")

    def recession():
        # Setup_Recession (Mod_Recession.f90, law = nodeshift; after Setup_BC): every block's boundary nodes, sorted
        # by their coordinates (bx, bid, perm), freed at its return
        if not moving: return
        H.phase = "recession"
        nbn = sum((d[0] + 1) * (d[1] + 1) * (d[2] + 1) - max(d[0] - 1, 0) * max(d[1] - 1, 0) * max(d[2] - 1, 0)
                  for d in (B["dim"] for B in blocks))     # n_boundary_nodes
        A(("rec.bx",), 8 * 3 * nbn); A(("rec.bid",), 4 * 4 * nbn); A(("rec.perm",), 4 * nbn)
        for k in ("bx", "bid", "perm"): H.free(("rec." + k,))

    # the order of the set-up: before partition-first the arrays of every block, then the boundary conditions; from
    # partition-first on the nodes, the boundary conditions and the partition, then the arrays (Wrap_Setup.f90).
    # Check_IC_Values, Check_State: no allocation
    if has(state, "partition-before-arrays"):
        geometry(); bc(); recession()
        # own-values (keep_own_values, right after the partition): the rows of the records the rank works on, those
        # of its blocks and the connections whose source block is its own, copied to a table of their own; the table
        # of every record freed. With every record the rank's own (one rank) nothing moves
        if has(state, "values-by-rank") and n_local + nbsx < nstored:
            H.phase = "partition"
            A(("bcv.own",), VAL * (n_local + nbsx)); H.free(("bcv",))
        # own-rows (keep_own_rows, after keep_own_values): the rows of the walls of the rank's blocks and of the
        # connections it works on (those of its blocks, those whose source block is its own), copied to tables of
        # their own with the ghost pressure stencil, the halves of the face flow and, under pyrolysis, a ghost chi
        # stencil allocated for each kept connection; then the whole tables freed, the stencils of their rows with
        # them. With every row the rank's own (one rank) nothing moves
        nw_own = sum(n for (b, _, n, t) in allrec if b in local and 301 <= t <= 305)
        nc_own = sum(n for (b, _, n, t) in allrec if b in local and t == 101) + nbsx
        if has(state, "rows-by-rank") and (nw_own < nrow_w or nc_own < n101):
            H.phase = "partition"
            A(("bcw.own",), WALL_ROW * nw_own); A(("bcc.own",), CONN_ROW * nc_own)
            if darcy: A(("bcpg.own",), 8 * 6 * nc_own)
            if tr: A(("bcaif.own",), 8 * 2 * nc_own)
            if pyro:
                H.nalloc += nc_own
                A(("chig.own",), CHIG_TOTAL(nc_own))
            for k in ("bcw", "bcc", "bcpg", "bcaif", "chig"): H.free((k,))
        data()
    else:
        data(); bc(); recession()
    # 4. partition, schedules (small), build_local_bc_index (Mod_GhostExchange.f90)
    H.phase = "partition"
    A(("local_bc_idx",), 4 * n_local); A(("local_bf_idx",), 4 * n_local)
    if has(state, "null-faces-apart"):   # local_nul_idx: the null faces of the rank's blocks, indices into nul
        A(("local_nul_idx",), 4 * sum(n for (b, _, n, t) in allrec if b in local and t == 0))
    # 5. Darcy_Setup_Blocks (Mod_Darcy.f90: gconn(nbound) and, from local-frees on, the 101 ordinal c101(nbound) of
    #    Setup_Groups; ccon(nbound), from local-frees on ccon(n101); wk of local blocks, wk(bs)%g remote)
    H.phase = "darcy"
    if darcy:
        # ccon and c101 come from calloc in the gate's build (the header): the pages of the entries the code writes,
        # the local 101 records for ccon (the first step's assembly), every 101 record for c101 (Setup_Groups)
        A(("ccon",), 8 * (n101 if has(state, "buffers-by-records") else nstored),
          part=entry_pages(ord101_local if has(state, "buffers-by-records") else run101_local, 8))
        A(("gconn",), 4 * nstored)
        if has(state, "buffers-by-records"): A(("c101",), 4 * nstored, part=entry_pages(run101, 4))
        for b in sorted(local):
            c = counts([x for x in blocks if x["b"] == b][0]["dim"])
            for v, nc in WK:                                          # ten arrays, zeroed
                A(("wk", b, v), 8 * nc * c["C"])
            for v, nc in (WK_TR if tr else ()):                       # tr-bdf2 only
                A(("wk.tr", b, v), 8 * nc * c["C"])
        for b in rnb:
            B = [x for x in blocks if x["b"] == b][0]; c = counts(B["dim"])
            A(("wk.g", b), 8 * 9 * (source_box(B, local) if has(state, "bounding-boxes") else c["C"]))
    # 6. Setup_Metrics (Mod_Metrics.f90: MORPH per local block; Lib_Stencil_Metrics.f90 Setup_Face_Metrics: xc, fm, bm)
    H.phase = "metrics"
    for b in sorted(local):
        B = [x for x in blocks if x["b"] == b][0]; c = counts(B["dim"])
        A(("pack", b), MVEC * c["Nn"])   # pack_nodes, Adapter_Morph.f90
        g = ("geom", b) if (moving or not has(state, "static-bundle-free")) else ("geom", 0)
        A(g + ("vol",), 8 * c["Gm"]); A(g + ("vol_old",), 8 * c["Gm"]); A(g + ("M",), MTENS * c["Gm"])
        A(g + ("dl",), MVEC * c["Gm"]); A(g + ("dV",), 8 * 6 * c["C"])           # dV_swept(6, i, j, k)
        for d in (1, 2, 3): A(g + ("dir%d" % d,), MFACE * c["F%d" % d])
        for d in (1, 2, 3): H.touch(("dir%d" % d, b))                 # the copy-back writes the block's dir
        if has(state, "static-bundle-free") and not moving:  # blockwise-writes: freed after the copy-back
            # (a static mesh; a moving one keeps it: Morph_Update rewrites it every step)
            for k in ("vol", "vol_old", "M", "dl", "dV", "dir1", "dir2", "dir3"): H.free(g + (k,))
        H.free(("pack", b))       # node, a local of Adapter_Block_Metrics: freed at its return, after the bundle
    for B in blocks:                                                 # xc of every block on every rank
        c = counts(B["dim"]); A(("xc", B["b"]), 24 * c["Gm"])
    for b in sorted(local):
        B = [x for x in blocks if x["b"] == b][0]; c = counts(B["dim"])
        A(("fm", b), TENS * c["FM"])
        for (f, n, t) in B["faces"]:
            if 301 <= t <= 307: A(("bm.w", b, f), (TENS * 2 + 0) * n); A(("bm.ws", b, f), 4 * n)
            if t == 101 and f in (2, 4): A(("bm.c", b, f), TENS * n)
    for B in blocks: H.free(("xc", B["b"]))
    # 7. deallocate_remote_computation_data (Mod_Allocate_Data.f90)
    H.phase = "dealloc"
    for B in blocks:
        b = B["b"]
        if b in local: continue
        for v in ("TO", "R", "dtlocal", "qvol", "rho_s", "k_s", "cp_s", "mdot_pg", "chi", "chiO", "dchi", "p_pg", "p_pgO",
                  "u_pg", "p_new", "eta_pg", "eta_prev", "eta_st", "eta_stO", "pi_pg", "T_prev", "T", "matID",
                  "p_prev", "eta_st_prev", "dt_prev", "vol_old.f", "dV_swept.f"):   # (+ a moving mesh's history)
            H.free((v, b))
        if darcy and b in rnb and has(state, "bounding-boxes") and not has(state, "partition-before-arrays"):  # the box copied out, the whole freed
            A(("gam_pg.box", b), 8 * 9 * source_box(B, local))
        if not (darcy and b in rnb) or has(state, "bounding-boxes"): H.free(("gam_pg", b))
        if has(state, "root-frees-metrics") or not is_root:                                # local-frees: root frees them too
            for v in ("M", "dl", "vol", "dir1", "dir2", "dir3"): H.free((v, b))
    # 8. Setup_Output_Solution (IO_Solution.f90): every rank frees its IOfield vars and re-allocates Onvar; then root
    #    sets up the wall output (Initialize_Wall_File)
    H.phase = "outsetup"
    # Set_Wall_Variables (IO_Wall.f90): the wall output's columns, 7 with an ablating wall (306, 307), else 2
    onwall = 7 if any(t in (306, 307) for (_, _, _, t) in allrec) else 2
    onvar = 7 + (2 + 0 + 0 + 1 + 3 + 3 if darcy else 0) + (nchi if pyro else 0) + (3 if tr else 0)
    for B in reads:
        c = counts(B["dim"]); H.free(("IOfield.vars", B["b"]))
        A(("IOfield.vars2", B["b"]), 8 * onvar * c["C"], touch=False)
    # Initialize_Wall_File (IO_Wall.f90), root only (Wrap_Setup.f90): per face of a block that carries a wall record
    # (viscous_flag), whatever its records, its nodes (3 reals each) and the wall values of the face's cells (Onwall
    # each), kept for the run; the values are zeroed at their allocation (a cell of a null face has no record and
    # keeps 0), malloc and memset in the gate's build: written whole
    if is_root:
        for B in blocks:
            ni, nj, nk = B["dim"]
            for f in sorted(set(f for (f, n, t) in B["faces"] if 301 <= t <= 307)):
                nn = {1: (nj + 1) * (nk + 1), 2: (nj + 1) * (nk + 1), 3: (ni + 1) * (nk + 1), 4: (ni + 1) * (nk + 1),
                      5: (ni + 1) * (nj + 1), 6: (ni + 1) * (nj + 1)}[f]
                nc = {1: nj * nk, 2: nj * nk, 3: ni * nk, 4: ni * nk, 5: ni * nj, 6: ni * nj}[f]
                A(("IOwall.mesh", B["b"], f), 8 * 3 * nn); A(("IOwall.vars", B["b"], f), 8 * onwall * nc)
    # 9. first solution write (root fills IOfield vars; the gathers to root of Mod_GhostExchange.f90 keep remote T,
    #    matID, qvol with ghosts) and the wall write (IO_Wall.f90 Extract_Properties_From_BC, kept copies)
    # 8b. a moving mesh with pyrolysis: the steps before that write (sol-diter = 2), each Update_Mesh and the
    #    pyrolysis remap: the remap's work arrays, kept for the run (Mod_ALE_Remap.f90), each receding block's
    #    nodal shift (Adapter_Morph.f90 law_shift_, kept), and Update_Mesh's packed nodes and their copy, one
    #    block at a time, freed at its return
    def mesh_update_nodes(B):
        # Update_Mesh's packed nodes of a local block and their copy (Adapter_Morph.f90), freed at its return
        c = counts(B["dim"])
        A(("upd.node",), MVEC * c["Nn"]); A(("upd.node_old",), MVEC * c["Nn"])
        H.free(("upd.node",)); H.free(("upd.node_old",))
    def face_metric_centres():
        # then Update_Mesh refreshes the face metrics (Lib_Stencil_Metrics.f90 Setup_Face_Metrics): the cell centres
        # xc of every block on every rank, written whole, freed at its return
        for B in blocks:
            c = counts(B["dim"]); A(("xc.step", B["b"]), 24 * c["Gm"])
        for B in blocks: H.free(("xc.step", B["b"]))
    if moving and pyro:
        H.phase = "step"
        rb = [B for B in blocks if B["b"] in local] if has(state, "remap-arrays-local") else list(blocks)
        rb306 = [B for B in rb if any(t == 306 for (_, _, t) in B["faces"])]
        cmax = max([counts(B["dim"])["C"] for B in rb] or [0])   # the largest block (of this rank)
        nq = 5 + NSUB + (2 if tr else 0)         # QM - 1 + nsub, + 2 under tr-bdf2 (Remap_Pyrolysis_ALE)
        n306 = sum(n for (_, _, n, t) in allrec if t == 306)
        A(("remap.qo",), 8 * nq * cmax); A(("remap.qn",), 8 * nq * cmax); A(("remap.moved",), 4 * cmax)
        nw = (7 if tr else 5) + NSUB             # the wall vector under type 2 (Remap_Pyrolysis_ALE)
        # the per-face work arrays (Remap_Columns_Setup): a column per wall face (301-307) of the rank (qwall, wwall,
        # twall), per wall or shared face (101) of the rank (qface); none for the other records
        nwall_ = sum(n for (b, _, n, t) in allrec if b in local and 301 <= t <= 307)
        nconn_ = sum(n for (b, _, n, t) in allrec if b in local and t == 101)
        for k, m, c in (("qwall", nq, nwall_), ("wwall", nw, nwall_), ("qface", 3, nwall_ + nconn_), ("twall", 1, nwall_)):
            A(("remap." + k,), 8 * m * max(c, 1))
        A(("remap.lrec",), 4 * max(nstored, 1))
        for B in rb:                             # bmap: an index array for each face of the block that holds records
            fr = [n for (f, n, t) in B["faces"] if t != 0 or not has(state, "null-faces-apart")]
            A(("remap.bmap", B["b"]), 4 * sum(fr))     # (none for the null faces, kept apart: the k faces of a 2-D block)
        # the rows of the partner's gas histories at the shared faces of the rank's receding blocks (Remap_Rows_Setup:
        # 8 nh gc B a row, nh = 3, 5 under tr-bdf2, gc = 2) and their map over the rows of the rank's connections table
        # (4 B a row), only where such a face exists. Not listed: the partners' values on their way between ranks,
        # 8 gc nw B per entry, freed within the step
        recb = {B["b"] for B in blocks if any(t == 306 for (_, _, t) in B["faces"])}
        nrow_ = sum(n for (b, _, n, t) in allrec if b in local and b in recb and t == 101)
        if nrow_:
            ntab = (nconn_ + nbsx) if has(state, "rows-by-rank") else n101
            A(("remap.hrow",), 8 * (5 if tr else 3) * 2 * nrow_); A(("remap.crow",), 4 * ntab)
        for B in blocks:
            if B["b"] not in local: continue
            ni_, nj_, nk_ = B["dim"]
            for (f, n, t) in B["faces"]:            # the shifted face's nodes (law_shift_(b)%disp)
                if t == 306: A(("law_shift", B["b"]), MVEC * {1: (nj_ + 1) * (nk_ + 1), 2: (ni_ + 1) * (nk_ + 1),
                                                            3: (ni_ + 1) * (nj_ + 1)}[(f + 1) // 2])
            mesh_update_nodes(B)
        face_metric_centres()
    H.phase = "output"
    # blockwise-writes (IO_Solution.f90 Write_vtk_tec, block by block): the arrays of one block travel in turn, in this
    # order -- T, matID, qvol, then the rows by code (Field_List_m output rows with managed and output, in list order;
    # TO under type 2; p_pgO, eta_stO under tr-bdf2): (name, values per cell, ghosts) -- each through a buffer of the
    # block's cells x values (Mod_GhostExchange gathers; one element when empty)
    seq = [("T", 1, "G"), ("matID", 1, "G"), ("qvol", 1, "G")]
    if pyro: seq += [("chi", nchi, "G"), ("rho_s", 1, "C"), ("mdot_pg", 1, "C")]
    if darcy:
        seq += [("p_pg", 1, "G"), ("u_pg", 3, "C"), ("eta_prev", 1, "C"), ("eta_st", 1, "C"), ("T_prev", 1, "C")]
        if tr: seq += [("p_prev", 1, "C"), ("eta_st_prev", 1, "C"), ("dt_prev", 1, "C")]
        seq += [("TO", 1, "G")]
        if tr: seq += [("p_pgO", 1, "C"), ("eta_stO", 1, "C")]
    if has(state, "blockwise-output") and not is_root:  # the owner's send buffers, block by block
        for b in sorted(local):
            c = counts([x for x in blocks if x["b"] == b][0]["dim"])
            for (v, nc, gh) in seq: A(("sbuf", b, v), 8 * max(nc * c["C"], 1)); H.free(("sbuf", b, v))
            if moving: A(("nodebuf", b), 24 * c["Nn"]); H.free(("nodebuf", b))   # gather_node_to_root's send
    if is_root:
        for B in blocks:
            b = B["b"]; c = counts(B["dim"])
            # the type-2 output rows root gathers (Field_List_m rows with managed and output, + TO by code;
            # + p_pgO, eta_stO by code and the three tr-bdf2 rows under the key): cells x components, ghosts where noted
            rows_C = 0 if not darcy else (2 + 3 + 3) + (5 if tr else 0)  # rho_s mdot_pg; u_pg(3); eta_prev eta_st T_prev
            rows_G = 0 if not darcy else 2                                  # p_pg, TO with ghosts
            if moving and b not in local:   # gather_node_to_root (Write_vtk_tec): the block's current nodes
                A(("nodebuf", b), 24 * c["Nn"]); H.free(("nodebuf", b))
            if has(state, "blockwise-output") and b not in local:
                # root: per array the receive buffer, then root's copy of the array (T, matID, qvol not zeroed and
                # written on their cells only, the rows zeroed by Field_Allocate), the buffer freed; once the
                # block's variables are filled its arrays are freed
                for (v, nc, gh) in seq:   # T, matID, qvol written on their cells only
                    A(("rbuf", b, v), 8 * max(nc * c["C"], 1))
                    A((v + ".o", b), 8 * nc * c[gh], part=cells_pages(B["dim"]) if v in ("T", "matID", "qvol") else None)
                    H.free(("rbuf", b, v))
                H.touch(("IOfield.vars2", b))
                for (v, nc, gh) in seq: H.free((v + ".o", b))
                continue
            if b not in local:
                for v in ("T", "matID", "qvol"): A((v + ".g", b), 8 * c["G"], part=cells_pages(B["dim"]))
                if rows_C or rows_G: A(("rows.g", b), 8 * (rows_G * c["G"] + rows_C * c["C"]))
            H.touch(("IOfield.vars2", b))
    nwall_rec = nwall
    A(("wall_buf",), 8 * onwall * nwall_rec)
    for B in blocks:
        b = B["b"]; c = counts(B["dim"])
        held = (b in local) or (is_root and not has(state, "blockwise-output"))
        if held: A(("kept.T", b), 8 * c["G"]); A(("kept.matID", b), 8 * c["G"])
    nkept = n_local + nbsx if has(state, "buffers-by-records") else nstored
    A(("kept_Tg",), 8 * 6 * nkept); A(("kept_matIDg",), 8 * nkept)        # Tg(6) and matIDg of each
    for B in blocks:                                                 # IO_Wall restores T and matID from its copies
        H.touch(("T.g", B["b"])); H.touch(("matID.g", B["b"]))
    for B in blocks:
        H.free(("kept.T", B["b"])); H.free(("kept.matID", B["b"]))
    H.free(("kept_Tg",)); H.free(("kept_matIDg",)); H.free(("wall_buf",))
    # 10. a moving mesh with pyrolysis: the step after the first output (sol-diter = 2: the third of the gate's four
    #    steps), its mesh update's transients of 8b again, on what the output leaves (root: the output arrays of every
    #    block, written by it and kept); the remap's arrays and the nodal shifts are 8b's, kept. A static mesh has no
    #    mesh update (Update_Mesh returns at once), so its replay ends at the output
    if moving and pyro:
        H.phase = "step-after-output"
        for B in blocks:
            if B["b"] in local: mesh_update_nodes(B)
        face_metric_centres()
    return H, terms

def source_box(B, local):
    """cells of the bounding box of block B's cells that are the source cells of 101 records of local blocks (the
    layer of B at each face whose neighbour is local; Mod_GhostExchange connection_source_boxes)"""
    dims = B["dim"]; lo, hi = [None] * 3, [None] * 3
    for f, nb_ in B["nbrs"].items():
        if nb_ not in local: continue
        d = (f - 1) // 2
        for e in range(3):
            if e == d: a = b_ = (1 if f % 2 == 1 else dims[e])
            else: a, b_ = 1, dims[e]
            lo[e] = a if lo[e] is None else min(lo[e], a); hi[e] = b_ if hi[e] is None else max(hi[e], b_)
    if lo[0] is None: return 0
    return (hi[0] - lo[0] + 1) * (hi[1] - lo[1] + 1) * (hi[2] - lo[2] + 1)

# Darcy_Setup_Blocks (Mod_Darcy.f90): the work arrays of a local block, (name, values per cell), in the order of their
# allocate statement; those of the tr-bdf2 option
WK = (("res", 1), ("dgl", 1), ("dga", 1), ("rhs", 1), ("lo", 1), ("hi", 1), ("g", 9), ("cq", 1), ("dgx", 1), ("cx", 4))
WK_TR = (("f0", 1), ("xs", 1), ("etac", 1), ("e1", 1), ("flx", 1), ("af", 6))

def entry_pages(runs, esize):
    """the pages a mapped array of esize-byte entries touches when the code writes it at the entries of runs
    ((first, count), 1-based): its header's page and the pages of each run"""
    pg = {0}
    for (i0, n) in runs:
        a = 16 + esize * (i0 - 1); pg.update(range(a // 4096, (a + esize * n - 1) // 4096 + 1))
    return 4096 * len(pg)

def CHIG_TOTAL(n):   # chig(nsub) per record: one heap chunk each (nsub = 0 -> malloc of 0 or 1 byte -> 32 B)
    return CHUNK_MIN * n

def run(case, N, state):
    out = {}
    for r in range(N):
        H, _ = replay(CASES[case], N, r, state)
        out[r] = H
    root = out[0]
    other = max((out[r] for r in range(1, N)), key=lambda h: h.peak_lo) if N > 1 else None
    return root, other

GATE_CASES = ["gate2d", "gatet2", "gate3d", "gater2"]
TWINS = ["tw2d", "twt2", "tw3d", "twr2"]

def named_state(opt):
    """the code state named after OPT on the command line when it lies between two states (STATE+ITEM+...)"""
    a = sys.argv[sys.argv.index(opt) + 1:]
    if not a or a[0].startswith("-") or a[0] in STATES: return ()
    items_of(a[0]); return (a[0],)

def legs(cases, Ns=(1, 8), extra=()):
    """(case, N, class, state) -> (live, blocks of 64 to 192 KiB), MiB above the floor"""
    res = {}
    for c in cases:
        for N in Ns:
            for s in STATES + tuple(extra):
                root, other = run(c, N, s)
                res[(c, N, "root", s)] = (root.peak_lo / MiB, root.nmm)
                if other: res[(c, N, "other", s)] = (other.peak_lo / MiB, other.nmm)
    return res

if __name__ == "__main__" and "--files" in sys.argv:
    for c in GATE_CASES + TWINS:
        z = file_sizes(CASES[c]); print("%s ic.tec %d bc.txt %d" % (c, z["ic"], z["bc"]))
    sys.exit(0)

if __name__ == "__main__" and "--states" in sys.argv:
    print(" ".join(STATES)); sys.exit(0)

if __name__ == "__main__" and "--bounds" in sys.argv:
    ex = named_state("--bounds"); res = legs(GATE_CASES, extra=ex)
    print("# case N class live state")
    for s in STATES + ex:
        for c in GATE_CASES:
            for N in (1, 8):
                for cl in ("root", "other"):
                    k = (c, N, cl, s)
                    if k in res: print("%-7s %d %-5s %7.1f %s" % (c, N, cl, res[k][0], s))
    sys.exit(0)

if __name__ == "__main__" and "--gate" in sys.argv:
    res = legs(GATE_CASES + TWINS, extra=named_state("--gate"))
    for (c, N, cl, s), (live, nmm) in sorted(res.items()):
        print("%s %d %s %s %.4f %d" % (c, N, cl, s, live, nmm))
    sys.exit(0)

if __name__ == "__main__":
    cases = [a for a in sys.argv[1:] if not a.startswith("-")] or GATE_CASES
    print("# FUSS_bc_type %d B, bc_val_type %d B (types_layout.py), tensor %d, vector %d, f_metrics %d"
          % (REC, VAL, TENS, VEC, FMET))
    print("# MiB above the floor: the live bytes at the peak, and the phase of the peak")
    for case in cases:
        for N in (1, 4, 8):
            for s in STATES:
                root, other = run(case, N, s)
                line = "%-7s N=%d %-18s root %7.1f %-8s" % (case, N, s, root.peak_lo / MiB, root.where_lo)
                if other:
                    line += "  other %7.1f %-8s" % (other.peak_lo / MiB, other.where_lo)
                line += "  allocs %d of-64-to-192-KiB %d" % (root.nalloc, root.nmm)
                print(line)
