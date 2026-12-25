# Boundary Conditions

FUSS reads the boundary conditions from `INPUT/bc.txt`, and those of the coarse multigrid levels from `INPUT/bc2.txt`, `INPUT/bc3.txt`, .... The file holds one record for each cell face on the six faces of every block. ATLAS (BCB) writes it from the `[BCB-Block<n>]` sections of `input.ini` (see [ATLAS Input](#atlas-input)); FUSS does not read those sections.

---

## Face Numbering

| Face | Location | Cells on the face |
|:----:|----------|-------------------|
| 1 | $i = 1$ (imin) | $n_j \times n_k$ |
| 2 | $i = n_i$ (imax) | $n_j \times n_k$ |
| 3 | $j = 1$ (jmin) | $n_i \times n_k$ |
| 4 | $j = n_j$ (jmax) | $n_i \times n_k$ |
| 5 | $k = 1$ (kmin) | $n_i \times n_j$ |
| 6 | $k = n_k$ (kmax) | $n_i \times n_j$ |

On a 2-D mesh ($n_k = 1$) faces 5 and 6 must be zero-flux faces (code `0` or `300`). When `face5` and `face6` are left out, ATLAS writes `null` for them on a plane mesh and `axisymmetric` (code 200, which FUSS treats as `0`) on an axisymmetric one.

---

## BC Codes

| Code | ATLAS keyword or keys | Behaviour | Data line |
|:----:|-------|-----------|-----------|
| `0` | `null` | Zero heat flux (adiabatic); the ghost cells mirror the cells inside | none |
| `300` | `symmetry` | Same as `0` | none |
| `101` | `connection` | Block connection | `bs is js ks fs d11 d12 d21 d22` |
| `102` | `chimera` | Overset connection | `n1 n2`, then `n1 + n2` lines `bD iD jD kD vf` |
| `103` | `connection` between blocks of different phases | Coupling with the hydra fluid solver on matching faces | as `101` |
| `104` | — | Coupling with the hydra fluid solver, donors in the other solver | as `102` |
| `201` | `type = periodic`, `blocks`, `faces` | Periodic face: rotational or translational periodicity | as `101` |
| `301` | `q`, `q-time-file` | Prescribed heat flux $q_w$ into the solid | `qw`, or a time table |
| `302` | `T`, `T-time-file` | Prescribed wall temperature $T_w$ | `Tw`, or a time table |
| `303` | `hconv`, `qrad`, `Tref` | Convection plus a prescribed flux $q_\text{rad}$ | `hconv, qrad, Tref`; optionally a fourth value `p_w` [Pa], the gas pressure of the face under the type-2 gas closure ([Input File](input.md#type-2-gas-closure-darcy)), ignored otherwise, > 0 when given |
| `304` | `eps`, `Tref` | Radiation | `eps, Tref` |
| `305` | `hconv`, `eps`, `Tref` | Convection and radiation | `hconv, eps, Tref`; optionally a fourth value `p_w` [Pa], as for `303` |
| `306` | — (written by the case generators, not by ATLAS) | Ablating wall: surface energy balance with B′ tables | `lambda, T_inf, <bprime-file>, <env-file>`: see [Ablating wall](reference/boundary-conditions.md#ablating-wall-306-and-coupled-ablating-wall-307) |
| `307` | — | Coupled ablating wall: 306's balance, exchange values from hydra | `bs is js ks fs d11 d12 d21 d22 T_inf <bprime-file>` (11 values, no `lambda`) |

Units: W/m² for `qw` and `qrad`, K for `Tw` and `Tref`, W/(m²·K) for `hconv`; `eps` is the emissivity.

- **`0` and `300`** add no flux through the face.
- **`101`**: the face of cell $(i,j,k)$ of block `b` touches face `fs` of cell `(is, js, ks)` of block `bs`. `(d11, d12)` and `(d21, d22)` are the index steps on face `fs` that correspond to the first and second tangential index directions of face `f`. The interface temperature follows from the continuity of the heat flux, each side with its own conductivity and metric over half a cell.
- **`102`**: `n1` and `n2` donor cells fill the first and second ghost layer; each donor line gives its block, cell indices and volume fraction. The ghost temperature is the one of the volume-weighted enthalpy of the donors, which must share one material. FUSS stops if the fractions of a layer sum to less than 0.5.
- **`103`, `104`**: the flux is set by hydra; FUSS on its own adds nothing, and its ghost cells mirror the cells inside. Under pyrolysis a `103` face is accepted and the `104` face refused; the pyrolysis gas can leave through a `103` face, and it is not passed to the gas solver ([Pyrolysis](input.md#pyrolysis)).
- **`201`**: a periodic face, as the two side faces of one channel of a cooling jacket (the mid-planes of the ribs between two channels: rotational periodicity about the axis) or the two ends of one period of a translationally periodic part. The record is that of a `101`: face `f` of cell $(i,j,k)$ of block `b` takes as ghost cells the cells across face `fs` of cell `(is, js, ks)` of block `bs`, and the record of that cell points back at it (each of the two faces is the boundary of the other). FUSS treats it as a block connection in everything (ghost temperatures and materials, one flux per face computed by its owner and given to both cells, the exchanges between ranks), except the positions of the cells of the other face, which lie one period away: they are moved by the rigid motion $\mathbf x \mapsto R\,\mathbf x + \mathbf t$ that takes face `fs` onto face `f` (the ghost nodes, hence the ghost metric of `diffusive-metric = mean`, and the ghost centre and its tangential neighbours of the stencil metric). The face is then, for both metrics, the interior face it is in the full mesh. No axis, angle or period is given: FUSS fits the motion of each pair of faces to the centres of the faces of its records and to the points half a cell across them (B. K. P. Horn, J. Opt. Soc. Am. A 4, 1987) and prints it at set-up, one line per direction of each pair (`Periodic faces (201)`: rotation angle and axis, translation, misfit in units of the half cell). FUSS stops at set-up when the misfit exceeds $10^{-3}$ of the smallest half cell (the faces are not images of each other with the index map of the records: a wrong pair of faces, or the cells of the two faces in another order), when the records do not fix the motion (two one-cell faces), when a face is periodic one way only, or when the two directions of a pair do not invert each other. A `201` whose partner is a `101` (or the reverse) stops the run as a connection that does not point back, and so does, when the file is read, a `201` whose `d11 d12` and `d21 d22` are not two unit index steps along the face (BCB before the fix of its periodic orientation rounded the products of the bases of the two turned faces and wrote steps up to 6 on stretched cells). AFUS writes the same records from its periodic BC (type 6 of `bcdef_file`), ATLAS/BCB from a section `type = periodic` (below). Under `[FUSS-Pyrolysis] gas-closure = type2` every material's permeability tensors must be invariant under the rotation of the pair (checked at set-up); `type1` takes no periodic face.
- Any other code is read without a data line and acts as `0`. If such a record is followed by a data line, that line is read as the next record and the run stops; the message names the first record with a code outside this table.

---

## ATLAS Input

ATLAS BCB builds `bc.txt` from one `[BCB-Block<n>]` section per block, which names the condition of each face:

```ini
[BCB-Block1]
face1 = Twall-hot
face2 = connection
face3 = adiabatic
face4 = convection
face5 = null
face6 = null
```

A face takes one of the keywords `null` (code 0), `symmetry` (300), `connection` (101, or 103 between blocks of different phases), `chimera` (102, with `BC-chimera = true` in `[ATLAS-Parameters]`), or the name of a section with `type = wall`. The keys present in the section select the code:

| Keys in the section | Code |
|---------------------|:----:|
| `q` (without `T`, `qrad`) | `301` |
| `q-time-file` (without `T`, `qrad`) | `301` |
| `T` (without `q`, `qrad`) | `302` |
| `T-time-file` (without `q`, `qrad`) | `302` |
| `hconv`, `qrad`, `Tref` | `303` |
| `eps`, `Tref` (without `hconv`) | `304` |
| `hconv`, `eps`, `Tref` (without `qrad`) | `305` |

ATLAS checks the rows in this order and takes the first that matches.

!!! warning "A section that matches no row is a zero-flux face"
    For example `hconv` and `Tref` without `qrad`. ATLAS writes code `0` for its faces and prints a
    warning. Pure convection needs `qrad = 0`.

Sections of the test cases:

```ini
[adiabatic]
type = wall
q    = 0.0

[Twall-hot]
type = wall
T    = 1273.15

[Tw_variable]
type        = wall
T-time-file = Tw_time.dat

[convection]
type  = wall
hconv = 750.0      ; W/(m2 K)
Tref  = 273.15     ; K
qrad  = 0.0        ; W/m2, needed for pure convection

[radiation]
type = wall
eps  = 0.98
Tref = 300.0
```

A section can be shared by several faces and blocks. ATLAS also splits a face into patches with different conditions: see the ATLAS documentation.
