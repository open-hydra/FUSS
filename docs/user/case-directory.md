# The Case Directory

```
my_case/
├── input.ini            ← solver settings (plus pre-processor sections)
├── FUSS.sh              ← run script of the test cases (optional)
├── Tw_time.dat          ← time tables named in bc.txt (optional)
├── INPUT/
│   ├── ic.tec           ← mesh, initial temperature and material of every cell
│   ├── st.tec           ← volumetric heat source (optional)
│   ├── phase.txt        ← material names
│   ├── properties.dat   ← property tables
│   └── bc.txt           ← boundary conditions (bc2.txt, bc3.txt, ... for coarse multigrid levels)
├── MESH/
│   └── mesh.tec         ← grid written by GRIB in the test cases (not read by FUSS)
└── OUTPUT/              ← must exist before FUSS starts
```

`ic.tec` and `st.tec` take the extension of `ic-format` (`.tec`, `.szplt` or `.vtm`).

---

## Mesh

FUSS takes the grid from the initial-condition file `INPUT/ic.*` (on a restart, from the solution file it restarts from): the node coordinates of every block, one zone per block. Blocks are numbered in the order of the zones, and `bc.txt` refers to them by that number. The file format is described in [Initial Conditions](initial-conditions.md#initial-field-inputic).

The dimension of the problem and the type of the mesh are taken from the nodes of every block:

| Cells | Problem |
|-------|---------|
| $n_k > 1$ in any block | 3-D |
| $n_k = 1$ in every block, $n_j > 1$ in any | 2-D plane: layers one cell thick in $z$; 2-D axisymmetric when the two $k$-planes of every block are a wedge rotated about the $x$ axis |
| $n_j = n_k = 1$ in every block | 1-D |

On a 2-D mesh FUSS decides between plane and wedge from every node of every block:

- **plane**: the second node plane of each block is the first one translated;
- **wedge**: it is the first one turned about the $x$ axis, by the same angle in every block.

The match must hold to within 1 % of the block thickness, so the coordinates need enough significant
digits. A block that fits neither within that tolerance, wedges of different angles, or wedge and
plane blocks together stop the run at set-up, naming the block and the misfit.

On a 2-D mesh faces 5 and 6 of every block must be zero-flux faces (code `0` or `300`, see [Boundary Conditions](boundary-conditions.md#face-numbering)).

---
