# Boundary-Condition Records

Each record is a header line followed by the data line(s) of its code (none for `0` and `300`):

```
<b> <i> <j> <k> <f> <code>
<data line>
```

`b` is the block, `(i, j, k)` the cell (1-based) and `f` its face (1–6). Values are free format, separated by blanks or commas. Every line is read whole: a line of a record is not continued on the next one, and a header leaves none of its six values empty. Blank lines are skipped.

- The number of records must equal the number of boundary faces, $\sum_\text{blocks} 2\,(n_i n_j + n_j n_k + n_i n_k)$, or FUSS stops with `Boundary conditions number (...) is different than the one of the initial conditions (...)`. A line that cannot be read as what its record asks for stops the run with its number and the record's, for example `bc.txt line 3 (record 2): the line is not block, i, j, k, face and type: "..."`; a file that ends inside a record stops it with `bc.txt ends at line 28, before the end of record 12`.
- Every block, face and cell index of a record is checked on every grid level: `b`, `i`, `j`, `k`, `f`; the partner `bs`, `is`, `js`, `ks`, `fs` of a connection (`101`) or of a periodic face (`201`, the record of a `101`); every donor `bD`, `iD`, `jD`, `kD` of a chimera record (`102`). A value out of range stops every rank with exit code 1, for example `bc.txt line 22 (record 11, type 101): partner block bs = 9 is outside the admissible range 1 to 2`. The partners of `103`, `307` and `104` belong to the other solver and are not checked.
- Records are grouped by block (1, 2, ...) and, within a block, by face (1 to 6), the order ATLAS writes: the loops over the records of a block or of one of its faces (the wall output among them) rely on it. A record that comes after one of a later block, or of a later face of its block, stops every rank with exit code 1, for example `bc.txt line 3 (record 2, type 302): block 1, face 1 comes after block 1, face 2 (record 1): ...`. The null faces (code `0`), which FUSS keeps apart, may stand anywhere.

Records from the test cases, as ATLAS writes them:

`test/transient/oscillating_Rod`: a fixed and a time-table wall temperature.

```
       1       1       1       1       1     302
    0.200000E+04,
       1     100       1       1       2     302
 Tw_time.dat,
```

`test/steady-state/radiative_Rod`: a zero-flux face and a radiating wall.

```
       1       1       1       1       3       0
       1     100       1       1       2     304
    0.980000E+00,    0.300000E+03,
```

`test/steady-state/convective_Plate`: convection.

```
       1      60       1       1       2     303
    0.750000E+03,    0.000000E+00,    0.273150E+03,
```

`test/transient/multimat_Plate`: face 2 of block 1 connected to face 1 of block 2.

```
       1      15       1       1       2     101
       2       1       1       1       1       1       0       0       1
```

`test/numerics-features/chimera`: two donors for each ghost layer.

```
       1     100       2       1       2     102
       2       2
       2       1       1       1    0.4285714290E+00
       2       1       2       1    0.5714285710E+00
       2       2       1       1    0.4285714290E+00
       2       2       2       1    0.5714285710E+00
```

### Ablating wall (306) and coupled ablating wall (307)

ATLAS does not write these two codes yet; the case generators under `test/pyrolysis/` write `bc.txt`
directly. Both faces solve the surface energy balance of the material response (thesis eq. 3.49, PATO's
`BprimeBoundaryConditions`) for the wall temperature, with the char and pyrolysis-gas blowing of an equilibrium or
finite-rate B′ table. They need `[FUSS-Pyrolysis]` when the chemistry is on, and they set the gas pressure of the face
under the type-2 closure (open faces). Keys and outputs: [Input File](../input.md#ablating-wall-306-307).

**306 line 2**, list-directed: `lambda  T_inf  <bprime-file>  <env-file>`.

| Field | Description |
|-------|-------------|
| `lambda` | blowing-correction exponent (`β = ζ/(e^ζ − 1)`, `ζ = 2λ(ṁ_pg + ṁ_ch)/(ρ_e u_e C_H0)`); `0` = no correction, `β = 1` |
| `T_inf` | background temperature of the re-radiation, K |
| `<bprime-file>` | bare file name under `INPUT/`, or `none` when every env row has `chem = 0` |
| `<env-file>` | bare file name under `INPUT/`: the time table of the face |

File names are bare (no `/`, `,` or blanks; at most 255 characters): an undelimited list-directed value ends at the
first `/`.

**Env table** (`//` lines are comments): one row per time, `t p_w rhoeUeCH0 h_r q_rad chem hconv T_edge`, linear in t,
clamped outside its range, evaluated once per step at the step's end time.

| Column | Units | Meaning |
|--------|-------|---------|
| `p_w` | Pa | wall pressure: the B′ lookup, and the gas pressure of the face under type 2 |
| `rhoeUeCH0` | kg/(m²·s) | unblown heat-transfer coefficient (Stanton number times ρ_e u_e) |
| `h_r` | J/kg | recovery enthalpy |
| `q_rad` | W/m² | incident radiative flux (absorbed with the material's absorptivity) |
| `chem` | — | 1 = chemistry on (the B′ balance). Below 1 (0, or the switch-off ramp between two rows) the chemistry-off balance, PATO's `chemistryOn == 0`: convection `hconv (T_edge − T_w)`, no gas advection, radiation kept; while `0 < chem < 1` the B′_pg of the last chemistry-on solve and the blowing correction stay frozen. With `chem = 0` and a zero emissivity the face is BC 303 `hconv, T_edge` bit for bit |
| `hconv`, `T_edge` | W/(m²·K), K | the chemistry-off convection |

**B′ table** (PATO's `BprimeTable` layout): rows `p B'g B'c T h_w` (`//` comments), p-blocks of decreasing `p`, B′g
sub-blocks of decreasing B′g, `T` monotonic within a sub-block (repeated `T` allowed). The header line `// kind:
equilibrium | finite-rate | forced-equilibrium` records the provenance. A 4-D finite-rate table adds `rhoeueCM` as the
first column (`// axes: rhoeueCM p Bprime-g T`). Queries outside the table are clamped and counted in `seb.txt`, or
stop the run with `[FUSS-Ablation] bprime-out-of-range = abort` (on `p`, B′g or `rhoeueCM`; a query outside the `T` range
is always clamped). The equilibrium TACOT table of the test cases and its
provenance: `test/pyrolysis/ablation/tables/`.

**307 line 2**: the 103 connectivity record of the MOSE partner face, then `T_inf <bprime-file>`. hydra writes the
exchange values `p_w, ρ_e u_e C_H, h_r, q_rad` before every FUSS step (`env_now` of the face's row in `domain%bca`); the face runs with `chem = 1` and
`lambda = 0` (the CFD's coefficient is already blown). A standalone run reads those values from the
TEST ONLY `[FUSS-Ablation] coupled-env-file`, a table with the rows `t p_w rhoeUeCH h_r q_rad`, or one such table per
307 face, each opened by a line `// face b i j k f` (see [Input File](../input.md#ablating-wall-306-307)).

The wall output's `qw` of a 306/307 face (and `qw_last` of the face's row in `domain%bca`, which hydra writes as column 7 of a 307 zone) is the conduction flux into the solid, positive when it heats the solid, on every face.

---
