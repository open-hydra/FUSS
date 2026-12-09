# Boundary-Condition Records

Each record is a header line followed by the data line(s) of its code (none for `0` and `300`):

```
<b> <i> <j> <k> <f> <code>
<data line>
```

`b` is the block, `(i, j, k)` the cell (1-based) and `f` its face (1–6). Values are free format, separated by blanks or commas.

- The number of records must equal the number of boundary faces, $\sum_\text{blocks} 2\,(n_i n_j + n_j n_k + n_i n_k)$, or FUSS stops with `Boundary conditions number (...) is different than the one of the initial conditions (...)`.
- Every block, face and cell index of a record is checked on every grid level: `b`, `i`, `j`, `k`, `f`; the partner `bs`, `is`, `js`, `ks`, `fs` of a connection (`101`); every donor `bD`, `iD`, `jD`, `kD` of a chimera record (`102`). A value out of range stops every rank with exit code 1, for example `bc.txt line 22 (record 11, type 101): partner block bs = 9 is outside the admissible range 1 to 2`. The partners of `103` and `104` belong to the other solver and are not checked.
- Records are grouped by block (1, 2, ...) and, within a block, by face (1 to 6), the order ATLAS writes; the wall output relies on it.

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

---
