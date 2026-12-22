# Initial Conditions and Heat Source

A new run (`newrun = true`) starts from four files in `INPUT/`. FUSS does not read the `[GPB-*]`, `[ICB-*]` or `[STB-*]` sections of `input.ini`: ATLAS turns them into these files.

| File | Content | ATLAS tool |
|------|---------|------------|
| `ic.*` | Grid, initial temperature and material of every cell | ICB, from `[ICB-Block<n>]` |
| `st.*` | Volumetric heat source of every cell (optional) | STB, from `[STB-Block<n>]` |
| `phase.txt` | Material names | GPB, from `[GPB-Phase1]` |
| `properties.dat` | Property table of every material | GPB, from `[GPB-Phase1]` |

A restart replaces `ic.*` by the last solution (see [Restart](restart.md#restarting-from-a-solution)).

---

## Initial Field: `INPUT/ic.*`

The extension follows `ic-format` in `[FUSS-IO]`: `ic.tec` (`tecplot ascii`, default), `ic.szplt` (`tecplot binary`) or `ic.vtm` (`vtk ascii`, `vtk raw`). The file is a structured multi-block field with one zone per block, in block order:

- the node coordinates `x y z`, which are the grid of the run (see [Mesh](case-directory.md#mesh));
- two cell-centred variables, in this order: the temperature `T` (K) and the material index `matID`. FUSS takes them by position, not by name; a block with fewer than two variables stops the run at set-up.

`matID = n` selects the `n`-th material of `phase.txt`, i.e. the `n`-th zone of `properties.dat`. Every initial temperature must lie inside the table, $T_\text{min} \le T < T_\text{max}$.

The header of `ic.tec` in `test/transient/oscillating_Rod` (100 × 2 × 1 cells):

```
 VARIABLES ="x" "y" "z" T matID
 ZONE  T = B1-SP, I=101, J=3, K=2, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-5]=CELLCENTERED), SOLUTIONTIME=0.100000000000000E+002, STRANDID = 0
```

With ATLAS, `[ICB-Block<n>]` sets block `n`:

```ini
[ICB-Block1]
type     = homogeneous
material = steel
T        = 1500.0
```

`material` is a name of the `[GPB-Phase1]` list; ICB writes its position in that list as `matID`, and writes `matID = 1` for a name that is not in the list. Temperature profiles from a file and interpolation from an old solution are ICB options: see the ATLAS documentation.

---

## Heat Source: `INPUT/st.*`

An optional file in the same format and with the same grid as `ic.*` (FUSS stops if the block dimensions differ). Its first cell-centred variable is the volumetric heat source $\dot q_\text{vol}$ (W/m³) of the cell, added to the energy balance of the cell at every stage and constant in time. Without the file $\dot q_\text{vol} = 0$.

With ATLAS:

```ini
[STB-Block1]
qvol = 1.e6
```

---
