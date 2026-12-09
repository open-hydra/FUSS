# Materials

## `INPUT/phase.txt`

The first line is a header and is skipped. Each further line names one material in its first word, in the order of the zones of `properties.dat`; FUSS ignores the rest of the line. From `test/transient/multimat_Plate`:

```
solid-bulk
insulation 1
conductive 1
```

## `INPUT/properties.dat`

A Tecplot point table with one zone per material. From `test/steady-state/temperature_Plate`:

```
TITLE = "Mass Thermodynamic Properties"
VARIABLES = "Temperature", "Cp", "Density", "Conductivity", "Energy"
ZONE T="mat"
I=2000, F=POINT
1.0 460.000000 7850.000000 52.000000 3611000.000000
2.0 460.000000 7850.000000 52.000000 7222000.000000
...
```

| Column | Unit |
|--------|------|
| Temperature | K |
| Cp ($c_p$) | J/(kg·K) |
| Density ($\rho$) | kg/m³ |
| Conductivity ($k$) | W/(m·K) |
| Energy ($h = \int \rho\,c_p\,\mathrm{d}T$) | J/m³ |

- The rows are 1 K apart. FUSS takes the first temperature of the first zone as $T_\text{min}$ and the number of rows to set $T_\text{max} = T_\text{min} + I - 1$; it does not read the other temperatures. Every zone must cover the same range.
- Properties are interpolated linearly between the two integer temperatures around $T$.
- The Energy column is used up to an additive constant. At load FUSS warns if its increments differ from $\rho\,c_p$ by more than 1 %.
- At load every Cp, Density, Conductivity and Energy must be finite, Cp and Density positive and Conductivity not negative (0 gives a material that conducts no heat, as the insulation of `test/transient/multimat_Plate`); a value outside stops the run at set-up, naming the material, the row and the column, also in a row that no cell reaches.
- A cell temperature outside $[T_\text{min}, T_\text{max})$ (or not finite) stops the run with an error and exit code 1, also with IRS (see [Time Integration](../theory/numerics/time/residual-smoothing.md#admissible-updates)).

The property model, the Energy column and a script for temperature-dependent tables are described in [Material Properties](../theory/physics/materials/index.md).

With ATLAS, GPB writes both files:

```ini
[GPB-Phase1]
type     = solid
material = steel aluminium
cp       = 460.0  900.0
rho      = 7850.0 2700.0
k        = 52.0   200.0
Tmax     = 5000
```

With constant `cp`, `rho`, `k` (one value per material, in the order of `material`) the tables run from `Tmin` (default 1 K) to `Tmax` (default 5000 K) with $h = \rho\,c_p\,T$. Leave out the GPB key `name`: it prefixes the file names (`<name>-phase.txt`, ...), while FUSS run on its own reads `INPUT/phase.txt` and `INPUT/properties.dat`. Temperature-dependent tables can also be written by a script, as `test/transient/variable_cp_Plate/make_properties.py` does.

---

## Multi-Material Domains

Give each material its own blocks and join them with block connections (code 101, `connection` in ATLAS). At a connection the interface temperature follows from the continuity of the heat flux, each side with its own conductivity over half a cell: a series resistance, which on a uniform orthogonal mesh is the harmonic mean of the two conductivities. Inside a block a face between two materials takes the series conductivity of the two half cells (see [Face Conductivity](../theory/numerics/spatial/face-conductivity.md)), at the mean temperature of the two cells for one material. Test case: [2D Transient Multi-Material Plate](../vv/2D-transient-multimat-plate.md).

---
