# The Property Table

The solver reads the properties only from the **Tecplot ASCII table**

```
INPUT/properties.dat
```

and the material names from `INPUT/phase.txt`.  The table holds one ZONE per material, each a list of rows at consecutive integer temperatures in kelvin.

## File format

```
TITLE = "Mass Thermodynamic Properties"
VARIABLES = "Temperature", "Cp", "Density", "Conductivity", "Energy"
ZONE T="<material_name>"
I=<N>, F=POINT
<T_min>.0  <cp_1>  <rho_1>  <k_1>  <h_1>
<T_min+1>.0  <cp_2>  <rho_2>  <k_2>  <h_2>
...
```

| Column | Symbol | Unit | Notes |
|--------|--------|------|-------|
| Temperature | $T$ | K | $T_\text{min}, T_\text{min}+1, \ldots, T_\text{min}+N-1$ |
| Cp | $c_p(T)$ | J/(kg·K) | Specific heat at constant pressure |
| Density | $\rho(T)$ | kg/m³ | Material density |
| Conductivity | $k(T)$ | W/(m·K) | Thermal conductivity |
| Energy | $h(T)$ | J/m³ | Volumetric enthalpy $\int \rho\,c_p\,\mathrm{d}T$ (see below) |

The columns are read by position.  Of the Temperature column only the first value is used: FUSS sets $T_\text{min}$ to it (rounded to an integer) and $T_\text{max} = T_\text{min} + N - 1$ from the row count $N$ of the first zone, and assumes the rows to be 1 K apart.  Every zone must therefore cover the same temperatures as the first.  ATLAS GPB writes the rows from `Tmin` (default 1) to `Tmax` (default 5000) of the `[GPB-Phase1]` section.

## Multiple materials

When the simulation uses more than one material, each material occupies its own ZONE.  The material index of a cell is the position of its ZONE in the file:

```
ZONE T="insulation"
I=200, F=POINT
1.0  1.0  1.0  1.e-12  1.0
...
ZONE T="conductive"
I=200, F=POINT
1.0  1.0  1.0  1.0  1.0
...
```

`INPUT/phase.txt` lists the materials in the same order.  FUSS skips its first line and reads the first word of each following line as a material name, used in messages only; the number of these lines is the number of materials.  ATLAS writes the phase type on the first line and a group number after each name:

```
solid-bulk
insulation 1
conductive 1
```

---

## Variable Properties: How to Build the Table

To use temperature-dependent properties, provide a `properties.dat` file in which the Cp, Density, and Conductivity columns vary from row to row.  A Python snippet that writes the table for a material with known $k(T)$, $\rho(T)$, $c_p(T)$, accumulating $h$ with the trapezoidal rule that the load-time check uses:

```python
import numpy as np

T_min = 1         # first integer temperature [K]
T_max = 2000      # last  integer temperature [K]
T_arr = np.arange(T_min, T_max + 1, dtype=float)

# Define property functions (replace with real data or polynomial fits)
def k_func(T):   return 52.0 - 0.01 * (T - 300)          # W/(m·K)
def rho_func(T): return 7850.0 - 0.05 * (T - 300)        # kg/m³
def cp_func(T):  return 460.0  + 0.20 * (T - 300)        # J/(kg·K)

k_arr   = k_func(T_arr)
rho_arr = rho_func(T_arr)
cp_arr  = cp_func(T_arr)

# Volumetric enthalpy: h(T_min) = rho*cp*T_min, then trapezoidal increments over 1 K
c     = rho_arr * cp_arr
h_arr = c[0] * T_min + np.concatenate(([0.0], np.cumsum(0.5 * (c[1:] + c[:-1]))))

with open("INPUT/properties.dat", "w") as f:
    f.write('TITLE = "Mass Thermodynamic Properties"\n')
    f.write('VARIABLES = "Temperature", "Cp", "Density", "Conductivity", "Energy"\n')
    f.write('ZONE T="mymat"\n')
    f.write(f'I={len(T_arr)}, F=POINT\n')
    for i, T in enumerate(T_arr):
        f.write(f"{T:.1f} {cp_arr[i]:.6f} {rho_arr[i]:.6f} "
                f"{k_arr[i]:.6f} {h_arr[i]:.6f}\n")
```

The companion `INPUT/phase.txt` needs a first line (skipped) and one line per material:

```
solid-bulk
mymat 1
```

!!! note "Constant-property shortcut"

    When the `[GPB-Phase1]` section of `input.ini` gives scalar values for `cp`, `rho`, and `k`, ATLAS GPB writes a table with the same values in every row from `Tmin` to `Tmax` and the Energy column $\rho\,c_p\,T$.  A table with temperature-dependent columns can be written directly, as above.

---

## Phase Definition (`input.ini`)

The `[GPB-Phase1]` section, read by ATLAS, declares the materials used in the simulation:

```ini
[GPB-Phase1]
type     = solid
material = steel aluminium
cp       = 460.0  900.0
rho      = 7850.0 2700.0
k        = 52.0   200.0
Tmax     = 5000
```

The `material` list and the scalar property arrays (`cp`, `rho`, `k`) must be ordered consistently; ATLAS writes the ZONEs of `properties.dat` and the lines of `phase.txt` in the order of `material`.  `Tmin` and `Tmax` set the temperature range of the table, and with it the admissible range of the solution (see [Temperature range](index.md#property-interpolation)).

---
