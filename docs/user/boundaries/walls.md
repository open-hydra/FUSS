# Walls and Time Tables

## Wall Model (301–305)

The heat flux into the solid through a wall face is

$$
q_\text{in} = G\,(T_w - T_P) + C,
$$

where $T_P$ is the temperature of the cell, $T_w$ the wall temperature, $G$ the conductance of the half cell between the cell centre and the face ($G = 2k/\Delta x$ on a Cartesian mesh, $\Delta x$ the cell width normal to the wall, $k$ at $T_P$), and $C$ the cross-diffusion term from the temperature differences between the neighbouring cells along the face (zero on an orthogonal mesh). The wall condition prescribes one of $T_w$, $q_\text{in}$:

| Code | Prescribed |
|:----:|------------|
| `301` | $q_\text{in} = q_w$ |
| `302` | $T_w$ |
| `303` | $q_\text{in} = h_\text{conv}\,(T_\text{ref} - T_w) + q_\text{rad}$ |
| `304` | $q_\text{in} = \varepsilon\,\sigma\,(T_\text{ref}^4 - T_w^4)$ |
| `305` | $q_\text{in} = h_\text{conv}\,(T_\text{ref} - T_w) + \varepsilon\,\sigma\,(T_\text{ref}^4 - T_w^4)$ |

with $\sigma = 5.67\times10^{-8}$ W/(m²·K⁴). For `302` the relation gives $q_\text{in}$; for the others FUSS solves the prescribed $q_\text{in}(T_w) = G\,(T_w - T_P) + C$ for $T_w$ by Newton's method, exact in one step without radiation.

- $q_\text{in}$ and $q_w$ are positive into the solid on every face, whatever its orientation: `q = 1.0e5` heats the solid.
- `303` with `qrad = 0` is pure convection.
- The ghost cells hold $2\,T_w - T$ of the mirrored cells, exact for a linear field.
- `OUTPUT/wall.*` holds $T_w$ (`Tw`) and $q_\text{in}$ (`qw`) of every wall face.
- `null` and `q = 0` both give zero flux; with `q = 0` the face is a wall: it appears in `wall.*` and its ghost cells are $2\,T_w - T$.

The [skewed plate](../../vv/2D-steady-state-skewed-plate.md) test checks the model on a sheared mesh with walls 301, 302, 303 and 305.

---

## Time Tables (301, 302)

When the data line of a `301` or `302` record is not a number, FUSS reads it as the name of a time table for $q_w$ or $T_w$:

```
periodic
0.000000e+00  2.000000e+03
1.000000e+00  2.078459e+03
2.000000e+00  2.156434e+03
...
```

- Two columns, time (s) and value. An optional first line containing `periodic` repeats the table with period $t_\text{last} - t_\text{first}$.
- Blank lines are skipped, also at the end of the file. Error messages give the line number in the file.
- Linear interpolation; before the first time the first value, after the last time the last value. Steady runs (`time-accurate = false`) run at time −1 and get the first value.
- Each Runge–Kutta stage reads the table at its own time (`t^n + c_k Δt`: RK3 `0, 1, ½`), so time-dependent boundary data keep the order of the scheme; the wall output reports the value at the output time.
- A steady run (`time-accurate = false`, and hydra not time-accurate) stays at time −1: each table gives its value there for the whole run (its first value; a `periodic` table its value at −1 within the period), and set-up prints a `[WARNING]` line saying so.
- The file is opened relative to the directory FUSS runs in; the name is the whole data line (up to 256 characters, a trailing comma dropped), so it may point into a subdirectory, e.g. `tables/Tw.dat`. A missing, empty or non-increasing table stops the run with a message.

---
