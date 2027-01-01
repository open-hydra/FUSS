# Boundary Conditions

The solver reads one boundary condition per boundary cell face from `INPUT/bc.txt` (`INPUT/bc<m>.txt` for the coarse multigrid level $m$), so the data may vary from cell to cell along a block face.  Each entry carries a numeric type code.

**Sign convention.** With $\hat{\mathbf n}$ the outward normal of the solid,

$$
q_\text{in} = k\,\nabla T\cdot\hat{\mathbf n}
$$

is the heat flux **into the solid** (W/m²): positive when the solid is heated through the face.  $T_w$ denotes the temperature at the face centre.

| Code | Condition | Face relation | `bc.txt` data line |
|:----:|-----------|---------------|--------------------|
| `0` | null | $q_\text{in} = 0$ | — |
| `300` | symmetry | $q_\text{in} = 0$ | — |
| `101` | block connection | $T$ and $k\,\nabla T\cdot\hat{\mathbf n}$ continuous | `bs is js ks fs d11 d12 d21 d22` |
| `102` | chimera | ghost cells from overlapping donor cells | `n1 n2`, then `n1+n2` lines `bD iD jD kD volume_fraction` |
| `103`, `104` | coupling with the hydra fluid solver | $q_\text{in}$ set by hydra | as `101` / as `102` |
| `201` | periodic face | as `101`, with the cells of the other face moved by the rigid motion $R\,\mathbf x + \mathbf t$ of the pair | as `101` |
| `301` | heat flux | $q_\text{in} = q_w$ | $q_w$, or a table file |
| `302` | temperature | $T_w$ prescribed | $T_w$, or a table file |
| `303` | convection (+ $q_\text{rad}$) | $q_\text{in} = h_\text{conv}\,(T_\text{ref} - T_w) + q_\text{rad}$ | `hconv qrad Tref` |
| `304` | radiation | $q_\text{in} = \varepsilon\,\sigma\,(T_\text{ref}^4 - T_w^4)$ | `eps Tref` |
| `305` | convection + radiation | $q_\text{in} = h_\text{conv}\,(T_\text{ref} - T_w) + \varepsilon\,\sigma\,(T_\text{ref}^4 - T_w^4)$ | `hconv eps Tref` |
| `306` | ablating wall | $q_\text{in}$ from the surface energy balance with blowing and B′ table, solved for $T_w$ | `lambda T_inf <bprime-file> <env-file>` |
| `307` | coupled ablating wall | the balance of 306 with the boundary-layer values of the coupled fluid solver | `bs is js ks fs d11 d12 d21 d22 T_inf <bprime-file>` |

with $\sigma = 5.67\times10^{-8}$ W/(m²·K⁴) (306 and 307 use $5.6704085581\times10^{-8}$).  Null and symmetry faces are adiabatic; both mirror the interior cells into the ghost cells.  A heat-flux wall with $q_w = 0$ is adiabatic as well.  For 301 and 303–307 the wall temperature $T_w$ is an unknown: it is the face temperature at which the conduction flux of the solid matches the prescribed $q_\text{in}$ (for 306 and 307, the $q_\text{in}$ of the surface energy balance), and it is written to the wall output with $q_\text{in}$.  The discrete form of every condition, including the wall ghost cells, is given in [Boundary Faces](../numerics/spatial/boundary-faces.md).  Codes 103 and 104 are only meaningful when FUSS runs inside hydra; so is 307, which a standalone run can drive only through a test table.  The surface energy balance of 306 and 307 is given in [Ablating Wall](../ablation.md).

**Time tables.**  For 301 and 302 the data line may hold a file name instead of a number.  The file has two columns, time and value; if its first line contains the word `periodic`, the table repeats with period $t_\text{last} - t_\text{first}$.  Values are interpolated linearly, held at the first value before the first time and at the last value after the last time.  The table is evaluated at every ghost-cell fill; in a time-accurate run stage $s$ of the Runge–Kutta scheme reads it at $t^n + c_s\,\Delta t$ (the stage time), which preserves the temporal order of the scheme.  A run with a time table does not stop on `res-threshold` while `time-accurate = true`: the table keeps forcing the solution, so only `time-threshold` or `iter-threshold` end it.

**ATLAS keys.**  ATLAS writes `bc.txt` from the `type = wall` sections of `input.ini`; the keys and codes are listed in [Boundary Conditions](../../user/boundary-conditions.md#atlas-input).

---
