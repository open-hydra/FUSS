# Boundary Faces

## Null and symmetry (0, 300)

No flux crosses the face. Ghost layer $g$ takes the temperature and material of interior cell $g$
counted from the face ($g = 1, 2$).

## Walls (301–305)

All wall types share one discretisation (`Lib_BC_Fluxes_Wall.f90`). At a wall face of cell $P$ the
face gradient takes its normal part from $T_w$ across half a cell, and its tangential parts from the
central differences of $P$ along the face. The heat flux into the solid is then linear in $T_w$:

$$
q_\text{in} = G\,(T_w - T_P) + C,
\qquad
G = 2\,k_P\,\nabla\xi_n\cdot\hat{\mathbf n}_f,
\qquad
C = k_P\sum_{t}\tfrac12\bigl(T_{P,t+1} - T_{P,t-1}\bigr)\,\nabla\xi_t\cdot\hat{\mathbf n}_\text{out}.
$$

- $k_P = k(T_P)$; $\nabla\xi_d$ are the rows of the wall-face metric $M_w$; $\hat{\mathbf n}_f$ points
  towards increasing $\xi_n$ and $\hat{\mathbf n}_\text{out}$ out of the solid.
- $G$ is the conductance of the half cell: $2k_P/h_n$ on a parallelepiped, $h_n$ the cell height
  normal to the face.
- $C$ is the cross-diffusion term. It vanishes on orthogonal cells and makes a linear field exact on
  skewed ones.
- With `stencil`, $M_w = J_w^{-1}$ with $J_w = [\,2s(\mathbf{x}_f - \mathbf{x}_P),\; (\mathbf{x}_{hi} - \mathbf{x}_{lo})/(hi - lo)\,]$:
  the same position differences the gradient takes of the temperature. A linear field then gives
  $T_w = T(\mathbf{x}_f)$ and the exact flux on any mesh. With `mean`, $M_w$ is the cell metric.

| Code | Prescribed | $T_w$ | $q_\text{in}$ |
|:----:|------------|-------|---------------|
| `302` | $T_w$ | given | $G\,(T_w - T_P) + C$ |
| `301` | $q_w$ | $T_P + (q_w - C)/G$ | $q_w$ |
| `303` | $h_\text{conv}$, $q_\text{rad}$, $T_\text{ref}$ | root of $h_\text{conv}(T_\text{ref} - T_w) + q_\text{rad} = G\,(T_w - T_P) + C$ | $h_\text{conv}(T_\text{ref} - T_w) + q_\text{rad}$ |
| `304` | $\varepsilon$, $T_\text{ref}$ | root of $\varepsilon\sigma(T_\text{ref}^4 - T_w^4) = G\,(T_w - T_P) + C$ | $\varepsilon\sigma(T_\text{ref}^4 - T_w^4)$ |
| `305` | $h_\text{conv}$, $\varepsilon$, $T_\text{ref}$ | root of $h_\text{conv}(T_\text{ref} - T_w) + \varepsilon\sigma(T_\text{ref}^4 - T_w^4) = G\,(T_w - T_P) + C$ | $h_\text{conv}(T_\text{ref} - T_w) + \varepsilon\sigma(T_\text{ref}^4 - T_w^4)$ |

For 301 and 303–305, Newton's method finds $T_w$ starting from $T_P$. One step is exact without
radiation; with radiation the iteration stops at $\lvert\Delta T_w\rvert \le 10^{-12}\,T_w$ (at most
50 steps). The cell receives $A_f\,q_\text{in}$.

**Ghost cells.** Ghost layer $g$ holds $2\,T_w - T_g$, with $T_g$ the interior cell $g$ counted from
the face. The wall temperature is then the mean of each mirrored pair, so for a linear field on a
uniform mesh the ghosts hold the exact values. The ghosts are filled first, with tangential
differences that stay inside the block (one-sided at the face edges). The flux evaluation then
recomputes $T_w$ with central differences that may read the ghosts of neighbouring faces. The two
values differ only at the face edges.

**Output.** `OUTPUT/wall.*` holds $T_w$ and $q_w = q_\text{in}$ for every wall type: the values the
residual applies to the written field, face edges included. A converged run therefore closes its
energy balance, $\sum q_w A + \sum \dot q_\text{vol} V$, to round-off. The output does not change the
run: the run is the same whatever the output cadence.

**Stiffness.** $T_w$ is solved at every evaluation, so
$\partial q_\text{in}/\partial T_P = -G\,\beta/(G + \beta)$ with
$\beta = h_\text{conv} + 4\varepsilon\sigma T_w^3$. This is smaller in magnitude than the $-G$ of a
prescribed temperature: convective and radiative walls do not make a boundary cell stiffer than a
temperature wall.

The [Skewed Plate](../../../vv/2D-steady-state-skewed-plate.md) checks the wall model with walls 302, 303,
301 and 305 on a sheared mesh.

### Ablating walls (306, 307)

The conduction of an ablating wall is the same kernel, $q_\text{in} = G\,(T_w - T_P) + C$, with $T_w$
the root of the surface energy balance of [Ablating Wall](../../ablation.md#surface-energy-balance). The
ghost cells are filled with the $T_w$ of the last converged balance; the flux evaluation then solves
the balance again at the stage's state and puts $A_f\,q_\text{in}$ into the residual.

## Coupling with hydra (103, 104)

The face flux is set by the hydra fluid solver; FUSS adds it to the residual unchanged. The ghost
cells are mirrored as for symmetry. Under pyrolysis a 103 face is accepted (104 is refused): its ghost
cells mirror the reaction state too, and the pyrolysis gas that leaves through it leaves at the cell
temperature and is not passed to the fluid solver ([Pyrolysis](../../pyrolysis.md)).

---
