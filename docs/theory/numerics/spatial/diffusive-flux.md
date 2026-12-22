# Diffusive Flux

Let $L$ and $R$ be the two cells of a face normal to the index direction $\xi_n$, and $\xi_t$ the two
other index directions. The face gradient is built from index differences: across the face for the
normal part, and as the mean of the central differences of the two cells for the tangential parts:

$$
\left.\frac{\partial T}{\partial \xi_n}\right|_f = T_R - T_L,
\qquad
\left.\frac{\partial T}{\partial \xi_t}\right|_f = \tfrac14\Bigl[\bigl(T_{L,t+1} - T_{L,t-1}\bigr) + \bigl(T_{R,t+1} - T_{R,t-1}\bigr)\Bigr].
$$

The face metric $M_f$, whose rows are $(\nabla\xi_d)_f$ (see [Grid Metrics](metrics.md)), turns
them into a Cartesian gradient:

$$
\nabla T_f = \sum_{d} \left.\frac{\partial T}{\partial \xi_d}\right|_f (\nabla\xi_d)_f,
\qquad
Q_f\,A_f = k_f\,A_f\,\nabla T_f\cdot\hat{\mathbf n}_f .
$$

$\hat{\mathbf n}_f$ points from $L$ to $R$: $Q_f A_f$ enters $L$ and leaves $R$. Next to a block
boundary the tangential differences read the ghost cells.

## Face metric (`diffusive-metric`)

The key `diffusive-metric` of `[FUSS-Numerics]` selects how $M_f$ is built. It is read at set-up
only.

| `diffusive-metric` | Interior faces | Block connections (101) | Walls (301–305) | Chimera (102) |
|:---:|---|---|---|---|
| `stencil` (default) | $M_f = J_f^{-1}$, $J_f$ from differences of the cell centres | one gradient, as at an interior face | $J$ from the same differences as the wall gradient | two-sided balance with the cell metrics |
| `mean` | $M_f = \tfrac12(M_L + M_R)$ | two-sided balance with the cell metrics | metric of the cell | two-sided balance |

**`stencil`.** The metric takes of the cell-centre positions $\mathbf{x}$ the same differences that
the gradient takes of $T$. They are the columns of the face Jacobian

$$
J_f = \bigl[D_a\mathbf{x},\; D_b\mathbf{x},\; D_c\mathbf{x}\bigr],
\qquad
M_f = J_f^{-1},
$$

with $D_a\mathbf{x} = \mathbf{x}_R - \mathbf{x}_L$ and $D_{b,c}\mathbf{x}$ the tangential differences
built like those of $T$. The centre of a cell is the mean of its eight nodes.

- **A linear field is exact on any mesh.** For $T = T_0 + \mathbf{g}\cdot\mathbf{x}$ every difference
  is $D T = J_f^{T}\mathbf{g}$, so the face gradient is $\mathbf{g}$: on skewed, stretched or folded
  meshes and across jumps of cell size (Vinokur, NASA CR-177416, 1986). The patch test of the suite
  checks this on 22 mesh families to $10^{-13}$ of $k|\mathbf{g}|A$
  ([Testing](../../../development/testing.md)).
- **The scheme is second order** on random, size-jump and sheared meshes (`ConvergenceOrder`).
- The column across the face, and the columns of index directions with one cell (the $k$ direction
  of a 2-D mesh), come from the mean of the two cell edges.
- A stencil that does not span the space (a degenerate face or cell) stops the run at set-up. The
  message names the block, the cell, the face and the three differences.

**`mean`.** The mean of the two cell metrics. In one dimension $M = 1/h$, so it divides $T_R - T_L$ by
the harmonic mean of $h_L$ and $h_R$ instead of the centre distance $\tfrac12(h_L + h_R)$. It
therefore **overstates the heat flux by $(1+r)^2/(4r) - 1$ at a cell-size ratio $r = h_R/h_L$**:
+4.2 % at $r = 1.5$, +8.9 % at $r = 1.8$. The bias does not decrease with refinement; the metric is
exact only where the two cells are identical, and first order or less on non-smooth meshes.

**Ghost-cell positions.** For the metric, each ghost cell sits where its value is right for a linear
field:

| Face | Ghost centre |
|---|---|
| block connection | the source cell |
| wall, chimera | $2\mathbf{x}_f - \mathbf{x}_1$ ($\mathbf{x}_f$ the face centre, $\mathbf{x}_1$ the cell) |
| symmetry, null | the mirror image of $\mathbf{x}_1$ |
| coupling (103, 104) | $\mathbf{x}_1$ |

The face metrics are stored at set-up: 18 values per cell in 2-D, 27 in 3-D.

The pressure and gas-enthalpy fluxes of the type-2 gas closure do not use this key: they always take
$M_f = \tfrac12(M_L + M_R)$ (see [Pyrolysis-Gas Fluxes](pyrolysis-gas-fluxes.md)).

---
