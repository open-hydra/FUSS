# Face Conductivity

## Inside a block

Between two cells of the same material, $k$ is taken at the mean temperature of the two cells:

$$
k_f = k\bigl(\tfrac12(T_L + T_R)\bigr).
$$

Between two materials the two half cells are in series, each with its own material at its own
temperature:

$$
k_f = \frac{h_L + h_R}{\dfrac{h_L}{k_L(T_L)} + \dfrac{h_R}{k_R(T_R)}},
$$

where $h_L$, $h_R$ are the widths of the two cells normal to the face (the edge of each cell across
the face, projected on $\hat{\mathbf n}_f$).

- The face gradient divides $T_R - T_L$ by $\tfrac12(h_L + h_R)$, so the flux is that of two layers in
  series: the same one a block connection balances (below).
- For equal cells $k_f$ is the harmonic mean $2k_Lk_R/(k_L + k_R)$.
- In 1-D, with $k$ constant in each material, a field linear in each layer is exact
  ([Multilayer Slab](../../../vv/1D-steady-state-multilayer-slab.md)).
- A side with $k = 0$ makes the face adiabatic.
- Under pyrolysis the two cells' effective conductivities $k_s$ replace $k(T)$: their mean between two
  cells of one material, the two half cells in series between two materials, with the same widths
  (see [Effective Properties](../../pyrolysis.md#effective-properties)).

## Block connections (101) and chimera faces (102)

With `diffusive-metric = stencil` a block connection is an interior face: one gradient of the two
cells, the stencil metric, and the interior conductivity rule. The tangential neighbours on the other
side are the cells of the other block.

With `mean`, and at every chimera face, the two sides are two half cells in series. The normal flux
is written on each side with that side's metric, conductivity and tangential differences, as a
function of the interface temperature $T_\text{int}$. On the side of cell $P$:

$$
q_P(T_\text{int}) = k_P\Bigl[2\,(T_\text{int} - T_P)\,\nabla\xi_n^P\cdot\hat{\mathbf n}_f\,s + \sum_{t}\tfrac12\bigl(T_{P,t+1} - T_{P,t-1}\bigr)\,\nabla\xi_t^P\cdot\hat{\mathbf n}_f\Bigr],
$$

with $s = +1$ if the face is on the high-index side of $P$ and $-1$ otherwise; $q_N(T_\text{int})$ is
built the same way for the neighbour $N$. Both are linear in $T_\text{int}$, so $q_P = q_N$ gives
$T_\text{int}$ in closed form, and the face flux is $q_P(T_\text{int})$. In 1-D this is the series
resistance

$$
Q = \frac{T_N - T_P}{\dfrac{\Delta x_P}{2\,k_P} + \dfrac{\Delta x_N}{2\,k_N}}.
$$

For a block connection the neighbour is the cell of the connected block, copied into the ghost
cells, with its metric. For a chimera face it is the ghost cell, filled from the donors, with its own
extrapolated metric.

**One flux per connection face.** The two records of a connection face (one per block) are paired at
set-up. One of them owns the face, computes the flux once, and gives it with opposite signs to the
two cells; between MPI ranks one value per face travels from the owner. The two cells therefore
receive exactly opposite shares. A mesh split into blocks gives the fluxes of the unsplit mesh when
the index directions agree and the face nodes are identical (test `ConnectionSplit`).

---
