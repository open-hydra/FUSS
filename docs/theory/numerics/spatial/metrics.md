# Grid Metrics

## Cell metric

The metric of a cell comes from the matrix $A$ whose rows are its mean edge vectors
$\partial\mathbf{x}/\partial\xi$, $\partial\mathbf{x}/\partial\eta$, $\partial\mathbf{x}/\partial\zeta$
(each the mean of the four parallel edges):

$$
\begin{pmatrix}\Delta x \\ \Delta y \\ \Delta z\end{pmatrix}
= A^{T}
\begin{pmatrix}\Delta\xi \\ \Delta\eta \\ \Delta\zeta\end{pmatrix}
$$

Each cell stores $M = A^{-T}$. Its rows are $\nabla\xi$, $\nabla\eta$, $\nabla\zeta$: it maps index
differences of $T$ to the Cartesian gradient. The time step uses the cell metric (see
[The Time Step](../time/time-step.md#diffusive-stability-condition-vnn)); the faces use the metric
of [Diffusive Flux at Interior Faces](diffusive-flux.md).

## Face areas and cell volumes

The face area vector $A_f\,\hat{\mathbf{n}}_f$ is half the cross product of the two face diagonals,
oriented towards increasing index. The cell volume is the exact volume of the trilinear cell:

$$
V = \frac{1}{6}\sum_{d=1}^{3} \mathbf{e}_d \cdot \left(\mathbf{S}_{d-} + \mathbf{S}_{d+}\right),
$$

with $\mathbf{e}_d$ the mean edge of direction $d$ and $\mathbf{S}_{d\mp}$ the area vectors of its two
faces, both along $+d$. It is exact on every cell, twisted faces included, and the cell volumes of a
block sum to the volume enclosed by its boundary faces. The formula uses only differences of nodes,
so its rounding is that of the cell size, not of the coordinates.

## Mesh checks at set-up

FUSS stops at set-up, with exit code 1 on every rank, on a mesh it cannot solve correctly. Each
message names the block and the cell.

- **Degenerate cell**: $\lvert\det A\rvert \le 10^{-12}\,\lvert A_1\rvert\lvert A_2\rvert\lvert A_3\rvert$
  ($\lvert A_d\rvert$ the length of row $d$), for every cell and every ghost cell.
- **Cell turned over**: a volume whose sign differs from that of $\det A$ at the cell centre.
- **Cell folded at a corner**, on every grid level: at a corner,
  $s\,\mathbf{e}_i\cdot(\mathbf{e}_j\times\mathbf{e}_k) \le 10^{-12}\,|\mathbf{e}_i||\mathbf{e}_j||\mathbf{e}_k|$,
  with $\mathbf{e}_{i,j,k}$ the three edges from that corner and $s$ the orientation of the block.
  Corners with an edge of zero length (on an axis) are skipped. In 2-D the corners decide for the
  whole cell; in 3-D they are a necessary condition.
- **Cell turned against its block**: a block takes the orientation of its first cell, right-handed
  ($\mathbf{e}_i\cdot(\mathbf{e}_j\times\mathbf{e}_k) > 0$) or left-handed ($< 0$); a cell whose volume
  or $\det A$ has the other sign stops the set-up. A block numbered left-handed throughout runs: its
  volumes are stored positive and its face normals take the block's orientation, so that they point along
  increasing index on every cell, as in a right-handed block.
- **Block one cell across**, on every grid level:
    - the block across a block connection must have at least two cells across its face, because the
      two ghost layers of the connection are its first two cells;
    - a block with one cell in a direction $d$ (other than $k$ of a 1-D or 2-D mesh) must have the
      lines of $d$ orthogonal to the others ($|\cos| \le 10^{-3}$). The face gradient takes no
      difference along a direction with one cell, so a sheared block would lose part of its flux.
      An orthogonal block one cell across runs.
- **Ghost layer turned over behind a chimera face**: the first ghost layer must keep the sign and
  size of the first cell ($\det A \cdot \det A_1 > 10^{-12}\det A_1^2$). The message gives the ratio
  of the first two cells across the face. The same mesh with a wall instead runs.

## Ghost metrics

- Block connection: copied from the connected block.
- Symmetry: mirrored, one layer at a time.
- Every other face, chimera included: computed from nodes extrapolated **linearly** along the index
  lines, $N_{-g} = 2N_{-g+1} - N_{-g+2}$.

Every ghost layer thus keeps the edge across the face of the first cell. Its edges along the face
are extrapolated too: where they change sharply across the first cell they can turn a layer over (on
a plane 2-D mesh, growth by 3 or more turns the first layer over, 5/3 the second). Only the first
ghost layer behind a chimera face is read by a flux; that is why only it is checked for sign.

---
