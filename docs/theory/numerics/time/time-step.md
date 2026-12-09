# The Time Step

## Diffusive Stability Condition (VNN)

The explicit update is stable while the diffusion number of every cell stays below the limit of the
scheme. The time step of cell $i$ is

$$
\Delta t_i = \frac{\text{VNN}\,\rho c_p}{\sum_{d} k_d\,\lvert\nabla\xi_d\rvert_i^{2}},
$$

where $\nabla\xi_d$ is row $d$ of the cell metric (see [Grid Metrics](../spatial/metrics.md)) and
the sum runs over the directions of the mesh. $\rho$ and $c_p$ are taken at the cell temperature.

- **Orthogonal cells**: $\lvert\nabla\xi_d\rvert = 1/\Delta x_d$, and the condition is the familiar
  $\alpha\,\Delta t \sum_d 1/\Delta x_d^2 \le \text{VNN}$, $\alpha = k/(\rho c_p)$.
- **Skewed cells**: $\lvert\nabla\xi_d\rvert = 1/(\Delta x_d \sin\varphi)$ on a parallelogram whose
  edges meet at the angle $\varphi$, so the step shrinks with the skew.
- **Temperature-dependent properties**: the step follows the local values.

**Limits.** VNN is $\Delta t\,\lambda_{\max}/4$, with $\lambda_{\max}$ the largest eigenvalue of the
discrete diffusion operator. The stability limit is therefore

| Scheme | Limit |
|---|---|
| euler, RK2 | VNN ≤ 0.5 |
| RK3 | VNN ≤ 0.628 |

This is the convention of MOSE, so one value of `vnn` means one time step in a coupled deck. The
default is 0.15.

**Cells skewed in three directions.** On a uniform mesh $\lambda_{\max} = 4\,\alpha \sum_d
\lvert\nabla\xi_d\rvert^2$, except on 3-D cells skewed in all three pairs of directions. Let
$c_{12}, c_{13}, c_{23}$ be the cosines between the rows of $M$. When
$c_{12}^2 + c_{13}^2 + c_{23}^2 + 2c_{12}c_{13}c_{23} > 1$ (for example a rhombohedron with edges
115° apart), $\lambda_{\max}$ exceeds that value by a factor below 9/8. The step then multiplies its
sum by the bound $f = (2 + m + 1/m)/4$ of that factor, with $m + 1$ the largest eigenvalue of the
cosine matrix. $f$ is exact on rhombohedra and equal to 1 on every other cell and on every 2-D mesh.
The log prints its largest value as `Time-step skew factor (max)`.

**Face conductivities.** Each face flux carries the conductivity of its face (see
[Face Conductivity](../spatial/face-conductivity.md)), so $k_d$ is the larger of the two face
conductivities of the cell in direction $d$, each evaluated as its flux evaluates it:

$$
k_d = \max\bigl(k_{d-1/2},\,k_{d+1/2}\bigr).
$$

| Face | Conductivity |
|---|---|
| interior, one material | $k$ at the mean temperature of the two cells |
| interior, two materials | the series conductivity of the two half cells (up to twice the lower $k$) |
| block connection, chimera | $2k_Pk_N/(k_P+k_N)$ |
| wall, symmetry, coupling | the cell's own $k$ |

Where every face carries the cell's own $k$ the step is the plain cell formula. A block of one
material with a constant $k$ column is not even visited, so such meshes cost nothing more. Elsewhere
the face pass costs up to nine property lookups per cell and iteration (seven in 2-D). Taking the
larger of the two faces is conservative: Gershgorin's bound needs only their mean.

**VNN ramp.** With `vnn-rise-threshold = N` the step is scaled by $n/N$ during the first $N$
iterations.

!!! tip "Choosing VNN"
    Without IRS stay below the limit of the scheme (0.5 for euler and RK2, 0.628 for RK3), with a
    margin where the mesh varies quickly. The test suite checks both limits on Cartesian and skewed
    3-D cells (`VnnStability`, [Testing](../../../development/testing.md)). With IRS, steady runs can go
    higher: the test cases run at 1 with `irs-beta = 0.5`. An overshoot out of the property table
    stops the run ([Admissible updates](residual-smoothing.md#admissible-updates)).

---
