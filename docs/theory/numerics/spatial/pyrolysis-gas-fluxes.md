# Pyrolysis-Gas Fluxes

The gas closures of [Pyrolysis](../../pyrolysis.md) add the gas-enthalpy flow to the residual $R$ of every
stage, after the boundary fluxes, and the type-2 closure solves a pressure equation once per step.

## Type 1: enthalpy along the outflow lines

Along each line of `outflow-direction`, from the sealed end, the gas mass flow through the downstream
face of cell $s$ is $\dot M_s = \dot M_{s-1} + \pi_s V_s$. The cell's residual gains

$$
R_s \mathrel{+}= \dot M_s\,h_g\bigl(T_{s+1/2}\bigr) - \dot M_{s-1}\,h_g\bigl(T_{s-1/2}\bigr),
\qquad
T_{s+1/2} = \tfrac12\,(T_s + T_{s+1}),
$$

with $h_g$ at `p-gas`. At the exit face $T_{N+1/2}$ is the wall temperature its boundary condition
computed in the same stage (the cell temperature if none set one). The face temperature is central;
it stays free of oscillations while the cell Péclet number $\dot m_{pg}\,c_{p,g}\,\Delta x / k_s$ is
below 2, which the code does not check. Each line is summed serially and the lines in parallel, so
the result does not depend on the thread count.

## Type 2: Darcy face flux

The gas mass flow through a face is the tensor analogue of the heat flux of
[Diffusive Flux](diffusive-flux.md). Between cells $L$ and $R$
across a face normal to $\xi_n$, with the index differences $G_n = p_R - p_L$ and
$G_t = \tfrac14\bigl[(p_{L,t+1} - p_{L,t-1}) + (p_{R,t+1} - p_{R,t-1})\bigr]$ (no $G_k$ on a 2-D mesh):

$$
F_f = A_f\,\hat{\mathbf n}_f\cdot\bigl(\boldsymbol\Gamma_f\,\nabla p\bigr)
= A_f \sum_d G_d\,\bigl[(M_f)_{d,:}\cdot\boldsymbol\Gamma_f\,\hat{\mathbf n}_f\bigr]
= C_f\,(p_R - p_L) + E_f ,
$$

$$
M_f = \tfrac12\,(M_L + M_R),
\qquad
\boldsymbol\Gamma_f = \tfrac12\,(\boldsymbol\Gamma_L + \boldsymbol\Gamma_R),
\qquad
C_f = A_f\,(M_f)_{n,:}\cdot\boldsymbol\Gamma_f\,\hat{\mathbf n}_f .
$$

- $F_f$ is the gas mass flow [kg/s] into $L$ and out of $R$: the gas flows down the pressure gradient,
  $\dot{\mathbf m}_g = -\boldsymbol\Gamma\nabla p$.
- $C_f$ multiplies the normal difference; $E_f$ holds the tangential differences. The line-implicit
  solver puts $C_f$ on the matrix and takes $E_f$ from the current iterate.
- The second equality takes $\boldsymbol\Gamma_f\hat{\mathbf n}_f$ for $\hat{\mathbf n}_f\cdot\boldsymbol\Gamma_f$: it holds
  for a symmetric tensor ($\mathbf K$ is checked at set-up, the Klinkenberg $\mathbf B$ is not).
- $\boldsymbol\Gamma = \rho_g\mathbf K_\text{eff}/\mu$ of each cell is evaluated once per step at the
  start-of-step state; the face metric is always the mean of the two cell metrics, whatever
  `diffusive-metric` says.

**Open face.** The pressure $p_w$ is imposed at the face, half a cell from the centre of cell $P$:

$$
F_w = C_w\,(p_w - p_P) + s\,E_w,
\qquad
C_w = 2\,A_f\,(M_P)_{n,:}\cdot\boldsymbol\Gamma_f\,\hat{\mathbf n}_f,
\qquad
\boldsymbol\Gamma_f = \tfrac12\bigl[\boldsymbol\Gamma_P + \boldsymbol\Gamma(p_w, T_P^n, \chi_P^n)\bigr],
$$

with $M_P$ the cell metric, $s = -1$ on a low-index face and $+1$ on a high one, and $E_w$ from the
central differences of $P$ along the face. The factor 2 is the half-cell distance, as in $G$ of the
[wall faces](boundary-faces.md#walls-301305). The outward mass flux of the face is $\dot m_{pg} = -F_w/A_f$.

**Impermeable face.** No flow.

**Ghost cells.** The ghost cells of every face but a block connection, open faces included, mirror
the interior pressure (zero normal gradient): $p_w$ enters the open-face flux, never a ghost. The
ghosts enter the tangential differences of the neighbouring faces and the central differences of the
cell outputs $\mathbf u_g$ and $\dot m_{pg} = \lvert\boldsymbol\Gamma\nabla p\rvert$, which therefore do not see
$p_w$; the mass flux of an open face is its own $-F_w/A_f$.

**Block connection (101).** The interior kernel with $M_f = \tfrac12(M_P + M_N)$, the face tensor
$\tfrac12(\boldsymbol\Gamma_P + \boldsymbol\Gamma_N)$ of the two cells' own coefficients and the
tangential differences of both sides. Both blocks evaluate the same expression, so the face carries
the same gas mass out of one block and into the other. The neighbour's pressure comes from the ghost
layer of the previous sweep (block Jacobi); at convergence the two blocks agree. Chimera faces have
no pressure condition and are refused.

**Storage and source.** The cell row is completed by the storage and the production of
[Discrete pressure equation](../../pyrolysis.md#discrete-pressure-equation):

$$
r_i = \sum_f F_f + \pi^\ast_i V_i - \bigl(\eta^\ast_i p_i - G_i^n\bigr)\frac{V_i}{\Delta t} = 0 .
$$

## Type 2: gas-enthalpy flux

The gas enthalpy is advected with the Darcy mass flux of the solved $p^{n+1}$, by the same kernel
with the cell tensors $\mathbf g = h_g(p^{n+1}, T)\,\boldsymbol\Gamma$, $T$ the stage temperature:

$$
Q_f = C_f^{(g)}\,(p_R - p_L) + E_f^{(g)},
\qquad
\mathbf g_f = \tfrac12\,(\mathbf g_L + \mathbf g_R),
$$

which enters $L$ and leaves $R$ like $F_f$. The face value of $h_g\boldsymbol\Gamma$ is the mean of the
two cells': a central scheme. At an open face the enthalpy flow is $h_g(p_w, T_w)\,F_w$, with $T_w$ the
wall temperature its boundary condition computed in the stage (the cell temperature if none set
one) and $F_w$ the mass flow of the pressure solve's expression. A block connection uses the
connection kernel on $\mathbf g$.

With `time-scheme = tr-bdf2` the mass flow is the step mean of the two-stage pressure step, the states
$n$, $\gamma$, $n+1$ weighted $w$, $w$, $d$. Each state's face flow is split into its two one-sided
halves, the flows with the face tensors $\boldsymbol\Gamma_L/2$ and $\boldsymbol\Gamma_R/2$ (the kernel
is linear in the face tensor, so $a_L + a_R$ is the face flow), and

$$
Q_f = h_L\,\bar a_L + h_R\,\bar a_R ,
\qquad
\bar a_{L,R} = w\,a^n_{L,R} + w\,a^\gamma_{L,R} + d\,a^{n+1}_{L,R},
$$

with $h$ of each cell at the stage's temperature and pressure: the same central weighting as
$(h_L\boldsymbol\Gamma_L + h_R\boldsymbol\Gamma_R)/2$. An open face carries its step-mean inflow at
$h_g(q_s, T_w)$, $q_s$ the face's wall pressure at the stage; a block connection its two halves, each
at its own cell's enthalpy.

## Measured order

On the exact cases of `test/pyrolysis/`: the steady pressure profile of a sealed slab with a source
converges at 1.94, 1.97 and 1.98 (20 to 160 cells); transient pressure diffusion at 2.08 in space
and first order in time; steady transpiration through two open faces, gas enthalpy included, at
2.00; a sharp decomposition front at 1.04.

---
