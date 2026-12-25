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

Under pyrolysis this face pass is not made: the step takes $k_s/(\rho_s\,c_{p,s})$ of the cell (see
[Time Step with Pyrolysis](#time-step-with-pyrolysis)).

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

## Time Step with Pyrolysis

With `[FUSS-Pyrolysis]` the run is time-accurate, with `integration-variables = cons`, without IRS and on one grid level (the set-up refuses anything else). The Runge–Kutta stages advance the stored energy $E$ and the reaction advancements $\chi$ together; the type-2 gas closure adds a pressure solve before them. The model is that of [Pyrolysis](../../pyrolysis.md).

### Order of operations

One step from $t^n$ to $t^{n+1} = t^n + \Delta t$:

1. **Time step.** $\Delta t$ is the global minimum of the cell steps (below).
2. **Wall values.** The env tables of the ablating walls (306), and the exchange values of the coupled ones (307), are evaluated once, at $t^{n+1}$.
3. **Start-of-step state.** $T^n$, $\chi^n$ and, under type 2, $p^n$ and the stored gas $G^n$ are saved.
4. **Pressure (type 2).** The pressure equation is solved once for $p^{n+1}$, with coefficients from the start-of-step state and the production predicted at the mid-step temperature. The first step of a new run is run twice, the second time with the history the first pass supplies. With `time-scheme = tr-bdf2` it is solved in two implicit stages, at $t^n + \gamma\Delta t$ and $t^{n+1}$, with coefficients and production predicted at the stage times ([Second-order pressure step](../../pyrolysis.md#second-order-pressure-step)).
5. **Stages** $s = 1 \dots n_\text{RK}$, at the stage times of the scheme:
    1. ghost cells of $T$ and $\chi$;
    2. conduction fluxes with $k_s$, then the boundary fluxes; an ablating wall solves its surface energy balance here;
    3. **kinetics**: for every reaction, the closed-form increment $\delta\chi_r^{(s)} = \Phi(\chi_r^n;\ \kappa_r(T^{(s)}),\ \Delta t) - \chi_r^n$ from the start-of-step advancement over the full step, with $\kappa$ at the stage temperature;
    4. **gas enthalpy**: type 1 integrates the stage production along the outflow lines and adds the enthalpy flow; type 2 adds the enthalpy flow of the Darcy mass flux of $p^{n+1}$;
    5. **update**: $E$ and $\chi$ are advanced with the weights of the scheme, then $T$ is found by inverting $E$ at the new $\chi$, and the cached $\rho_s$, $c_{p,s}$, $k_s$ are refreshed.
6. **Gas-mass closure (type 2).** The difference between the gas the solid released in the stages and the gas the pressure solve expelled goes into $G^{n+1}$, and $T$ is inverted again at constant $E$.

**Kinetics in the stages.** Each stage applies its increment as a forward-Euler stage applies $\Delta t\,\mathcal L$, so with the coefficients of [Time Schemes](index.md)

$$
\chi^{n+1} = \chi^n + \sum_s b_s\,\delta\chi^{(s)},
\qquad
b = (1);\ (\tfrac12, \tfrac12);\ (\tfrac16, \tfrac16, \tfrac23)
$$

for euler, RK2 and RK3. Each increment is exact for the rate frozen at its stage temperature, and the weights are positive and sum to 1, so a stiff reaction ($\kappa\Delta t \gg 1$) cannot overshoot $\chi = 1$. The stored energy is advanced by the stage formula of the scheme itself, with the stage increment $\Delta t\,(-R/V + \dot q_\text{vol})$.

**Pressure in the stages (type 2).** Every stage reads $p^{n+1}$ as frozen data. With `time-scheme = tr-bdf2` the stages read the step-mean gas mass flow of the two pressure stages and price the gas enthalpy at their own pressure $p^n + c_s(p^{n+1} - p^n)$. The state at which a stage inverts $E$ carries the share of the step the stage has reached: $p^{(s)} = p^n + c_s(p^{n+1} - p^n)$ and $G^{(s)} = G^n + c_s(G^{n+1} - G^n)$, with $c_s$ the time fraction of the stage's output (SSP RK3: 1, ½, 1). The first stage starts from $E^n$ itself.

### What limits the time step

The cell step keeps the VNN form of [Diffusive Stability Condition](#diffusive-stability-condition-vnn) with the cached properties of the cell:

$$
\Delta t_i = \frac{\text{VNN}}{\alpha_i\,f\sum_d \lvert\nabla\xi_d\rvert_i^2},
\qquad
\alpha_i = \frac{k_{s,i}}{\rho_{s,i}\,c_{p,s,i}} .
$$

A face between two materials needs no face pass. It takes the two half cells in series, so its term of the energy
norm of the discrete operator is

$$
C_f\,(T_L - T_R)^2 = \min_{T_f}\Bigl[D_L\,(T_L - T_f)^2 + D_R\,(T_f - T_R)^2\Bigr] \le D_L\,T_L^2 + D_R\,T_R^2,
\qquad D = \frac{2k_sA}{h},
$$

$D$ being the conductance of a half cell. The largest eigenvalue of the operator is therefore at most that of the two
materials apart, each with a fixed temperature on the interface, and the cell step of each side covers that problem:
the step is stable up to the nominal `vnn` (0.5 for euler and RK2, 0.628 for RK3) at a material jump as in one
material. At the nominal value itself the shortest mode is not damped, for one material or two (its amplification
factor has modulus 1), so a sharp start leaves an oscillation from cell to cell that does not decay: accuracy needs
a `vnn` below the limit. Within one material the face takes the mean of the two $k_s$, which has no such bound: across
a front sharp to one cell, a $k_s$ ratio above about 1.2 can exceed the nominal limit.

| Enters $\Delta t$ | Does not enter $\Delta t$ |
|--------------------|----------------------------|
| $k_s$, $\rho_s$, $c_{p,s}$ of the cell (current $T$ and $\chi$) | the face conductivities (no face pass; a face between two materials is bounded above) |
| the cell metric and the skew factor $f$ | the heat capacity of the stored gas (leaving it out only shortens $\Delta t$) |
| `vnn` and its ramp | the reaction rates: the kinetics are integrated in closed form |
| | the gas pressure: it is solved implicitly |
| | the gas advection: no Péclet or Courant limit is applied |
| | the surface energy balance of an ablating wall |

The time step does not resolve the reactions. A step that is long compared with $1/\kappa$ stays stable but loses accuracy, and under type 2 a mid-step prediction that crosses a threshold temperature can force the [end-of-step correction](../../pyrolysis.md#end-of-step-mass-correction) to draw on the solid.

### Residual

The residual of a pyrolysis run adds the change of the advancements, and under type 2 that of the pressure scaled by `p-ref` (see [Time-accurate mode](index.md#time-accurate-mode-time-accurate-true)). It is reported only: a time-accurate run ends at `time-threshold` or `iter-threshold`.

---
