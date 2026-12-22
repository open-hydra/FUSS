# The Heat Equation

FUSS solves the **heat equation for solid continua** on structured multi-block grids.  The single unknown is the temperature field $T(\mathbf{x}, t)$.  Both transient and steady-state problems are supported.

---

## Transient Heat Equation

The governing equation for heat conduction in a solid with volumetric heat generation is

$$
\rho(T)\, c_p(T)\, \frac{\partial T}{\partial t}
= \nabla\!\cdot\!\bigl(k(T)\,\nabla T\bigr) + \dot{q}_\text{vol}
$$

where

| Symbol | Quantity | Unit |
|--------|----------|------|
| $\rho(T)$ | Density | kg/m³ |
| $c_p(T)$ | Specific heat capacity | J/(kg·K) |
| $T$ | Temperature | K |
| $k(T)$ | Thermal conductivity | W/(m·K) |
| $\dot{q}_\text{vol}$ | Volumetric heat generation rate | W/m³ |

All three material properties — $k$, $\rho$, and $c_p$ — can depend on temperature.  When they do, the equation is **non-linear**: the diffusivity $\alpha(T) = k(T)/[\rho(T)\,c_p(T)]$ changes with the local solution, and $\nabla\!\cdot\!(k(T)\,\nabla T)$ contains the term $\mathrm{d}k/\mathrm{d}T\,\lvert\nabla T\rvert^2$.  The explicit time step of each cell uses the $\alpha$ of its current temperature (see [The Time Step](../numerics/time/time-step.md#diffusive-stability-condition-vnn)).

Properties are tabulated per material against temperature and interpolated linearly (see [Material Properties](materials/index.md)).  $\dot q_\text{vol}$ is given per cell in `INPUT/st.*` (zero without that file); FUSS itself keeps it constant.

---

## Steady-State Limit

When `time-accurate = false`, FUSS marches the transient equation to convergence with a local time step per cell, optionally accelerated by implicit residual smoothing and grid sequencing (see [Time Schemes](../numerics/time/index.md)).  The converged solution satisfies the steady-state heat equation

$$
\nabla\!\cdot\!\bigl(k\,\nabla T\bigr) + \dot{q}_\text{vol} = 0
$$

The convergence measure is the Euclidean norm, over all cells of all blocks, of the temperature change in one iteration,

$$
r = \Bigl[\sum_{i} \bigl(T_i^{n+1} - T_i^{n}\bigr)^2\Bigr]^{1/2},
$$

evaluated every `res-diter` iterations.  A steady run stops when $r$ has fallen to `res-threshold` times its value at the first iteration (of the grid level), or when the iteration limit is reached; a time-accurate run stops at the time or the iteration limit.

---

## State Vector

FUSS advances a single cell-centred variable, the temperature:

$$
\mathbf{P} = [T]
$$

Each cell also carries a material index, read with $T$ from the initial-condition file, and $\dot q_\text{vol}$ (see [Several Materials and Heat Sources](materials/multi-material.md#volumetric-heat-generation)).  Without pyrolysis there is no velocity, pressure, or species field (see [Decomposing Materials](#decomposing-materials)).  The key `integration-variables` selects what the Runge–Kutta stages advance; both options integrate the same equation:

| `integration-variables` | Advanced quantity | Update of a stage |
|---|---|---|
| `cons` (default) | volumetric enthalpy $h_i = h(T_i)$ | $h_i$ by $\Delta t\,[\tfrac{1}{V_i}\sum_f (k_f\nabla T\cdot\hat{\mathbf n})_f A_f + \dot q_{\text{vol},i}]$, then $T_i$ by inverting the $h(T)$ table |
| `prim` | temperature $T_i$ | the same increment divided by $\mathrm{d}h/\mathrm{d}T = \rho(T_i)\,c_p(T_i)$ |

The two agree as long as the Energy column is the integral of $\rho\,c_p$, as ATLAS GPB writes it; FUSS checks the table when it loads it and warns when $\mathrm{d}h/\mathrm{d}T$ differs from $\rho\,c_p$ by more than 1 % (see [Material Properties](materials/index.md#energy-column-and-the-enthalpy-inversion)).  The [variable-$c_p$ plate](../../vv/2D-transient-variable-cp-plate.md) checks both paths.

---

## Decomposing Materials

With a `[FUSS-Pyrolysis]` section the solid is a porous material that decomposes into a char and a pyrolysis gas, and the heat equation above is replaced.

- The integrated variable is the total stored energy $E(T, \chi)$ of the solid (and, with the type-2 gas closure, of the gas in its pores), not $h(T)$ of `properties.dat`.
- Each cell carries the advancement $\chi_r$ of every decomposition reaction, advanced with $T$ by the same Runge–Kutta stages; the type-2 closure adds the gas pressure, solved once per step.
- The energy balance gains the enthalpy flow of the pyrolysis gas. The density follows from $\chi$; the conductivity and the specific heat blend the virgin and char tables.
- The run must be time-accurate, with `integration-variables = cons`, no IRS and one grid level.

The model and both gas closures are given in [Pyrolysis](../pyrolysis.md); the surface energy balance of the ablating walls 306 and 307 in [Ablating Wall](../ablation.md).

---

## References

1. O. C. Zienkiewicz, R. L. Taylor, *The Finite Element Method*, Vol. 1, 6th ed., Butterworth-Heinemann, 2005.
2. E. Kreyszig, *Advanced Engineering Mathematics*, 10th ed., Wiley, 2011.
3. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine, *Fundamentals of Heat and Mass Transfer*, 7th ed., Wiley, 2011.
