# Time Schemes

FUSS advances the semi-discrete heat equation with an explicit time scheme. This page describes the
schemes, the stability limit of the time step, the steady and time-accurate modes, implicit residual
smoothing, and multigrid: grid sequencing and FAS cycles.

---

`time-scheme` selects **euler** (default, forward Euler), **RK2** (Heun) or **RK3** (SSP,
Shu–Osher):

$$
\begin{aligned}
\textsf{euler}:\quad T^{n+1} &= T^n + \Delta t\;\mathcal{L}(T^n)\\[6pt]
\textsf{RK2}:\quad T^{(1)} &= T^n + \Delta t\;\mathcal{L}(T^n)\\
T^{n+1} &= \tfrac{1}{2}\,T^n + \tfrac{1}{2}\bigl(T^{(1)} + \Delta t\;\mathcal{L}(T^{(1)})\bigr)\\[6pt]
\textsf{RK3}:\quad T^{(1)} &= T^n + \Delta t\;\mathcal{L}(T^n)\\
T^{(2)} &= \tfrac{3}{4}\,T^n
  + \tfrac{1}{4}\bigl(T^{(1)} + \Delta t\;\mathcal{L}(T^{(1)})\bigr)\\
T^{n+1} &= \tfrac{1}{3}\,T^n
  + \tfrac{2}{3}\bigl(T^{(2)} + \Delta t\;\mathcal{L}(T^{(2)})\bigr)
\end{aligned}
$$

$\mathcal{L}(T)$ is the spatial residual of the heat equation:

$$
\mathcal{L}(T_i) =
\frac{1}{\rho_i\,c_{p,i}}\!\left[
\frac{1}{V_i}\sum_{f} Q_f\,A_f
\;+\;\dot{q}_{\text{vol},i}
\right]
$$

This is the `prim` form. With `integration-variables = cons` (the default) the stages advance the
volumetric enthalpy $h_i$ with the bracket alone, and $T_i$ is recovered from the $h(T)$ table after
each stage. Since $\mathrm{d}h/\mathrm{d}T = \rho\,c_p$, both forms integrate the same equation (see
[The Heat Equation](../../physics/governing-equations.md#state-vector)).

- The schemes are first, second and third order in time. The RK stages are convex combinations of
  forward-Euler steps (SSP).
- Boundary time tables are read at the stage time $t^n + c_s\,\Delta t$ ($c = 0$; $0, 1$;
  $0, 1, \tfrac12$), which keeps the temporal order.
- Ghost cells are refilled before every stage.

---

## Operating Modes

### Time-accurate mode (`time-accurate = true`)

Every cell advances with the global minimum time step. The run goes on to `time-threshold` (or
`iter-threshold`), writing snapshots every `sol-dtime` or `sol-diter`. `res-threshold` does not end
it. Use this mode for every transient problem.

The residual is still printed and written to `residual-history.dat` every `res-diter` iterations: the
Euclidean norm over all cells of the change of one iteration, $r = \sqrt{\sum (T - T^{\mathrm{old}})^2
+ \sum \sum_r (\chi_r - \chi_r^{\mathrm{old}})^2 + \sum \left((p - p^{\mathrm{old}})/p_{\mathrm{ref}}\right)^2}$,
where the reaction advancements `chi_r` count with pyrolysis and the gas pressure with the type-2 gas
closure ($p_{\mathrm{ref}}$ = `[FUSS-Darcy] p-ref`, default 101325 Pa); without them it is the
temperature change alone.

### Steady mode (`time-accurate = false`)

Each cell uses its own **local** time step. This pseudo-time marching reaches steady state much
faster on grids with widely varying cell sizes.

!!! warning "Local time stepping and transient accuracy"
    Local time stepping destroys temporal accuracy. Do not use it when the transient history
    matters.

**Convergence test.** The residual is the Euclidean norm, over all cells, of the temperature change
of one iteration, evaluated every `res-diter` iterations. A steady run ends when the residual has
fallen by the factor `res-threshold` from its value at the first iteration (of the grid level, with
multigrid). The default, 1e-10, is a fall of ten orders.

- **The test is relative, as in MOSE.** The norm grows with the temperature level and with the
  square root of the cell count, so an absolute threshold would stop the same problem at different
  depths on different meshes.
- **A residual that rises before it falls** ends the run when it is `res-threshold` times the first
  one: later than a test relative to its peak, never earlier.
- **Restart.** The first residual is stored with every solution (`FUSS_RES_REFERENCE`), so a restart
  ends where the uninterrupted run ends.
- `residual-history.dat` and the log report the residual as it is, not divided by the first one.

---
