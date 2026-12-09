# Finite Volumes

FUSS uses a **cell-centred finite volume method** on structured multi-block hexahedral grids. This
page describes the heat flux at interior faces, block connections and boundary faces, the ghost
cells, and the grid metrics.

---

## Finite Volume Framework

All variables are stored at **cell centres**. The semi-discrete update of cell $P$ (derived in
[The Heat Equation](../../physics/governing-equations.md)) is

$$
\rho_P\,c_{p,P}\,\frac{\mathrm{d}T_P}{\mathrm{d}t}
= \frac{1}{V_P}\sum_{f=1}^{6} Q_f\,A_f
\;+\;\dot{q}_{\text{vol},P}
$$

where $Q_f = \bigl(k\,\nabla T\!\cdot\!\hat{\mathbf{n}}_\text{out}\bigr)_f$ is the heat flux entering
the cell through face $f$ and $A_f$ the face area. The code accumulates the residual
$R_P = -\sum_f Q_f\,A_f$, the heat leaving the cell. A forward-Euler stage adds
$\Delta t_P\,(-R_P/V_P + \dot q_{\text{vol},P})$ to $h_P$, or that divided by $\rho_P\,c_{p,P}$ to
$T_P$ (see [Time Schemes](../time/index.md)).

Each stage computes the fluxes in three steps: ghost-cell fill, interior faces of each block,
boundary faces. On a 2-D grid (one cell in $k$) the gradient component along $k$ is dropped, and
faces 5 and 6 must be zero-flux faces (code `0` or `300`).

---

## Finite Volume Integral Form

In conservative form the stored quantity is the volumetric enthalpy

$$
h(T) = \int^{T}\!\rho(T')\,c_p(T')\,\mathrm{d}T', \qquad \frac{\mathrm{d}h}{\mathrm{d}T} = \rho(T)\,c_p(T),
$$

the **Energy** column of `properties.dat` (see [Material Properties](../../physics/materials/index.md)), so that $\partial h/\partial t = \rho\,c_p\,\partial T/\partial t$ also with temperature-dependent properties.  Integrating over a cell $\Omega_i$ and applying the divergence theorem gives

$$
\frac{\mathrm{d}}{\mathrm{d}t}\!\int_{\Omega_i}\!h(T)\,\mathrm{d}V
= \oint_{\partial\Omega_i}\! k(T)\,\nabla T\!\cdot\!\hat{\mathbf{n}}\,\mathrm{d}A
\;+\;\dot{q}_\text{vol}\,V_i
$$

Note that $h$ is not $\rho\,c_p\,T$ unless the properties are constant: with $\rho\,c_p$ varying, $\mathrm{d}(\rho\,c_p\,T)/\mathrm{d}T = \rho\,c_p + T\,\mathrm{d}(\rho\,c_p)/\mathrm{d}T$ would add a spurious term to the heat capacity.

Approximating all integrals with midpoint quadrature, and evaluating material properties at the cell-centre temperature $T_i$, yields the **semi-discrete update**

$$
\rho(T_i)\,c_p(T_i)\,\frac{\mathrm{d}T_i}{\mathrm{d}t}
= \frac{1}{V_i}\sum_{f=1}^{N_f}\!\bigl(k_f\,\nabla T\!\cdot\!\hat{\mathbf{n}}\bigr)_f\,A_f
\;+\;\dot{q}_{\text{vol},i}
$$

where $V_i$ is the cell volume, $f$ runs over the (up to six) faces of the hexahedral cell, $A_f$ is the face area, $\hat{\mathbf{n}}$ is the outward unit normal, and $k_f$ is the face conductivity.  How $\nabla T$ and $k_f$ are evaluated at interior, block-connection and boundary faces is described in [Diffusive Flux](diffusive-flux.md), [Face Conductivity](face-conductivity.md) and [Boundary Faces](boundary-faces.md).

---

## Multi-Block Structure

FUSS supports an arbitrary number of structured hexahedral blocks.  Each cell carries a material index, an initial temperature and $\dot q_\text{vol}$; each boundary cell face carries a boundary condition.  Blocks exchange heat through block connections (101) and chimera overlaps (102), and the solver treats the assembled multi-block domain as a single computational grid.  A material may change at a block boundary or inside a block (see [Face Conductivity](face-conductivity.md)).

---

## References

1. J. H. Ferziger, M. Perić, R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
2. F. Moukalled, L. Mangani, M. Darwish, *The Finite Volume Method in Computational Fluid Dynamics*, Springer, 2016.
3. R. Eymard, T. Gallouët, R. Herbin, "Finite volume methods," in *Handbook of Numerical Analysis*, Vol. VII, 2000.
4. M. Vinokur, *An analysis of finite-difference and finite-volume formulations of conservation laws*, NASA CR-177416, 1986.
