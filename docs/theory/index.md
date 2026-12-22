# Theoretical Guide

The equations FUSS solves and how it solves them. **Physics** describes the heat equation in solids, its boundary
conditions and the tabulated material properties; **Numerics** the cell-centred finite-volume method on multi-block
grids and the explicit time integration; **Pyrolysis** and **Ablating Wall** the decomposing (pyrolysing) materials
and their surface energy balance.

<div class="grid cards" markdown>

-   :material-atom:{ .lg .middle } __Physics__

    ---

    The heat equation and its steady limit, the boundary conditions, the material properties, several materials and
    heat sources

    [:octicons-arrow-right-24: Physics](physics/governing-equations.md)

-   :material-grid:{ .lg .middle } __Numerics__

    ---

    Finite volumes, the diffusive flux and face conductivity, boundary faces and ghost cells, metrics, time schemes,
    the time step, residual smoothing, multigrid

    [:octicons-arrow-right-24: Numerics](numerics/spatial/index.md)

-   :material-fire:{ .lg .middle } __Pyrolysis__

    ---

    Decomposing porous solid: reaction advancements and Arrhenius kinetics, stored energy without a decomposition source, blended properties, type-1 and type-2 (Darcy) gas closures

    [:octicons-arrow-right-24: Pyrolysis](pyrolysis.md)

-   :material-wall:{ .lg .middle } __Ablating Wall__

    ---

    Surface energy balance of BC 306 and 307, blowing correction, B′ tables, env table versus coupled exchange, Newton–Picard solution

    [:octicons-arrow-right-24: Ablating wall](ablation.md)

</div>

## Overview

FUSS advances the heat equation in conservative form on structured multi-block grids with a cell-centred
finite-volume method:

| Stage | Method | Pages |
|-------|--------|------|
| **Governing equation** | Transient (or steady-state) heat diffusion in solids | [The Heat Equation](physics/governing-equations.md), [Boundary Conditions](physics/boundary-conditions.md) |
| **Material model** | Tabulated, temperature-dependent $k$, $\rho$, $c_p$ and enthalpy per material | [Material Properties](physics/materials/index.md), [The Property Table](physics/materials/property-table.md), [Several Materials](physics/materials/multi-material.md) |
| **Spatial discretisation** | Cell-centred FVM, central differences with metric terms; wall flux $q_\text{in} = G\,(T_w - T) + C$ | [Finite Volumes](numerics/spatial/index.md), [Diffusive Flux](numerics/spatial/diffusive-flux.md), [Face Conductivity](numerics/spatial/face-conductivity.md), [Boundary Faces](numerics/spatial/boundary-faces.md), [Ghost Cells](numerics/spatial/ghost-cells.md), [Grid Metrics](numerics/spatial/metrics.md) |
| **Time marching** | Explicit Euler (default), RK2 or SSP RK3 with VNN-limited local or global time step; IRS, multigrid | [Time Schemes](numerics/time/index.md), [The Time Step](numerics/time/time-step.md), [Residual Smoothing](numerics/time/residual-smoothing.md), [Multigrid](numerics/time/multigrid/index.md), [The FAS Cycle](numerics/time/multigrid/fas-cycle.md) |
| **Pyrolysis** (optional) | Stored energy $E(T, \chi)$, closed-form kinetics, quasi-steady 1-D or Darcy gas flow | [Pyrolysis](pyrolysis.md) |
| **Ablating wall** (optional) | Surface energy balance with blowing and B′ tables, solved for $T_w$ | [Ablating Wall](ablation.md) |

Without pyrolysis the single unknown is the **temperature** $T$; each cell also carries a material index and a volumetric heat source, and there are no velocity, pressure or species fields. With pyrolysis each cell also carries the advancement of every decomposition reaction and, with the type-2 gas closure, the gas pressure (and, for output, the gas velocity).
