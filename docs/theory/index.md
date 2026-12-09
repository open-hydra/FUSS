# Theoretical Guide

The equations FUSS solves and how it solves them. **Physics** describes the heat equation in solids, its boundary
conditions and the tabulated material properties; **Numerics** the cell-centred finite-volume method on multi-block
grids and the explicit time integration.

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

The single unknown is the **temperature** $T$; each cell also carries a material index and a volumetric heat source.
There are no velocity, pressure, or species fields.
