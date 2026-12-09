# Several Materials and Heat Sources

## Multi-Material Block Assignment

Each block is assigned a material through its initial-condition section, which ATLAS turns into the per-cell material index of the initial-condition file `INPUT/ic.*`:

```ini
[ICB-Block1]
type     = homogeneous
material = steel
T        = 300.0

[ICB-Block2]
type     = homogeneous
material = aluminium
T        = 300.0
```

The `material` keyword must match one of the names declared in `[GPB-Phase1]`.  A material may also change inside a block: the face between two materials takes the series conductivity of the two half cells (see [Face Conductivity](../../numerics/spatial/face-conductivity.md)).

---

## Multi-Material Interface Treatment

At a block connection between two materials each side keeps its own conductivity, $k_P(T_P)$ and $k_N(T_N)$, over its half cell, and the interface temperature follows from the continuity of the heat flux.  In one dimension the flux is that of two resistances in series, $(T_N - T_P)/\bigl(\Delta x_P/(2k_P) + \Delta x_N/(2k_N)\bigr)$, the harmonic mean of $k_P$ and $k_N$ for equal cell sizes.  Since $k$ depends on $T$, the interface conductances change as the solution evolves.  The discretisation is given in [Spatial Discretisation](../../numerics/spatial/face-conductivity.md#block-connections-101-and-chimera-faces-102); the [multi-material plate](../../../vv/2D-transient-multimat-plate.md) tests it.

---

## Volumetric Heat Generation

Each cell carries a heat source $\dot{q}_\text{vol}$ (W/m³), read from `INPUT/st.*` when that file exists (zero otherwise).  ATLAS (STB) writes it from the `[STB-Block<n>]` sections, one value per block:

```ini
[STB-Block1]
qvol = 5.0e5
```

The source enters every stage as $\Delta t\,\dot q_\text{vol}$ on $h$ (divided by $\rho\,c_p$ on $T$ with `prim`).  FUSS itself makes it depend neither on time nor on temperature; on coarse multigrid levels it is the volume average of the fine cells.

---
