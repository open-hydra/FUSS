# Ghost Cells and Block Connectivity

Each block carries two layers of ghost cells, filled before the fluxes of every Runge–Kutta stage:

- **Block connection (101)**: copies of the temperature and material of the connected block, with
  the index permutation of the face. Between MPI ranks the values travel in non-blocking messages,
  posted before the local boundary work.
- **Walls, null, symmetry and coupling faces**: as described above.
- **Chimera (102)**: each ghost layer has its own donor list (`n1`, `n2` lines in `bc.txt`). The
  ghost value is the volume-weighted enthalpy of the donors, $h_g = \sum_c f_c\,h(T_c)$, converted
  back to $T_g$. All donors of a ghost must share one material.
- The tangential neighbours of connection and chimera faces, which may be ghost cells of a
  neighbouring block, are collected last.

The flux loops then run on each block independently. OpenMP threads share the cells of a block, and
MPI distributes whole blocks (see [Parallel Execution](../../../user/parallel.md)).

---
