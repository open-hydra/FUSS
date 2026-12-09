# Multigrid

With `levels = n` (n > 1), FUSS builds n grids. Each coarser level merges 2 × 2 × 2 cells (2 × 2 in 2-D) of the finer
one. How to set it up is in [Multigrid and FAS](../../../../user/advanced/multigrid.md).

## The grid hierarchy

- The cell counts of every block must be divisible by $2^{n-1}$, and the coarsest level must keep at least 2 cells
  per direction.
- Each level has its own metrics, its own ghost cells and, with chimera faces, its own donors.

## Grid sequencing

The run starts on the coarsest level, from the initial field restricted to it: the volume average of $h$. Level $m$
then runs until it stops, and its solution is prolongated, by trilinear interpolation, to the next finer level. The
finest level runs to the end of the run.

A coarse level is not visited again. This is plain grid sequencing (`cycle = none`, the default): it gives the fine
grid a cheap first guess, but does not speed up the convergence on the fine grid itself. The cycles do that:

| | Grid sequencing | FAS cycles |
|---|---|---|
| Coarse levels | visited once, on the way down to the fine grid | visited at every step of every level above them |
| What they remove | the error of the initial field, once | the smooth part of the error, at every step |
| Fine-grid convergence | as the single grid | faster; with W, at a rate independent of the mesh on isotropic cells |

[The FAS Cycle](fas-cycle.md) describes the cycles.
