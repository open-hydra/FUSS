# The FAS Cycle

`cycle = v | w` turns the levels below the running one into a FAS multigrid (Full Approximation Scheme), for steady
runs in conservative variables. Each solver step becomes one cycle rooted at the running level, and the
[grid-sequencing](index.md#grid-sequencing) descent acts as the full multigrid (FMG) shell. The keys and the guards
are in [Multigrid and FAS](../../../../user/advanced/multigrid.md); the measurements in
[Multigrid Cycles (FAS)](../../../../vv/fas/index.md).

## One cycle

1. Smooth `pre-iter` iterations (default 2).
2. Restrict the state (the volume average of $h$) and the volume-integrated steady residuals
   $N = -R + \dot q V$ (the sum over the children).
3. Build the coarse forcing $F = \sum N_\text{fine} - N_\text{coarse}(w_0)$, and add it to every Runge–Kutta stage
   of the coarse level.
4. Recurse to the next level.
5. Prolongate the correction in $h$, with trilinear weights.
6. Smooth `post-iter` iterations (default 1).

The coarsest level of a cycle runs `coarse-iter` iterations (default 10). When the root of the descent is itself the
coarsest level, it smooths max(`pre-iter` + `post-iter`, 1) iterations per step instead.

**W convention.** `cycle = w` recurses twice at *every* level below the running one, the root included: with $L$
levels the coarsest is visited $2^{L-1}$ times per cycle. The textbook W recurses twice only below the root, so FUSS's
W runs its coarse sub-tree twice as often.

- On two levels, W is V with twice the coarse budget, bit for bit.
- On deep hierarchies the doubled sub-tree makes W stable at any depth without IRS, and insensitive to `coarse-iter`.
  The extra cost is small, because each coarser level has 4 to 8 times fewer cells.

## What the cycle guarantees

1. **`cycle = none` is the solver without FAS.** Every FAS key set under `cycle = none` leaves the run byte for byte
   as it is without them (CTest `MultigridNoneInert`).
2. **The cycles converge to the fine-grid solution.** The coarse forcing absorbs any inconsistency of the coarse
   operators, so the fixed point is the fine grid's. On a patch case with an exactly representable solution the cycle
   reaches it bit for bit (residual 0.0); on non-smooth 3-level plates the field equals the single-grid one to
   $2.2\times10^{-7}$ K (`MultigridSolution`, [Testing](../../../../development/testing.md)).

## Where the cycle needs help

**Deep V without IRS.** On four levels or more, V without IRS can stall: the residual oscillates at a large value and
the run reports halved updates. The explicit smoothing is too weak for the corrections that accumulate down a deep
hierarchy. This is a property of the method, not of a case, but it is possible, not certain: the four-level liner
converges with it. W, or IRS, makes the cycle stable at any depth.

**Anisotropic cells.** On cells of large aspect ratio the cycles cost more than the single grid. Coarsening merges
cells in every direction, and the smoother acts cell by cell; together they cannot carry the strong coupling across
the thin direction, so the coarse correction is poor whatever the cycle shape: V and W need the same iterations. Line
smoothing or semi-coarsening, which would fix it, is not available. On such meshes the residual also reaches a given
fall early, for a reason that has nothing to do with the solver: the time step of a thin cell is tiny, so the change
per iteration is small long before the field has converged.

**Material jumps inside a block** need nothing special. A face between two materials carries the series conductivity
of its two half cells ([Face Conductivity](../../spatial/face-conductivity.md)), and the local time step takes the
largest face conductivity in each direction ([The Time Step](../time-step.md#diffusive-stability-condition-vnn)).

**Chimera.** Cycles work across chimera (102) boundaries without restriction. The FAS transfers never read a receiver
cell: the restriction, forcing and correction sums cover interior cells only. The receivers are ghost cells, refreshed
by each level's own chimera fill, and the forcing absorbs the difference between coarse and fine donors. With IRS the
residual ghost at a 102 face is zero-gradient.

## Updates out of the table

The forcing and the corrections can push a cell's enthalpy out of the property table. FUSS halves such an update up
to 10 times, else drops it:

- a prolongated correction;
- a coarse smoothing update pushed out by the forcing.

The run reports each kind (`FAS: ...`). A few reports during a transient are harmless; a steady stream means that the
cycle is not converging.
