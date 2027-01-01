# Implicit Residual Smoothing

IRS smooths the residual with a Laplacian operator before the update. This raises the stability
limit of the explicit scheme, which pays off on steady problems on stretched meshes.

## Smoothing equation

In each direction $d$ the smoothed residual $\mathcal{L}^\ast$ solves

$$
\mathcal{L}^\ast_i =
\frac{\mathcal{L}_i
  + \varepsilon\,\bigl(\mathcal{L}^\ast_{i-1} + \mathcal{L}^\ast_{i+1}\bigr)}
{1 + 2\varepsilon}
$$

with $\varepsilon$ = `irs-beta`, approximated by **two Jacobi iterations**.

## Effect on stability

The smoothing raises the stable VNN by about $(1 + 2\varepsilon)$ per direction. With
$\varepsilon = 0.5$ that is about 8 times the plain limit in 3-D. This estimate is behind the decks
of the suite that run IRS at VNN = 1. The limit of a given case is not computed; the admissibility
check below catches an overshoot.

## Admissible updates

Above the explicit limit a smoothed update can overshoot the temperatures imposed at the boundaries
and leave the property table. Every update, smoothed or not, is therefore checked after each stage:
the new temperature must be finite and lie in $[T_\text{min}, T_\text{max})$, the range of
`properties.dat`.

A cell that fails stops the run. The rank that finds it names the block, the cell, the temperature
and the table range, and ends with exit code 1; the launcher ends the other ranks. Nothing is
clamped or replaced. This is MOSE's rule.

The FAS cycles keep two guards of their own, because a forced coarse problem is not a physical time
evolution ([FAS cycles](multigrid/fas-cycle.md)).

## Input

```ini
[FUSS-Numerics]
irs-beta = 0.5
```

- `irs-beta > 0` switches IRS on at set-up; the default, 0, is no smoothing.
- During the run `irs-beta` keeps its set-up value: it is not one of the keys a reading of `input.ini`
  may change (see [Changes During a Run](../../../user/configure/runtime-changes.md)), and a changed
  value is listed in `OUTPUT/<prefix>runtime-ini-ignored.txt`, so IRS can be neither switched on nor off
  during a run.

---
