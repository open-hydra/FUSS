# The Log

FUSS prints the loading checks, a summary of the set-up, and one line per iteration (every `shell-diter` iterations). A failed check prints the reason and stops the run. A log of `test/steady-state/temperature_Plate`:

```
 =========================================================================================
 Loading
 =========================================================================================
   Properties                     OK
   Input file                     OK
   Initial conditions             OK
   Boundary conditions            OK
 =========================================================================================

 =========================================================================================
 Set-up
 =========================================================================================
 Domain
   Blocks                         1
   Cells                          2400
   Boundary faces                 5000
   Mesh type                      2-D, plane
   Time-step skew factor (max)    1.000000

 Boundary conditions
   Viscous wall                   200

 Input/Output
   Initial conditions file        INPUT/ic.tec
   Solution format                tecplot ascii
   Probes number                  0
 =========================================================================================

 =========================================================================================
 Physical model
 =========================================================================================
 Solid model
 Equation                         Fourier
 =========================================================================================

 =========================================================================================
 Numerical scheme
 =========================================================================================
 Space
   Diffusive face metric          stencil

 Time
   Scheme                         Third-order Runge-Kutta
   Integration variables          Conservative
   Implicit residual smoothing    Beta set to 0.500000E+00
 =========================================================================================

FUSS | Iter =        1 | Global iter =        1 | Energy  residual = 0.357298E+04
...
FUSS | Iter =     3051 | Global iter =     3051 | Energy  residual = 0.356132E-04

 =========================================================================================
 FUSS timing
 =========================================================================================
   Iterations                     3051
   Solver                          5.86503E+00 s
   Solver per iteration            1.92233E-03 s
   Elapsed                         5.91949E+00 s
 =========================================================================================
```

`Mesh type` is 1-D, 2-D plane, 2-D axisymmetric wedge of an angle, or 3-D; `Time-step skew factor (max)` is the largest factor of the explicit step over the cells (1.000000 unless 3-D cells are skewed in all three pairs of directions). `Boundary faces` counts every record of `bc.txt`, zero-flux faces included; `Viscous wall` counts the wall records (codes 301–305). Time-accurate runs print `Time` and `Delta t` instead of the residual, and multigrid runs prefix the line with the grid level.

---
