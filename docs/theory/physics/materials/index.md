# Material Properties

FUSS models heat conduction in solid media.  Every cell carries a **material index** that selects the thermophysical properties required by the heat equation: density $\rho$, specific heat capacity $c_p$, and thermal conductivity $k$.  All three can vary with temperature; they are read from a table, one per material, and interpolated linearly in temperature.

---

## Thermophysical Properties

The three properties that appear in the heat equation are:

| Property | Symbol | Unit | Role |
|----------|--------|------|------|
| Thermal conductivity | $k(T)$ | W/(m·K) | Controls the rate of spatial heat diffusion |
| Density | $\rho(T)$ | kg/m³ | Inertia of the thermal response |
| Specific heat capacity | $c_p(T)$ | J/(kg·K) | Energy stored per unit mass per degree |

Together they define the **local thermal diffusivity**

$$
\alpha(T) = \frac{k(T)}{\rho(T)\,c_p(T)} \quad \text{[m²/s]}
$$

The time step of each cell uses $\alpha$ at the cell temperature; time-accurate runs advance all cells with the smallest of these steps (see [The Time Step](../../numerics/time/time-step.md#diffusive-stability-condition-vnn)).

---

## Property Interpolation

The routines `co_Kappa`, `co_Rho`, `co_Cp` and `co_H` interpolate linearly between the two rows that bracket the temperature:

$$
k(T) = k(\lfloor T \rfloor)
       + \bigl(T - \lfloor T \rfloor\bigr)\,
         \bigl[k(\lfloor T \rfloor + 1) - k(\lfloor T \rfloor)\bigr]
$$

and analogously for $\rho$, $c_p$ and $h$.  The rows are addressed directly by the integer part of $T$, so a lookup costs $O(1)$.  The inverse, $T(h)$ in `co_T`, finds the first row above $h$ and interpolates linearly in that interval; below the first row or above the last it extrapolates the end interval.  The row is found by bisection, $O(\log n)$ in the number of rows, when the material's Energy column does not decrease anywhere (always, for a physical table), and by a scan from $T_\text{min}$ otherwise; on a non-decreasing column the two find the same row.

Where the properties are evaluated:

| Property | Used for | Temperature |
|---|---|---|
| $k$ | interior faces | mean of the two cell temperatures; between two materials the series conductivity of the two half cells |
| $k$ | block-connection, chimera and wall faces | temperature of each cell |
| $\rho\,c_p$ | `prim` update | cell temperature |
| $\alpha = k/(\rho\,c_p)$ | time step | cell temperature |
| $h$, $T(h)$ | `cons` update, chimera ghost cells, multigrid restriction | cell temperature |

!!! warning "Temperature range"

    A lookup reads the rows $\lfloor T \rfloor$ and $\lfloor T \rfloor + 1$, so it is valid for $T_\text{min} \le T < T_\text{max}$.  After every Runge–Kutta stage each cell is checked, with or without IRS: a temperature outside this range, or not finite, stops the run with an error naming the cell and exit code 1 (see [Admissible updates](../../numerics/time/residual-smoothing.md#admissible-updates)).  Temperatures are not clamped.  The table must therefore cover every temperature the solution can reach, prescribed wall temperatures included.

---

## Energy Column and the Enthalpy Inversion

The **Energy** column is the volumetric enthalpy

$$
h(T) = \int^{T} \rho(T')\,c_p(T')\,\mathrm{d}T',
$$

up to an additive constant, which plays no role.  With `integration-variables = cons` (the default) every Runge–Kutta stage advances $h$ and recovers $T$ by inverting the table; with `prim` the stage advances $T$ dividing by $\mathrm{d}h/\mathrm{d}T = \rho\,c_p$, the same equation (see [The Heat Equation](../governing-equations.md#state-vector)).  When it loads the table FUSS compares each increment $h(T+1) - h(T)$ with the mean of $\rho\,c_p$ at $T$ and $T+1$ and warns if they differ by more than 1 % anywhere: a column holding $\rho\,c_p\,T$ for a temperature-dependent material would give the conservative path the heat capacity $\rho\,c_p + T\,\mathrm{d}(\rho\,c_p)/\mathrm{d}T$.  For constant properties the column reduces to $h(T) = \rho\,c_p\,T$, as in the single-material test cases, whose first row reads

$$
h = 7850\;\text{kg/m}^3 \times 460\;\text{J/(kg·K)} \times 1\;\text{K} = 3\,611\,000\;\text{J/m}^3
$$

For **variable properties** each row must accumulate the product $\rho(T)\,c_p(T)$ up to that temperature, integrating the actual variation.

---

## Pyrolysis Materials

With `[FUSS-Pyrolysis]` the properties of a decomposing material come from four other tables in `INPUT/`; `properties.dat` and `phase.txt` are still read: the material names and their order, and the temperature range of `properties.dat`, which still bounds every cell (an initial or updated temperature outside $[T_\text{min}, T_\text{max})$ of `properties.dat` stops the run, see [Temperature range](#property-interpolation)). The pyrolysis path takes no property value from it. The file formats are given in [Input File](../../../user/input.md#material-files); the model that uses them in [Pyrolysis](../../pyrolysis.md).

| File | Content | Used for |
|------|---------|----------|
| `<prefix>pyrolysis.dat` | per material: phases (`nSolidPhases`, `rhoI[i]`, `epsI[i]`, `nPyroReac[i]`), gas fractions `eps_g_v`, `eps_g_c`, per reaction `F A E m n T h`; type 2: permeability tensors `K_v`, `K_c` (and `B_v`, `B_c`) | densities $\rho_v$, $\rho_c$, $\rho_s(\chi)$, the kinetics, $\varepsilon_{pg}(\tau)$, $\mathbf K(\tau)$ |
| `<prefix>virgin.dat` | per material, rows 1 K apart: `T cp h ki kj kk emissivity absorptivity` | the virgin share of $E$, $c_{p,s}$, $k_s$ and the surface optics |
| `<prefix>char.dat` | the same layout and the same $T$ rows | the char share |
| `<prefix>gas.dat` | per material and pressure level, rows 1 K apart: `T p M h mu` | $W$, $h_g$, $\mu$ of the pyrolysis gas |

- The solid tables give the **specific** enthalpy $h$ [J/kg] (`properties.dat` gives the volumetric one). The virgin, char and gas enthalpies must share one datum: the heat of decomposition is the difference of their values, and `h[i][j]` of `pyrolysis.dat` is ignored (see [Stored Energy](../../pyrolysis.md#stored-energy)).
- The solid tables of a material must cover the same temperatures. The gas zones of a material share one $T$ range and have strictly increasing pressures $p_1 < \dots < p_{N_p}$; a pressure outside $[p_1, p_{N_p}]$ stops the run, so a table with one level holds at that pressure only.
- Every lookup is linear between the 1 K rows, as `co_Kappa` is; the gas table is also linear in $p$ between its two bracketing levels.
- The admissible temperatures of a cell are the intersection of the solid and gas ranges, one row in from each end, and of the range $[T_\text{min}, T_\text{max})$ of `properties.dat`. A temperature or gas state outside them stops the run; nothing is clamped.
- `ki`, `kj`, `kk` must be equal: the conductivity is a scalar.

---

## References

1. F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine, *Fundamentals of Heat and Mass Transfer*, 7th ed., Wiley, 2011.
2. H. S. Carslaw, J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed., Oxford University Press, 1959.
3. C. J. Greenshields, H. G. Weller, *Notes on Computational Fluid Dynamics: General Principles*, CFD Direct Ltd., 2022.
