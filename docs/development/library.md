# Using FUSS as a Library

The build also produces the static library `libFUSSL.a`. `src/app/main.f90` is the reference driver:

```fortran
use FUSS_Advanced_Types_m, only: FUSS_simulation_type
use FUSS_Config_Types_m,   only: obj_sim_param
use FUSS_Procedures_m,     only: FUSS_type

type(FUSS_type)            :: FUSS
type(FUSS_simulation_type) :: simulation

call FUSS%setup(simulation)
obj_sim_param%TODO = 1
do while (obj_sim_param%TODO <= 2)
  call FUSS%solve(simulation, my_hook)
  if (obj_sim_param%TODO <= 2) call FUSS%postprocess(simulation)
end do
call FUSS%postprocess(simulation)
```

`solve` advances one iteration and calls `my_hook(domain)` at every Runge–Kutta stage, after the boundary fluxes and inside the OpenMP parallel region, with the domain of the level being computed (`main.f90` passes an empty subroutine; hydra adds its coupling terms there). With MPI, `main.f90` also calls `mpi_init_env` and `mpi_finalize_env` (module `FUSS_Mod_MPI`). Linking is described in [Installation](../getting-started/installation.md#library-linking-advanced).

## A step stage by stage

A coupler that advances another solver with a partitioned Runge-Kutta scheme, such as hydra coupling FUSS to a gas,
takes FUSS's time-accurate step in three parts, from `FUSS_Mod_Explicit`
(`src/lib/numerics/time/explicit/Mod_Explicit.f90`). Before each stage it can set the coupled boundaries from the
stage's state of both solvers.

| Call | What it does |
|---|---|
| `Shared_Step_Begin(domain)` | counts the iteration, puts the coupler's `dtglobal` in every cell, saves the state for the stages |
| `Shared_Step_Stage(domain, i_rk, hook)` | stage `i_rk` at the stage time $t_n + c_{i}\,\Delta t$: ghost cells, fluxes, boundary fluxes, `hook(domain)`, the update |
| `Shared_Step_End(domain)` | the time $t_n + \Delta t$, then the residual monitor and the controls of an ordinary step |

```fortran
! the coupler has set dtglobal on the level being computed
call Shared_Step_Begin(domain)
do i_rk = 1, obj_time_scheme%n_RK
  ! set the coupled boundaries from stage i_rk of both solvers
  call Shared_Step_Stage(domain, i_rk, my_hook)
  ! the other solver's stage i_rk
end do
call Shared_Step_End(domain)
```

The three calls take the same step as `Explicit_Step`, bit for bit: the test `SharedStep` checks it on the
oscillating rod. They act on one grid level, the one being computed. The step is that of a conducting solid: with
pyrolysis or an ablating wall (`306`, `307`) `Shared_Step_Begin` stops the run with a message, and the coupler takes
`solve`'s step instead. `hook` is checked at compile time, as `my_hook`: a subroutine of one argument,
`type(FUSS_domain_type), intent(inout) :: domain` (`external_function_if`, module `FUSS_Hook_Interface_m`).
