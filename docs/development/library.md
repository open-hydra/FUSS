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
| `Shared_Step_Begin(domain[, hook])` | counts the iteration, puts the coupler's `dtglobal` in every cell, then what an ordinary step does before its stages: the values of the ablating walls at $t_n + \Delta t$, the Darcy pressure of the step (on a new run's first step after a provisional pass, which calls `hook`, when given, at its stages), the state saved for the stages |
| `Shared_Step_Stage(domain, i_rk, hook)` | stage `i_rk` at the stage time $t_n + c_{i}\,\Delta t$: a coupled ablating wall (`307`) takes the exchange values of the stage, then ghost cells, fluxes, boundary fluxes (the surface energy balances), the pyrolysis stage, `hook(domain)`, the update |
| `Shared_Step_End(domain)` | the gas-mass closure of a type-2 step, the time $t_n + \Delta t$, then the residual monitor and the controls of an ordinary step |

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

The three calls take the same step as `Explicit_Step`, bit for bit: each stage runs `Explicit_Step`'s own stage routine,
so every model of the solid takes the same code. The tests `SharedStep` (the oscillating rod, in the primitive variables)
and `SharedStepFeatures` (pyrolysis of both gas closures, a restart, the ablating walls `306` and `307`) run each path in
its own process and compare the state after every step and every output file; `SharedStepRetry` adds a radiating wall
solved in the primitive variables with implicit residual smoothing. No test runs this path with chimera connections
(`102`) or with faces coupled to the fluid solver (`103`, `104`). They act on one
grid level, the one being computed, and take a step of physical time: `Shared_Step_Begin` stops a run that is neither
time-accurate nor under a time-accurate coupler.

A coupled ablating wall (`307`) reads its exchange values `env_now` = (p_w, rho_e u_e C_H, h_r, q_rad), in the face's
row of the ablating walls' table (`domain%bca(bc%aux)`), twice: the coupler writes all four before
`Shared_Step_Begin`, whose Darcy pressure solve opens the face at that p_w for the whole step, and the last three again
before each `Shared_Step_Stage`, whose surface energy balance uses them. After a stage the face's row holds that
stage's wall temperature (`Tw_prev`) and heat flux (`qw_last`); the gas mass flux leaving it (`bc%mdot_pg`, in the
record) is the step's under `gas-closure = type2`, and under `type1` the line integral of the stage is
`blk%mdot_pg` of the face's cell. `hook` is checked at compile time, as `my_hook`: a subroutine of one argument,
`type(FUSS_domain_type), intent(inout) :: domain` (`external_function_if`, module `FUSS_Hook_Interface_m`).

A coupler that iterates its exchange within a stage evaluates the stage more than once before the update:
`Shared_Step_Stage_Open(domain, i_rk, hook)` takes the stage's residual (the exchange values of the stage, ghost cells,
fluxes, boundary fluxes, the pyrolysis stage, `hook`) without the update, `Shared_Step_Stage_Retry(domain, i_rk, hook)`
evaluates the same stage again for the exchange values written since, from the state the stage started from (the
surface energy balances' start, their clamp counts, the energy budget), any number of times, and
`Shared_Step_Stage_Update(domain, i_rk)` takes the update from the last evaluation. `Open` + `Update` is
`Shared_Step_Stage`; after retries the stage is what `Open` alone makes of the last values, bit for bit (test
`SharedStepRetry`), under three conditions. `hook` runs at every evaluation: a hook whose effect outlasts the evaluation
(one that changes the state or its own records, not one that only adds to the residual) undoes it before each retry.
Every rank makes the same calls: each evaluation exchanges ghost cells between the ranks, so a convergence test made on a
rank's own values is reduced over the ranks before it decides a retry (a rank that retried alone would pair its
exchanges with the wrong ones of the other ranks). The calls come from serial code, outside any parallel region.

A call in a wrong order within a stage stops the run: `Shared_Step_Stage`, `Shared_Step_Stage_Open`, `Shared_Step_Begin`
or `Shared_Step_End` while a stage is open; `Shared_Step_Stage_Retry` or `_Update` of a stage that is not open; a stage
index outside 1 .. n_RK. The order of the steps and of the stages is the caller's and is not checked: a call before
`Shared_Step_Begin` or after `Shared_Step_End`, a stage skipped or taken twice, a second `Shared_Step_Begin` before
`Shared_Step_End`.
