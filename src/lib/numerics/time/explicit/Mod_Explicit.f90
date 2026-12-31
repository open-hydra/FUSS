module FUSS_Mod_Explicit
  use FUSS_Mod_MPI, only: fuss_abort_check
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Explicit_Step, Evaluate_Residual
  public :: Shared_Step_Begin, Shared_Step_Stage, Shared_Step_End
  public :: Shared_Step_Stage_Open, Shared_Step_Stage_Retry, Shared_Step_Stage_Update

  !> Stage times t_n + c dt of euler, RK2 (Heun) and SSP RK3
  real(R8), parameter :: c_stage(3,3) = reshape([0d0, 0d0, 0d0, 0d0, 1d0, 0d0, 0d0, 1d0, 0.5d0], [3,3], order=[2,1])

  !> The time at the start of the step a coupler drives stage by stage (Shared_Step_*)
  real(R8) :: shared_t0 = 0._R8

  !> A stage a coupler evaluates more than once before its update (Shared_Step_Stage_Open, _Retry, _Update): the stage
  !> that is open (0: none), and what its residual reads and changes besides R and the cells' stage
  !> fields, kept by Stage_Keep before the first evaluation and put back by Stage_Restore before every retry
  type :: stage_keep_blk_t
    real(R8), allocatable :: mdot_pg(:,:,:)          ! type 1: the line integrals of the stage before (the SEB reads them)
  end type stage_keep_blk_t
  integer :: open_stage = 0
  real(R8), allocatable :: keep_bc(:,:)                ! (3, nbound): Tw_prev, beta, Bpg_lag of the rank's 306/307 records
  integer,  allocatable :: keep_clamp(:,:)             ! (4, nbound): their B' table clamp counts
  type(stage_keep_blk_t), allocatable :: keep_blk(:)
  real(R8) :: keep_capped = 0._R8                      ! wall_newton_capped (304/305 Newton solves at their cap)

contains

  subroutine Explicit_Step ( domain, External_Function, inner )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Global_m
    use FUSS_Mod_dt,         only: Set_Global_dt, Compute_dt
    use FUSS_Mod_Timers, only: timer_iter_begin, timer_iter_end
    use FUSS_Hook_Interface_m, only: external_function_if
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    procedure(external_function_if) :: External_Function
    logical, intent(in), optional :: inner
    ! Local
    logical  :: inner_
    integer  :: i_rk, level
    real(R8) :: t_n, t_np1
    logical  :: advance

    inner_ = .false.
    if (present(inner)) inner_ = inner

    call timer_iter_begin()

    level = obj_multigrid%MG_level
    if (.not. inner_) obj_multigrid%change_MG = .false.
    domain(level) % iter = domain(level) % iter + 1
    if (.not. inner_) then
      obj_sim_param%iter_from_call = obj_sim_param%iter_from_call + 1
      obj_sim_param%iter_general   = obj_sim_param%iter_general + 1
    endif

    ! --- Time step, on the geometry this step starts from. The clock: domain%time runs at the
    ! stage's time inside the RK loop (the 301/302 time tables, Ghost_Wall) and is t^(n+1) after it;
    ! the step's own readers below (mesh motion, env tables, the Darcy log) take t_n / t_np1 explicitly.
    t_n = domain(level) % time
    advance = obj_sim_param%HYDRA_time_accurate .or. obj_time_scheme%time_accurate
    if (obj_sim_param%HYDRA_time_accurate) then
      call Set_Global_dt ( domain(level) )
    else
      domain(level) % dtglobal = 1d5
      call Compute_dt ( domain(level), obj_time_scheme%vnn, obj_time_scheme%rampa_vnn_iter )  ! Compute local and minimum time step
      if ( obj_time_scheme%time_accurate ) call Set_Global_dt ( domain(level) )  ! Time-accurate: global minimum time step
    endif
    t_np1 = t_n
    if ( advance ) t_np1 = t_n + domain(level) % dtglobal

    ! --- The step's operations, shared with the step a coupler drives stage by stage (Shared_Step_*): Step_Open
    ! (serial: the mesh moved over the step, the env values at t^(n+1)), then in the parallel region Step_Prepare (the
    ! Darcy history, the remap, the start-of-step state, a new run's provisional type-2 pass, the pressure of the step),
    ! Step_Stage at each stage and Step_Close (the gas-mass closure of a type-2 step)
    call Step_Open ( domain, level, t_n, t_np1 )

    !$omp parallel

    call Step_Prepare ( domain, level, t_n, t_np1, advance, External_Function )

    rk: do i_rk = 1, obj_time_scheme%n_RK
      call Step_Stage ( domain, level, i_rk, t_n, advance, External_Function )
    enddo rk

    call Step_Close ( domain, level )
    !$omp end parallel
    ! a fatal error that a worker thread recorded in the region
    call fuss_abort_check ()
    if (advance) domain(level) % time = t_n + domain(level) % dtglobal

    if (inner_) then
      call timer_iter_end()
      return
    endif

    call End_Of_Step ( domain, level, advance )

  end subroutine Explicit_Step


  !> After the update of a step of level `level`: the residual monitor, the decision to go on, write or stop (TODO),
  !> and the wall-clock report. advance: the step is one of physical time
  subroutine End_Of_Step ( domain, level, advance )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Global_m
    use FUSS_Mod_Diagnostic, only: Compute_Residual
    use FUSS_Mod_Pyrolysis,  only: Pyrolysis_Residual
    use FUSS_Mod_Darcy,      only: Darcy_Residual
    use FUSS_Mod_MPI, only: is_local_block, mpi_reduce_sum_r8_array, &
                           mpi_is_root, mpi_bcast_logical, mpi_bcast_integer
    use FUSS_Mod_Timers, only: timer_iter_end, timer_report, timer_sync_begin, timer_sync_end
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer, intent(in) :: level
    logical, intent(in) :: advance
    ! Local
    logical  :: endsim, iosim, endmg, converged
    integer  :: b
    real(R8) :: average
    real(R8), allocatable :: res_block(:)   ! residual sum over the cells of each block

    ! Save residuals
    if ( (obj_sim_param%iter_from_call == 1) .or. (mod (domain(level) % iter, obj_io%res_diter) == 0) ) then
      ! Sums in a fixed order, the same for any number of threads and ranks: over the cells of each block
      ! (Compute_Residual), then over the blocks in turn on the root; each entry of res_block comes from the one rank
      ! that holds the block, so its sum over the ranks is exact
      obj_sim_param%residuotot = 0.d0
      allocate ( res_block(domain(level)%nb) )
      res_block = 0.d0
      do b = 1, domain(level) % nb
        if (.not. is_local_block(b)) cycle
        call Compute_Residual ( new=domain(level)%blk(b)%T, &
                                old=domain(level)%blk(b)%TO, &
                                dt=domain(level)%blk(b)%dtlocal, &
                                n=domain(level)%blk(b)%dim, &
                                average=average, &
                                total=res_block(b) )
      enddo
      ! With pyrolysis the reaction state is part of the residual:
      ! a constant temperature with reactions still advancing is not converged.
      ! Added per block into res_block, before the reduce: each entry
      ! still comes from the one rank that holds the block.
      if ( obj_pyrolysis%enabled ) call Pyrolysis_Residual ( domain(level), res_block )
      ! ... and so is the gas pressure under type 2: a stationary
      ! temperature with p still relaxing (the quasi-steady Picard steps of
      ! gates 4.2/4.3) is not converged either.
      if ( obj_darcy%enabled ) call Darcy_Residual ( domain(level), res_block )
      call timer_sync_begin()
      call mpi_reduce_sum_r8_array(res_block, domain(level)%nb)
      call timer_sync_end()
      if (mpi_is_root) then
        do b = 1, domain(level) % nb
          obj_sim_param%residuotot = obj_sim_param%residuotot + res_block(b)
        enddo
        obj_sim_param%residuotot = sqrt ( obj_sim_param%residuotot ) ! L2 norm time derivative
      endif
      deallocate ( res_block )
      ! The unit of res-threshold: the residual of the first iteration of the run (of the grid level), or that of the
      ! uninterrupted run, read with the restart solution (Wrap_Setup)
      if ( obj_sim_param%iter_from_call == 1 ) then
        if ( mpi_is_root .and. .not. obj_sim_param%res_restored ) obj_sim_param%res_reference = obj_sim_param%residuotot
        obj_sim_param%res_restored = .false.
      endif
    endif
    
    ! Determine simulation control flags on root, then broadcast to all ranks. Only one of endsim
    ! (finest level) and endmg (coarse levels) is evaluated below; both are initialised at the top of
    ! the root block (uninitialised, they renumbered the output files run to run and could end a
    ! multigrid run early: upstream 83562b5). Non-root ranks never read them.
    if (mpi_is_root) then
      endsim = .false.
      endmg  = .false.
      ! res-threshold is a convergence test of steady runs, as in MOSE: the change per iteration does not end a
      ! time-accurate run, which goes on to time-threshold or iter-threshold. A steady run ends when its residual has
      ! fallen by res-threshold from the first iteration (of the grid level)
      converged = ( .not. advance ) .and. &
                  ( obj_sim_param%residuotot <= obj_sim_param%res_threshold * obj_sim_param%res_reference )
      if (level == 1) then
        endsim = ( obj_sim_param%iter_from_call >= domain(1) % itermax ) &
            .or. converged &
            .or. ( domain(1) % time >= obj_sim_param%time_threshold )
      else
        endmg = ( obj_sim_param%iter_from_call >= domain(level) % itermax ) &
            .or. converged &
            .or. ( domain(level) % time >= obj_sim_param%time_threshold )
      endif

      iosim  = ( mod (domain(level) % iter, obj_io%sol_diter) == 0) &
            .or. ( domain(level) % time >= obj_sim_param%time_from_call + obj_io%sol_dtime )

      if ( endsim ) then
        obj_sim_param%TODO = 3
        ! Under FAS cycles the end of the budget of level 1 alone (level1-iter) is acted on at the end of the cycle that
        ! reaches it (FAS_Solve turns 4 into 3): a solution written inside a cycle, before its coarse correction, is not
        ! where a restart goes on, which starts a new cycle. The end by res-threshold or time-threshold stays immediate
        if ( level == 1 .and. trim(obj_multigrid%cycle) /= 'none' .and. .not. converged .and. &
             .not. ( domain(1) % time >= obj_sim_param%time_threshold ) ) obj_sim_param%TODO = 4
      elseif ( iosim .or. endmg ) then
        obj_sim_param%TODO = 2
        if (endmg .and. obj_multigrid%MGL > 1) then
          obj_multigrid%change_MG = .true.
        endif
      else
        obj_sim_param%TODO = 1
      endif
    end if

    ! Broadcast simulation control from root to all ranks
    call timer_sync_begin()
    call mpi_bcast_integer(obj_sim_param%TODO)
    call mpi_bcast_logical(obj_multigrid%change_MG)
    call timer_sync_end()

    ! Wall-clock report (collective: every rank runs the same iteration counter)
    call timer_iter_end()
    if ( obj_io%timer_diter > 0 ) then
      if ( mod (domain(level) % iter, obj_io%timer_diter) == 0 ) &
        call timer_report ( level, domain(level) % iter )
    endif

  end subroutine End_Of_Step


  ! ---------------------------------------------------------------------------------------------------------------------
  !  The operations of a step, in the order Explicit_Step takes them; the step a coupler drives stage by stage
  !  (Shared_Step_*) calls the same four. Step_Open is serial (the mesh kernels and the env update run outside any parallel
  !  region); the other three are called inside one, by every thread (orphaned omp do/single only, no initialised local).
  ! ---------------------------------------------------------------------------------------------------------------------

  !> Before the stages, serial: the mesh moved over the step, the env values of the ablating walls at t^(n+1)
  subroutine Step_Open ( domain, level, t_n, t_np1 )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_Metrics,    only: Update_Mesh
    use FUSS_Mod_Recession,  only: Ablation_Update_Env
    use FUSS_Mod_Darcy,      only: Darcy_Stage_Wall_Pressures
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer,  intent(in) :: level
    real(R8), intent(in) :: t_n, t_np1

    ! --- Move the mesh over this step.
    !
    ! This must come AFTER dt is known: the motion law is evaluated at t+dt, and
    ! on the very first step dtglobal is not yet set to anything meaningful.
    ! Placing the update before Compute_dt (as first written) fed the law an
    ! uninitialised step size and the mesh jumped to an arbitrary position.
    !
    ! dt is therefore taken from the geometry at the START of the step, a
    ! first-order lag in the stability limit. It costs accuracy, never
    ! conservation: the swept volumes come from the actual old and new node
    ! positions, not from dt, so the discrete GCL holds regardless.
    !
    ! Outside the OpenMP region below -- the geometry kernels open their own.
    call Update_Mesh ( domain(level), t_n, domain(level)%dtglobal )

    ! Ablating walls: the env values at t^(n+1), before the type-2
    ! pressure solve reads the faces' p_w. Serial, outside the parallel region.
    call Ablation_Update_Env ( domain(level), t_np1 )
    ! time-scheme = tr-bdf2: the open faces' wall values at t^n, t^n + gamma dt, t^(n+1)
    ! (dt = t^(n+1) - t^n: zero in a run that does not advance the clock, whose walls then stay at t^n)
    if ( obj_darcy%trbdf2 ) call Darcy_Stage_Wall_Pressures ( domain(level), t_n, t_np1 - t_n )

  end subroutine Step_Open


  !> Before the stages, in the parallel region: the Darcy history, the remap onto the moved mesh, the start-of-step
  !> state, a new run's provisional type-2 pass (External_Function at each of its stages), the pressure of the step
  subroutine Step_Prepare ( domain, level, t_n, t_np1, advance, External_Function )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_ALE_Remap,  only: Remap_State_ALE, Remap_Pyrolysis_ALE
    use FUSS_Lib_Ghost,      only: Fill_Ghost_Cell, Fill_Ghost_chi
    use FUSS_Mod_Pyrolysis,  only: Pyrolysis_Stage, Pyrolysis_Budget_Rewind
    use FUSS_Mod_Darcy,      only: Solve_Pressure, Darcy_First_Step_Pending, &
                                   Darcy_First_Step_History, Darcy_Restore_State
    use FUSS_Mod_Fluxes,     only: Fluxes
    use FUSS_Mod_BC_Fluxes,  only: BC_Fluxes
    use FUSS_Mod_Newstate,   only: RK_Newstate
    use FUSS_Hook_Interface_m, only: external_function_if
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer,  intent(in) :: level
    real(R8), intent(in) :: t_n, t_np1
    logical,  intent(in) :: advance
    procedure(external_function_if) :: External_Function
    ! Local
    integer :: i_rk

    ! T^(n-1) of the Darcy closure, shifted BEFORE the remap: the remap moves
    ! the histories onto the new mesh, so they
    ! must already hold this step's values. On a static mesh nothing between
    ! here and Copy_State, where the shift used to be, touches TO or T_prev.
    if ( obj_darcy%enabled ) call Darcy_Shift_History ( domain(level) )

    ! Conservative remap onto the moved mesh -- ONCE per step, before the RK
    ! stages. Ghost temperatures must be current for the upwind lookup at block
    ! interfaces, hence the fill (at t_n: the clock has not moved yet). Both are
    ! no-ops when the mesh is static.
    if ( obj_mesh_motion%enabled ) then
      if ( obj_pyrolysis%enabled ) then
        ! the pyrolysis state (law = nodeshift): energy,
        ! sub-phase masses and the type-2 gas state; the ghosts across the faces two blocks share are its own fill
        call Remap_Pyrolysis_ALE ( domain(level) )
      else
        call Fill_Ghost_Cell ( domain(level) )
        call Remap_State_ALE ( domain(level) )
      endif
    endif

    call Copy_State ( domain(level) )

    ! Darcy pressure of this step: solved ONCE from the
    ! start-of-step state, before the RK loop; every stage then reads
    ! p^(n+1) as frozen data (PATO solves its mass model once per step and
    ! feeds the energy model explicitly). A new run's first step is run
    ! twice: its mid-step extrapolations (production rate, storage
    ! coefficient) have no history on the first pass; the second pass takes
    ! it from the first pass's end state. The stage loop below is the original
    ! pyrolysis text, untouched; the first pass repeats it here, clock included.
    if ( obj_darcy%enabled ) then
      if ( Darcy_First_Step_Pending() ) then
        call Solve_Pressure ( domain(level), t_np1 )
        do i_rk = 1, obj_time_scheme%n_RK
          if (advance) then
            !$omp single
            domain(level) % time = t_n + c_stage(obj_time_scheme%n_RK, i_rk) * domain(level) % dtglobal   ! BC time tables
            !$omp end single
          endif
          call Fill_Ghost_Cell ( domain(level) )
          call Fill_Ghost_chi ( domain(level) )
          call Fluxes ( domain(level) )
          call BC_Fluxes ( domain(level) )
          call Pyrolysis_Stage ( domain(level), i_rk )
          call External_Function ( domain(level) )
          call RK_Newstate ( domain(level), i_rk )
        enddo
        call Darcy_First_Step_History ( domain(level) )
        call Darcy_Restore_State ( domain(level) )
        call Pyrolysis_Budget_Rewind ()
      endif
      call Solve_Pressure ( domain(level), t_np1 )
    endif

  end subroutine Step_Prepare


  !> Stage i_rk, in the parallel region: its residual (Step_Stage_Residual), then the update
  subroutine Step_Stage ( domain, level, i_rk, t_n, advance, External_Function )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_Newstate,   only: RK_Newstate
    use FUSS_Hook_Interface_m, only: external_function_if
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer,  intent(in) :: level, i_rk
    real(R8), intent(in) :: t_n
    logical,  intent(in) :: advance
    procedure(external_function_if) :: External_Function

      call Step_Stage_Residual ( domain, level, i_rk, t_n, advance, External_Function )

      call RK_Newstate ( domain(level), i_rk )             ! State update

  end subroutine Step_Stage


  !> The residual of stage i_rk, in the parallel region: the stage time, ghost cells, fluxes, boundary fluxes (the
  !> surface energy balance of 306/307), the pyrolysis stage, the hook, the FAS forcing of a coarse level
  subroutine Step_Stage_Residual ( domain, level, i_rk, t_n, advance, External_Function )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Lib_Ghost,      only: Fill_Ghost_Cell, Fill_Ghost_chi
    use FUSS_Mod_Pyrolysis,  only: Pyrolysis_Stage
    use FUSS_Mod_Fluxes,     only: Fluxes
    use FUSS_Mod_BC_Fluxes,  only: BC_Fluxes
    use FUSS_Hook_Interface_m, only: external_function_if
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer,  intent(in) :: level, i_rk
    real(R8), intent(in) :: t_n
    logical,  intent(in) :: advance
    procedure(external_function_if) :: External_Function

      if (advance) then
        !$omp single
        domain(level) % time = t_n + c_stage(obj_time_scheme%n_RK, i_rk) * domain(level) % dtglobal   ! BC time tables
        !$omp end single
      endif
      call Fill_Ghost_Cell ( domain(level) )               ! Fill ghost cells (301/302 time tables at the stage's time)
      if ( obj_pyrolysis%enabled ) call Fill_Ghost_chi ( domain(level) )   ! mirror chi at wall faces
      call Fluxes ( domain(level) )                        ! Diffusive fluxes 
      call BC_Fluxes ( domain(level) )                     ! Boundary fluxes
      if ( obj_pyrolysis%enabled ) call Pyrolysis_Stage ( domain(level), i_rk )   ! kinetics, gas outflow, advection flux, budget

      call External_Function ( domain(level) )             ! External function (e.g. source terms)

      if (domain(level) % fas_forcing) call Add_FAS_Forcing ( domain(level) )   ! FAS coarse level

  end subroutine Step_Stage_Residual


  !> After the stages, in the parallel region: the gas-mass closure of a type-2 step
  subroutine Step_Close ( domain, level )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_Darcy,      only: Darcy_Mass_Correction
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer, intent(in) :: level

    ! Gas-mass closure of the type-2 step: the realised minus the
    ! predicted production goes into the stored gas, T re-inverted at constant E
    if ( obj_darcy%enabled ) call Darcy_Mass_Correction ( domain(level) )

  end subroutine Step_Close



  ! ---------------------------------------------------------------------------------------------------------------------
  !  A step of physical time that a coupler drives stage by stage, interleaving the stages of another solver: the step of
  !  Explicit_Step (Step_Open, Step_Prepare, Step_Stage at each stage, Step_Close), one call each, so that before each
  !  stage the coupler can set the coupled boundaries from the stage's state of both solvers (a partitioned Runge-Kutta
  !  scheme). The coupler has set dtglobal and, on a coupled ablating wall (307), env_now: before Begin (its p_w opens the
  !  face in the pressure solve of the step) and before each Stage (the coefficient, h_r and q_rad of the stage). One grid
  !  level. Begin, then Stage for i_rk = 1 .. n_RK, then End.
  ! ---------------------------------------------------------------------------------------------------------------------

  !> The start of the step: the iteration counted, the coupler's dtglobal in every cell, then the operations of
  !> Explicit_Step before its stages (Step_Open, Step_Prepare). External_Function, optional: the hook of a new type-2
  !> run's provisional pass (no hook without it)
  subroutine Shared_Step_Begin ( domain, External_Function )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_dt,     only: Set_Global_dt
    use FUSS_Mod_Timers, only: timer_iter_begin
    use FUSS_Mod_MPI,    only: mpi_stop_all
    use FUSS_Hook_Interface_m, only: external_function_if
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    procedure(external_function_if), optional :: External_Function
    integer  :: level
    real(R8) :: t_np1

    if ( open_stage /= 0 ) call mpi_stop_all('Shared_Step_Begin: a stage is open: Shared_Step_Stage_Update closes '// &
                                             'it before the next step')
    ! A step of physical time: its stages run at t0 + c dt and its clock advances, which Explicit_Step does only for a
    ! time-accurate run (its local time steps of a steady run are not a coupler's step)
    if ( .not. ( obj_sim_param%HYDRA_time_accurate .or. obj_time_scheme%time_accurate ) ) &
      call mpi_stop_all('the stage-by-stage coupled step (Shared_Step) is a step of physical time: [FUSS-Numerics] '// &
                        'time-accurate = true, or a time-accurate coupler')

    call timer_iter_begin()

    level = obj_multigrid%MG_level
    obj_multigrid%change_MG = .false.
    domain(level) % iter = domain(level) % iter + 1
    obj_sim_param%iter_from_call = obj_sim_param%iter_from_call + 1
    obj_sim_param%iter_general   = obj_sim_param%iter_general + 1

    shared_t0 = domain(level) % time
    call Set_Global_dt ( domain(level) )
    t_np1 = shared_t0 + domain(level) % dtglobal

    call Step_Open ( domain, level, shared_t0, t_np1 )

    !$omp parallel
    if ( present(External_Function) ) then
      call Step_Prepare ( domain, level, shared_t0, t_np1, .true., External_Function )
    else
      call Step_Prepare ( domain, level, shared_t0, t_np1, .true., No_Hook )
    endif
    !$omp end parallel
    ! a fatal error that a worker thread recorded in the region (the pressure solve)
    call fuss_abort_check ()

  end subroutine Shared_Step_Begin


  !> Stage i_rk of the step: a coupled ablating wall (307) takes the exchange values of the stage (Ablation_Stage_Env),
  !> then the stage of Explicit_Step at the stage time (Step_Stage)
  subroutine Shared_Step_Stage ( domain, i_rk, External_Function )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_Recession, only: Ablation_Stage_Env
    use FUSS_Mod_MPI,       only: mpi_stop_all
    use FUSS_Hook_Interface_m, only: external_function_if
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer, intent(in) :: i_rk
    procedure(external_function_if) :: External_Function
    integer :: level

    call Check_Stage_Index ( 'Shared_Step_Stage', i_rk )
    if ( open_stage /= 0 ) call mpi_stop_all('Shared_Step_Stage: a stage is open: Shared_Step_Stage_Update closes '// &
                                             'it before the next stage')
    level = obj_multigrid%MG_level
    call Ablation_Stage_Env ( domain(level) )

    !$omp parallel
    call Step_Stage ( domain, level, i_rk, shared_t0, .true., External_Function )
    !$omp end parallel
    ! a fatal error that a worker thread recorded in the region
    call fuss_abort_check ()

  end subroutine Shared_Step_Stage


  !> Stage i_rk of the step, its residual only: the state the residual reads and changes besides R and
  !> the cells' stage fields is kept (Stage_Keep), the coupled ablating walls (307) take the exchange values of the stage
  !> (Ablation_Stage_Env), then Step_Stage's residual at the stage time (Step_Stage_Residual), not the update. Then
  !> Shared_Step_Stage_Retry 0 .. K times, and Shared_Step_Stage_Update; Open + Update is Shared_Step_Stage.
  subroutine Shared_Step_Stage_Open ( domain, i_rk, External_Function )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_Recession, only: Ablation_Stage_Env
    use FUSS_Mod_MPI,       only: mpi_stop_all
    use FUSS_Hook_Interface_m, only: external_function_if
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer, intent(in) :: i_rk
    procedure(external_function_if) :: External_Function
    integer :: level

    call Check_Stage_Index ( 'Shared_Step_Stage_Open', i_rk )
    if ( open_stage /= 0 ) call mpi_stop_all('Shared_Step_Stage_Open: a stage is open: Shared_Step_Stage_Update closes '// &
                                             'it before the next stage opens')
    level = obj_multigrid%MG_level
    call Stage_Keep ( domain(level) )
    open_stage = i_rk
    call Ablation_Stage_Env ( domain(level) )

    !$omp parallel
    call Step_Stage_Residual ( domain, level, i_rk, shared_t0, .true., External_Function )
    !$omp end parallel
    ! a fatal error that a worker thread recorded in the region
    call fuss_abort_check ()

  end subroutine Shared_Step_Stage_Open


  !> The open stage i_rk evaluated again for the exchange values the coupler has written since (env_now of the 307
  !> faces): the kept state put back (Stage_Restore), then as Shared_Step_Stage_Open. The stage then is what
  !> Shared_Step_Stage_Open would have made of these values. The hook runs at every evaluation: a hook with an effect
  !> must undo it before a retry (hydra's has none).
  subroutine Shared_Step_Stage_Retry ( domain, i_rk, External_Function )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_Recession, only: Ablation_Stage_Env
    use FUSS_Mod_MPI,       only: mpi_stop_all
    use FUSS_Hook_Interface_m, only: external_function_if
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer, intent(in) :: i_rk
    procedure(external_function_if) :: External_Function
    integer :: level

    call Check_Stage_Index ( 'Shared_Step_Stage_Retry', i_rk )
    if ( open_stage /= i_rk ) call mpi_stop_all('Shared_Step_Stage_Retry: this stage is not open: '// &
                                                'Shared_Step_Stage_Open first, then Retry, then Shared_Step_Stage_Update')
    level = obj_multigrid%MG_level
    call Stage_Restore ( domain(level) )
    call Ablation_Stage_Env ( domain(level) )

    !$omp parallel
    call Step_Stage_Residual ( domain, level, i_rk, shared_t0, .true., External_Function )
    !$omp end parallel
    ! a fatal error that a worker thread recorded in the region
    call fuss_abort_check ()

  end subroutine Shared_Step_Stage_Retry


  !> The update of the open stage i_rk from its last evaluation; the stage is closed
  subroutine Shared_Step_Stage_Update ( domain, i_rk )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_Newstate,  only: RK_Newstate
    use FUSS_Mod_MPI,       only: mpi_stop_all
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer, intent(in) :: i_rk
    integer :: level

    call Check_Stage_Index ( 'Shared_Step_Stage_Update', i_rk )
    if ( open_stage /= i_rk ) call mpi_stop_all('Shared_Step_Stage_Update: this stage is not open: '// &
                                                'Shared_Step_Stage_Open first, then Retry, then Shared_Step_Stage_Update')
    level = obj_multigrid%MG_level

    !$omp parallel
    call RK_Newstate ( domain(level), i_rk )
    !$omp end parallel
    ! a fatal error that a worker thread recorded in the region
    call fuss_abort_check ()
    open_stage = 0

  end subroutine Shared_Step_Stage_Update


  !> The stage index of Shared_Step_Stage, _Open, _Retry and _Update is 1 .. n_RK; any other stops the run, on every rank
  !> (each makes the same calls). 0 is also open_stage's mark for no stage open: without this check Retry(0) and
  !> Update(0) would pass their order guards with no stage open.
  subroutine Check_Stage_Index ( who, i_rk )
    use FUSS_Config_Types_m, only: obj_time_scheme
    use FUSS_Mod_MPI,        only: mpi_stop_all
    implicit none
    character(len=*), intent(in) :: who
    integer,          intent(in) :: i_rk
    character(len=160) :: msg

    if ( i_rk < 1 .or. i_rk > obj_time_scheme%n_RK ) then
      write(msg,'(A,I0,A,I0)') who//': stage index ', i_rk, ' outside 1 .. ', obj_time_scheme%n_RK
      call mpi_stop_all( trim(msg) )
    endif

  end subroutine Check_Stage_Index


  !> Before the first evaluation of an open stage (serial, this rank's records and blocks): what a stage's residual
  !> reads that the same residual changes, besides R and the cells' stage fields (dchi, the ghosts), which it rewrites
  !> whole: the SEB's start (Tw_prev, which the ghost fill of a 306/307 face also reads, beta, Bpg_lag) and B' clamp
  !> counts of every 306/307 record, the type-1 line integrals the SEB reads (blk%mdot_pg), the energy budget
  !> (Pyrolysis_Budget_Keep), the 304/305 Newton cap count
  subroutine Stage_Keep ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m,     only: obj_pyrolysis
    use FUSS_Mod_MPI,            only: is_local_block
    use FUSS_Mod_Pyrolysis,      only: Pyrolysis_Budget_Keep
    use FUSS_Lib_BC_Fluxes_Wall, only: wall_newton_capped
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer :: i, b

    if ( .not. allocated(keep_bc) ) allocate ( keep_bc(3, domain%nbound), keep_clamp(4, domain%nbound) )
    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 306 .and. domain%bc(i)%type /= 307 ) cycle
      if ( .not. is_local_block( domain%bc(i)%b ) ) cycle
      keep_bc(:,i)    = [ domain%bca(domain%bc(i)%aux)%Tw_prev, domain%bca(domain%bc(i)%aux)%beta, &
                          domain%bca(domain%bc(i)%aux)%Bpg_lag ]
      keep_clamp(:,i) = domain%bca(domain%bc(i)%aux)%nclamp
    enddo
    if ( obj_pyrolysis%enabled ) then
      if ( .not. allocated(keep_blk) ) allocate ( keep_blk(domain%nb) )
      do b = 1, domain%nb
        if ( .not. is_local_block(b) ) cycle
        if ( allocated(domain%blk(b)%mdot_pg) ) keep_blk(b)%mdot_pg = domain%blk(b)%mdot_pg
      enddo
      call Pyrolysis_Budget_Keep ()
    endif
    keep_capped = wall_newton_capped

  end subroutine Stage_Keep


  !> Before a retry of the open stage (serial): what Stage_Keep kept, back in place
  subroutine Stage_Restore ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m,     only: obj_pyrolysis
    use FUSS_Mod_MPI,            only: is_local_block
    use FUSS_Mod_Pyrolysis,      only: Pyrolysis_Budget_Restore
    use FUSS_Lib_BC_Fluxes_Wall, only: wall_newton_capped
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer :: i, b

    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 306 .and. domain%bc(i)%type /= 307 ) cycle
      if ( .not. is_local_block( domain%bc(i)%b ) ) cycle
      domain%bca(domain%bc(i)%aux)%Tw_prev = keep_bc(1,i)
      domain%bca(domain%bc(i)%aux)%beta    = keep_bc(2,i)
      domain%bca(domain%bc(i)%aux)%Bpg_lag = keep_bc(3,i)
      domain%bca(domain%bc(i)%aux)%nclamp  = keep_clamp(:,i)
    enddo
    if ( obj_pyrolysis%enabled ) then
      do b = 1, domain%nb
        if ( .not. is_local_block(b) ) cycle
        if ( allocated(domain%blk(b)%mdot_pg) .and. allocated(keep_blk(b)%mdot_pg) ) &
          domain%blk(b)%mdot_pg = keep_blk(b)%mdot_pg
      enddo
      call Pyrolysis_Budget_Restore ()
    endif
    wall_newton_capped = keep_capped

  end subroutine Stage_Restore


  !> The end of the step: the gas-mass closure of a type-2 step (Step_Close), the time t0 + dtglobal, then the residual
  !> monitor and the controls of Explicit_Step
  subroutine Shared_Step_End ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_MPI,       only: mpi_stop_all
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer :: level

    if ( open_stage /= 0 ) call mpi_stop_all('Shared_Step_End: a stage is open: Shared_Step_Stage_Update closes '// &
                                             'it before the step ends')
    level = obj_multigrid%MG_level
    !$omp parallel
    call Step_Close ( domain, level )
    !$omp end parallel
    ! a fatal error that a worker thread recorded in the region (the gas-mass closure)
    call fuss_abort_check ()
    domain(level) % time = shared_t0 + domain(level) % dtglobal
    call End_Of_Step ( domain, level, .true. )

  end subroutine Shared_Step_End


  !> The hook of a new type-2 run's provisional pass when the coupler gives Shared_Step_Begin none
  subroutine No_Hook ( domain )
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
  end subroutine No_Hook


  !> Residual of the current state of one level, with no update: ghost fill, interior and boundary
  !> fluxes (and the FAS forcing when the level carries one). Used by the FAS transfers.
  subroutine Evaluate_Residual ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Lib_Ghost,     only: Fill_Ghost_Cell
    use FUSS_Mod_Fluxes,    only: Fluxes
    use FUSS_Mod_BC_Fluxes, only: BC_Fluxes
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain

    !$omp parallel
    call Fill_Ghost_Cell ( domain )
    call Fluxes ( domain )
    call BC_Fluxes ( domain )
    !$omp end parallel
    if (domain % fas_forcing) call Add_FAS_Forcing ( domain )

  end subroutine Evaluate_Residual


  !> R <- R - fas_f: the volume-integrated FAS forcing enters the update as +fas_f/V
  !> (Scale_Residual_Cons applies -R/V + qvol), identically for cons and prim.
  subroutine Add_FAS_Forcing ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer :: i, j, k, b

    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      !$omp do collapse(3)
      do k = 1, domain % blk(b) % dim(3)
      do j = 1, domain % blk(b) % dim(2)
      do i = 1, domain % blk(b) % dim(1)
        domain % blk(b) % R (i,j,k) = domain % blk(b) % R (i,j,k) - domain % blk(b) % fas_f (i,j,k)
      enddo; enddo; enddo
      !$omp end do
    enddo

  end subroutine Add_FAS_Forcing


  subroutine Copy_State ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis, obj_darcy
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer :: i, j, k, b

    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      !$omp do collapse(3)
      do k = 1, domain % blk(b) % dim(3)
      do j = 1, domain % blk(b) % dim(2)
      do i = 1, domain % blk(b) % dim(1)
        
        domain % blk(b) % TO (i,j,k) = domain % blk(b) % T (i,j,k)
      
      enddo; enddo; enddo
      !$omp end do
    enddo

    ! Start-of-step reaction state, the chi analogue of TO
    if ( obj_pyrolysis%enabled ) then
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        !$omp do collapse(3)
        do k = 1, domain % blk(b) % dim(3)
        do j = 1, domain % blk(b) % dim(2)
        do i = 1, domain % blk(b) % dim(1)
          domain % blk(b) % chiO (:,i,j,k) = domain % blk(b) % chi (:,i,j,k)
        enddo; enddo; enddo
        !$omp end do
      enddo
    endif

    ! Start-of-step gas pressure p^n and stored-gas coefficient
    if ( obj_darcy%enabled ) then
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        !$omp do collapse(3)
        do k = 1, domain % blk(b) % dim(3)
        do j = 1, domain % blk(b) % dim(2)
        do i = 1, domain % blk(b) % dim(1)
          domain % blk(b) % p_pgO (i,j,k)   = domain % blk(b) % p_pg (i,j,k)
          domain % blk(b) % eta_stO (i,j,k) = domain % blk(b) % eta_st (i,j,k)
        enddo; enddo; enddo
        !$omp end do
      enddo
    endif

  end subroutine Copy_State


  !> T^(n-1) of the Darcy closure,
  !> taken from TO, which still holds the previous step's start temperature --
  !> not on the first step of a run, where TO is unset and T_prev keeps what
  !> setup gave it (T on a new run, the file's on a restart). Called before the
  !> remap, so that a moving mesh remaps this step's history, and before
  !> Copy_State overwrites TO. Inside the parallel region.
  subroutine Darcy_Shift_History ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_sim_param, obj_darcy
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer :: i, j, k, b

    if ( obj_sim_param % iter_from_call <= 1 ) return   ! the first step of THIS process (a resumed restart continues domain%iter)
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      !$omp do collapse(3)
      do k = 1, domain % blk(b) % dim(3)
      do j = 1, domain % blk(b) % dim(2)
      do i = 1, domain % blk(b) % dim(1)
        domain % blk(b) % T_prev (i,j,k) = domain % blk(b) % TO (i,j,k)
      enddo; enddo; enddo
      !$omp end do
    enddo
    ! time-scheme = tr-bdf2: p^(n-1) and eta_st^(n-1) from p_pgO and eta_stO, which still hold the
    ! previous step's start values; dt_prev is set at the end of Solve_Pressure_TR (dtlocal holds THIS step's
    ! dt here already: Compute_dt / Set_Global_dt ran first)
    if ( obj_darcy%trbdf2 ) then
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        !$omp do collapse(3)
        do k = 1, domain % blk(b) % dim(3)
        do j = 1, domain % blk(b) % dim(2)
        do i = 1, domain % blk(b) % dim(1)
          domain % blk(b) % p_prev (i,j,k)      = domain % blk(b) % p_pgO (i,j,k)
          domain % blk(b) % eta_st_prev (i,j,k) = domain % blk(b) % eta_stO (i,j,k)
        enddo; enddo; enddo
        !$omp end do
      enddo
    endif

  end subroutine Darcy_Shift_History

end module FUSS_Mod_Explicit