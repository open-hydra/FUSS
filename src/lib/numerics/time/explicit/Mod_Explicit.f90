module FUSS_Mod_Explicit
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Explicit_Step, Evaluate_Residual
  public :: Shared_Step_Begin, Shared_Step_Stage, Shared_Step_End

  !> Stage times t_n + c dt of euler, RK2 (Heun) and SSP RK3
  real(R8), parameter :: c_stage(3,3) = reshape([0d0, 0d0, 0d0, 0d0, 1d0, 0d0, 0d0, 1d0, 0.5d0], [3,3], order=[2,1])

  !> The time at the start of the step a coupler drives stage by stage (Shared_Step_*)
  real(R8) :: shared_t0 = 0._R8

contains

  subroutine Explicit_Step ( domain, External_Function, inner )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Global_m
    use FUSS_Mod_dt,         only: Set_Global_dt, Compute_dt
    use FUSS_Lib_Ghost,      only: Fill_Ghost_Cell
    use FUSS_Mod_Fluxes,     only: Fluxes
    use FUSS_Mod_BC_Fluxes,  only: BC_Fluxes
    use FUSS_Mod_Newstate,   only: RK_Newstate
    use FUSS_Mod_Timers, only: timer_iter_begin, timer_iter_end
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    external :: External_Function
    logical, intent(in), optional :: inner
    ! Local
    logical  :: inner_
    integer  :: i_rk, level
    real(R8) :: t_n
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

    t_n = domain(level) % time
    advance = obj_sim_param%HYDRA_time_accurate .or. obj_time_scheme%time_accurate
    if (obj_sim_param%HYDRA_time_accurate) then
      call Set_Global_dt ( domain(level) )
    else
      domain(level) % dtglobal = 1d5
      call Compute_dt ( domain(level), obj_time_scheme%vnn, obj_time_scheme%rampa_vnn_iter )  ! Compute local and minimum time step
      if ( obj_time_scheme%time_accurate ) call Set_Global_dt ( domain(level) )  ! Time-accurate: global minimum time step
    endif

    !$omp parallel
    call Copy_State ( domain(level) )

    rk: do i_rk = 1, obj_time_scheme%n_RK

      if (advance) then
        !$omp single
        domain(level) % time = t_n + c_stage(obj_time_scheme%n_RK, i_rk) * domain(level) % dtglobal   ! BC time tables
        !$omp end single
      endif
      call Fill_Ghost_Cell ( domain(level) )               ! Fill ghost cells
      call Fluxes ( domain(level) )                        ! Diffusive fluxes 
      call BC_Fluxes ( domain(level) )                     ! Boundary fluxes

      call External_Function ( domain(level) )             ! External function (e.g. source terms)

      if (domain(level) % fas_forcing) call Add_FAS_Forcing ( domain(level) )   ! FAS coarse level

      call RK_Newstate ( domain(level), i_rk )             ! State update

    enddo rk
    !$omp end parallel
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
    
    ! Determine simulation control flags on root, then broadcast to all ranks.
    ! Only one of endsim (finest level) and endmg (coarse levels) is evaluated below.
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
  !  A step of physical time that a coupler drives stage by stage, interleaving the stages of another solver: the stages
  !  of Explicit_Step, one call each, so that before each stage the coupler can set the coupled boundaries from the
  !  stage's state of both solvers (a partitioned Runge-Kutta scheme). The coupler has set dtglobal; one grid level.
  !  Begin, then Stage for i_rk = 1 .. n_RK, then End.
  ! ---------------------------------------------------------------------------------------------------------------------

  !> The start of the step: the iteration counted, the coupler's dtglobal in every cell, the state saved for the stages
  subroutine Shared_Step_Begin ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Mod_dt,     only: Set_Global_dt
    use FUSS_Mod_Timers, only: timer_iter_begin
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer :: level

    call timer_iter_begin()

    level = obj_multigrid%MG_level
    obj_multigrid%change_MG = .false.
    domain(level) % iter = domain(level) % iter + 1
    obj_sim_param%iter_from_call = obj_sim_param%iter_from_call + 1
    obj_sim_param%iter_general   = obj_sim_param%iter_general + 1

    shared_t0 = domain(level) % time
    call Set_Global_dt ( domain(level) )

    !$omp parallel
    call Copy_State ( domain(level) )
    !$omp end parallel

  end subroutine Shared_Step_Begin


  !> Stage i_rk of the step: the residual of the current state at the stage time, and the update
  subroutine Shared_Step_Stage ( domain, i_rk, External_Function )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    use FUSS_Lib_Ghost,     only: Fill_Ghost_Cell
    use FUSS_Mod_Fluxes,    only: Fluxes
    use FUSS_Mod_BC_Fluxes, only: BC_Fluxes
    use FUSS_Mod_Newstate,  only: RK_Newstate
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer, intent(in) :: i_rk
    external :: External_Function
    integer :: level

    level = obj_multigrid%MG_level
    domain(level) % time = shared_t0 + c_stage(obj_time_scheme%n_RK, i_rk) * domain(level) % dtglobal

    !$omp parallel
    call Fill_Ghost_Cell ( domain(level) )
    call Fluxes ( domain(level) )
    call BC_Fluxes ( domain(level) )
    call External_Function ( domain(level) )
    call RK_Newstate ( domain(level), i_rk )
    !$omp end parallel

  end subroutine Shared_Step_Stage


  !> The end of the step: the time t0 + dtglobal, then the residual monitor and the controls of Explicit_Step
  subroutine Shared_Step_End ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer :: level

    level = obj_multigrid%MG_level
    domain(level) % time = shared_t0 + domain(level) % dtglobal
    call End_Of_Step ( domain, level, .true. )

  end subroutine Shared_Step_End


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

  end subroutine Copy_State

end module FUSS_Mod_Explicit