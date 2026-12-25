!> The step a coupler drives stage by stage (Shared_Step_Begin, Shared_Step_Stage, Shared_Step_End) is Explicit_Step's, bit
!> for bit. One path per process, each in its own copy of a case: the module state of pyrolysis, Darcy and the ablating
!> walls (a new run's pending double pass, the energy budget, the files already started, the recession maps) belongs to
!> the process, so two copies of the domain in one process would share it.
!>   shared_step_check explicit NSTEP   NSTEP steps of Explicit_Step; each step's dtglobal appended to dt.bin
!>   shared_step_check shared NSTEP     NSTEP steps of the three calls with the dtglobals of dt.bin, as a coupler gives
!>                                      them (--no-begin-hook: Begin without the hook; the red of the hook count)
!>   shared_step_check replay DUMP      the steps of a stage-by-stage hydra-MF run of a coupled ablating wall (307): the
!>                                      three calls with the dt, the exchange values before Begin (rows k = 0) and those
!>                                      of each stage (k = 1 .. n_RK) of DUMP ([HYDRA-Ablation] env-dump written on that
!>                                      path), and FUSS's outputs where hydra-MF writes them
!>                                      (--freeze-stages: every stage takes the values of the step's first; the red.
!>                                      --begin-from-stage: Begin takes the values of the step's first stage, not
!>                                      those before it; the red of the rows k = 0, on a run whose first stage the
!>                                      coupler evaluated again)
!> explicit and shared write after every step the same record to state.bin (state.r<rank>.bin with more than one rank):
!> the step, the time, the iteration, TODO, the residual, the external function's calls (the stage time and the sum of T),
!> the count of the rank's 304/305 wall solves that reached their Newton cap,
!> per block of the rank T and the pyrolysis and Darcy fields it holds, the node coordinates under mesh motion, per bc
!> record of the rank the wall state; with pyrolysis the energy budget, with an ablating wall the seb and state files, are
!> written to OUTPUT/ after every step. explicit also checks the stage times t0 + c dt (c = 0; 0, 1; 0, 1, 1/2) and the
!> number of external-function calls (twice n_RK on a new type-2 run's first step: its provisional pass). shared_step.sh
!> compares the two copies. Prints every check and exits non-zero if any failed. The evidence that a leg exercises what it
!> names (the "not vacuous" lines) is printed and not counted: shared_step.sh requires per leg the lines it must show.
module shared_step_record
  use iso_fortran_env, only: R8 => real64
  implicit none
  integer,  parameter :: MAXREC = 16
  integer             :: nrec = 0
  real(R8)            :: rec_time(MAXREC) = 0._R8, rec_sum(MAXREC) = 0._R8
  !> a block at the start of the run: its node coordinates (mesh motion) and its interior chi (pyrolysis)
  type :: start_copy_t
    real(R8), allocatable :: x(:,:,:,:), chi(:,:,:,:)
  end type start_copy_t
contains

  !> The external function of both paths: the stage time and a sum of the stage's state (one thread)
  subroutine Record ( domain )
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    use FUSS_Mod_MPI,          only: is_local_block
    type(FUSS_domain_type), intent(inout) :: domain
    integer :: b
    !$omp single
    nrec = nrec + 1
    if (nrec <= MAXREC) then
      rec_time(nrec) = domain % time
      rec_sum(nrec)  = 0._R8
      do b = 1, domain % nb
        if (.not. is_local_block(b)) cycle
        rec_sum(nrec) = rec_sum(nrec) + sum(domain % blk(b) % T)
      enddo
    endif
    !$omp end single
  end subroutine Record

  !> The hook of the replay: hydra-MF passes an empty one
  subroutine No_Op ( domain )
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    type(FUSS_domain_type), intent(inout) :: domain
  end subroutine No_Op

end module shared_step_record


program shared_step_check
  use iso_fortran_env,       only: R8 => real64
  use FUSS_Advanced_Types_m, only: FUSS_simulation_type, FUSS_domain_type
  use FUSS_Config_Types_m,   only: obj_sim_param, obj_time_scheme, obj_multigrid, obj_pyrolysis, obj_darcy, &
                                   obj_ablation, obj_mesh_motion
  use FUSS_Procedures_m,     only: FUSS_type
  use FUSS_Mod_Explicit,     only: Explicit_Step, Shared_Step_Begin, Shared_Step_Stage, Shared_Step_End, &
                                   Shared_Step_Stage_Open, Shared_Step_Stage_Retry, Shared_Step_Stage_Update
  use FUSS_Mod_Darcy,        only: Darcy_First_Step_Pending
  use FUSS_Mod_Pyrolysis,    only: Write_Energy_Budget
  use FUSS_Mod_Recession,    only: Write_Ablation_Outputs
  use FUSS_Mod_MPI,          only: mpi_init_env, mpi_finalize_env, mpi_rank_, mpi_size_, is_local_block, &
                                   mpi_allreduce_max_r8, mpi_allreduce_sum_r8
  use FUSS_Mod_GhostExchange, only: gather_T_to_root
  use FUSS_Lib_BC_Fluxes_Wall, only: wall_newton_capped
  use shared_step_record
  !$ use omp_lib,            only: omp_get_max_threads
  implicit none
  real(R8), parameter :: C(3,3) = reshape([0._R8, 0._R8, 0._R8, 0._R8, 1._R8, 0._R8, 0._R8, 1._R8, 0.5_R8], [3,3], &
                                          order=[2,1])
  type(FUSS_type)            :: FUSS
  type(FUSS_simulation_type) :: simulation
  character(len=512) :: mode, arg, dumpfile, sfile
  integer  :: nstep, n, k, nrk, nfail, udt, ust, ios, iarg, nexp
  logical  :: begin_hook, freeze, begin_stage, pending, same, perturb
  integer  :: nretry, r, nrec0
  real(R8), allocatable :: env_keep(:,:)
  real(R8) :: t0, dt
  character(len=16) :: tag
  ! not vacuous: every local block at the start of the run (node coordinates, reaction state); the wall temperature of
  ! every 306/307 record of the rank (Tw_prev, the cell's T before any balance)
  type(start_copy_t), allocatable :: start(:)
  real(R8), allocatable :: tw0(:)
  integer  :: b1
  real(R8) :: dloc1, dglob1
  ! replay: the dump's steps, stages and faces
  integer  :: nst_d, nrk_d, nf_d
  integer,  allocatable :: f_bc(:)
  real(R8), allocatable :: env(:,:,:,:), dts(:)

  nfail = 0
  begin_hook = .true.
  freeze = .false.
  begin_stage = .false.
  perturb = .false.
  nretry = -1
  call get_command_argument(1, mode)
  call get_command_argument(2, arg)
  do iarg = 3, command_argument_count()
    call get_command_argument(iarg, sfile)
    if (trim(sfile) == '--no-begin-hook') begin_hook = .false.
    if (trim(sfile) == '--freeze-stages') freeze = .true.
    if (trim(sfile) == '--begin-from-stage') begin_stage = .true.
    if (trim(sfile) == '--perturb') perturb = .true.
    if (sfile(1:10) == '--retries=') read(sfile(11:), *) nretry
  enddo
  if (trim(mode) /= 'explicit' .and. trim(mode) /= 'shared' .and. trim(mode) /= 'replay' .and. &
      trim(mode) /= 'misuse') then
    write(*,'(A)') ' usage: shared_step_check explicit|shared NSTEP [--no-begin-hook] [--retries=R [--perturb]] | '// &
                   'replay DUMP [--freeze-stages] [--begin-from-stage] | misuse WHICH'
    error stop 2
  endif

  call mpi_init_env()
  obj_sim_param%nthreads = 1                      ! a record only (as main.f90): the threads are OMP_NUM_THREADS's
  !$ obj_sim_param%nthreads = omp_get_max_threads()
  ! hydra-MF makes FUSS time-accurate before its set-up (its main program, after reading input.ini): the replay does
  ! as hydra
  if (trim(mode) == 'replay') obj_sim_param%HYDRA_time_accurate = .true.
  call FUSS%setup( simulation )
  nrk = obj_time_scheme%n_RK
  write(tag,'(A,I0)') 'n_RK=', nrk
  call check((obj_time_scheme%time_accurate .or. obj_sim_param%HYDRA_time_accurate) .and. obj_multigrid%MGL == 1 .and. &
             trim(obj_multigrid%cycle) == 'none', 'the case is time-accurate, on one grid level ('//trim(tag)//')')
  ! misuse: one order guard of the shared step's calls, on the set-up case (each must stop the run: exit 1)
  if (trim(mode) == 'misuse') then
    call Misuse ()
    error stop 2
  endif

  if (trim(mode) == 'replay') then
    ! the replay gives every stage its values from the dump; the TEST ONLY table of a deck would overwrite the first
    ! stage's at every step (Ablation_Update_Env): such a deck is refused, as hydra's replay tool refuses it
    if (trim(obj_ablation%coupled_env_file) /= 'none') then
      write(*,'(A)') '   FAIL replay: the deck sets [FUSS-Ablation] coupled-env-file = '// &
                     trim(obj_ablation%coupled_env_file)//'; the replay takes every stage''s values from the dump'
      error stop 1
    endif
    dumpfile = arg
    call Read_Dump ( trim(dumpfile) )
    call Replay ()
    call mpi_finalize_env()
    if (nfail > 0) error stop 1
    write(*,'(A)') ' shared_step_check: replay done'
    stop
  endif

  read(arg, *, iostat=ios) nstep
  if (ios /= 0 .or. nstep < 1) error stop 2
  if (mpi_size_ > 1) then
    write(sfile,'(A,I0,A)') 'state.r', mpi_rank_, '.bin'
  else
    sfile = 'state.bin'
  endif
  open(newunit=ust, file=trim(sfile), access='stream', form='unformatted', status='replace', action='write')
  if (trim(mode) == 'explicit') then
    ! every rank takes the same dtglobal (a global minimum): rank 0 writes it, the shared run's ranks all read it
    if (mpi_rank_ == 0) open(newunit=udt, file='dt.bin', access='stream', form='unformatted', status='replace', &
                             action='write')
  else
    open(newunit=udt, file='dt.bin', access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write(*,'(A)') '   FAIL no dt.bin (the explicit run writes it)'
      error stop 1
    endif
  endif

  allocate ( start(simulation%domain(1) % nb) )
  do b1 = 1, simulation%domain(1) % nb
    if (.not. is_local_block(b1)) cycle
    if (obj_mesh_motion%enabled) call Node_Copy ( b1, start(b1) % x )
    if (obj_pyrolysis%enabled) call Chi_Copy ( b1, start(b1) % chi )
  enddo
  allocate ( tw0(simulation%domain(1) % nbound) )
  tw0 = 0._R8
  do b1 = 1, simulation%domain(1) % nbound
    associate ( bc => simulation%domain(1) % bc(b1) )
      if (bc%type /= 306 .and. bc%type /= 307) cycle
      if (.not. is_local_block(bc%b)) cycle
      tw0(b1) = simulation%domain(1) % bca(bc%aux) % Tw_prev
      if (.not. (tw0(b1) > 0._R8)) tw0(b1) = simulation%domain(1) % blk(bc%b) % T(bc%i, bc%j, bc%k)
    end associate
  enddo

  do n = 1, nstep
    write(tag,'(A,I0)') 'step ', n
    t0 = simulation%domain(1) % time
    pending = .false.
    if (obj_darcy%enabled) pending = Darcy_First_Step_Pending()
    nrec = 0
    if (trim(mode) == 'explicit') then
      call Explicit_Step ( simulation%domain, Record )
      dt = simulation%domain(1) % dtglobal
      if (mpi_rank_ == 0) write(udt) dt
      nexp = nrk
      if (pending) nexp = 2*nrk
      call check(nrec == nexp, trim(tag)//': the external function once per stage (twice n_RK on a provisional pass)')
      if (nrec == nexp .and. nexp <= MAXREC) then
        call check(all(rec_time(nexp-nrk+1:nexp) == t0 + C(nrk,1:nrk)*dt), trim(tag)//': the stage times t0 + c dt')
        if (pending) call check(all(rec_time(1:nrk) == t0 + C(nrk,1:nrk)*dt), &
                                trim(tag)//': the provisional pass at the same stage times')
      endif
      call check(simulation%domain(1) % time == t0 + dt, trim(tag)//': the time t0 + dt')
      ! the record sums the rank's blocks only: judged over every rank, the same verdict on each
      if (n == 1 .and. nrk > 1 .and. nrec >= 2) then
        dloc1 = 0._R8
        if (any(rec_sum(2:nrk) /= rec_sum(1))) dloc1 = 1._R8
        call mpi_allreduce_max_r8 ( dloc1, dglob1 )
        call check(dglob1 > 0._R8, trim(tag)//': the stages see different states')
      endif
      ! a restart: its first step starts from the stored solution, without the provisional pass of a new run
      if (n == 1 .and. .not. obj_sim_param%newrun) &
        call note(t0 > 0._R8 .and. .not. pending, 'not vacuous: step 1 from the stored solution (t0 > 0), no provisional pass')
    else
      read(udt, iostat=ios) dt
      if (ios /= 0) then
        write(*,'(A)') '   FAIL dt.bin holds fewer steps than NSTEP'
        error stop 1
      endif
      simulation%domain(1) % dtglobal = dt
      if (begin_hook) then
        call Shared_Step_Begin ( simulation%domain, Record )
      else
        call Shared_Step_Begin ( simulation%domain )
      endif
      do k = 1, nrk
        if (nretry < 0) then
          call Shared_Step_Stage ( simulation%domain, k, Record )
        else
          call Stage_With_Retries ( k )
        endif
      enddo
      call Shared_Step_End ( simulation%domain )
    endif
    if (trim(mode) == 'explicit' .and. n == nstep) call Not_Vacuous ()
    call Dump_State ( n )
    if (obj_pyrolysis%enabled) call Write_Energy_Budget ( simulation%domain(1) )
    ! root writes every face's cell T: the other ranks' blocks gathered first, as the solver does before its outputs
    if (obj_ablation%enabled)  call gather_T_to_root ( simulation%domain(1) )
    if (obj_ablation%enabled)  call Write_Ablation_Outputs ( simulation%domain(1) )
  enddo
  close(ust)
  if (trim(mode) /= 'explicit' .or. mpi_rank_ == 0) close(udt)

  call mpi_finalize_env()
  if (nfail > 0) error stop 1
  write(*,'(A)') ' shared_step_check: '//trim(mode)//' done'

contains

  subroutine check ( ok, what )
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    if (ok) then
      write(*,'(A)') '   OK   '//what
    else
      write(*,'(A)') '   FAIL '//what
      nfail = nfail + 1
    endif
  end subroutine check

  !> Stage k as a coupler that iterates: Open (with --perturb: every 307 face's coefficient, h_r and q_rad of the stage
  !> changed first, by 10 %, 5 % and +1 W/m2), then nretry retries with the stage's true values, then the update. The
  !> hook's records are put back before every retry (the test's own hook: the caller undoes its hook's effects).
  !> State and outputs must be those of Shared_Step_Stage.
  subroutine Stage_With_Retries ( k )
    integer, intent(in) :: k
    integer :: i
    associate ( d => simulation%domain(1) )
      if (.not. allocated(env_keep)) allocate ( env_keep(4, d % nbound) )
      do i = 1, d % nbound
        if (d % bc(i) % type /= 306 .and. d % bc(i) % type /= 307) cycle   ! the records with exchange values
        env_keep(:,i) = d % bca(d % bc(i) % aux) % env_now
        if (perturb .and. d % bc(i) % type == 307 .and. nretry > 0) &
          d % bca(d % bc(i) % aux) % env_now(2:4) = [ 1.1_R8 * env_keep(2,i), 1.05_R8 * env_keep(3,i), &
                                                      env_keep(4,i) + 1._R8 ]
      enddo
      nrec0 = nrec
      call Shared_Step_Stage_Open ( simulation%domain, k, Record )
      do r = 1, nretry
        do i = 1, d % nbound
          if (d % bc(i) % type /= 306 .and. d % bc(i) % type /= 307) cycle
          d % bca(d % bc(i) % aux) % env_now = env_keep(:,i)
        enddo
        nrec = nrec0
        call Shared_Step_Stage_Retry ( simulation%domain, k, Record )
      enddo
      call Shared_Step_Stage_Update ( simulation%domain, k )
    end associate
  end subroutine Stage_With_Retries

  !> The order guards of the shared step's calls, one per run (shared_step_check misuse <which>): each must stop the
  !> run. stage-open, begin-open and end-open begin a step and open its first stage, then call Shared_Step_Stage, _Begin
  !> or _End before the stage's Shared_Step_Stage_Update; the last four give a stage index outside 1 .. n_RK (n_RK + 1
  !> to Stage and Open, 0 to Retry and Update with no stage open: 0 is also the mark of no stage open)
  subroutine Misuse ()
    character(len=64) :: which
    call get_command_argument(2, which)
    select case (trim(which))
      case ('retry-closed')
        call Shared_Step_Stage_Retry ( simulation%domain, 1, Record )
      case ('update-closed')
        call Shared_Step_Stage_Update ( simulation%domain, 1 )
      case ('open-twice')
        call Shared_Step_Stage_Open ( simulation%domain, 1, Record )
        call Shared_Step_Stage_Open ( simulation%domain, 1, Record )
      case ('retry-other-stage')
        call Shared_Step_Stage_Open ( simulation%domain, 1, Record )
        call Shared_Step_Stage_Retry ( simulation%domain, 2, Record )
      case ('stage-open')
        call Shared_Step_Begin ( simulation%domain )
        call Shared_Step_Stage_Open ( simulation%domain, 1, Record )
        call Shared_Step_Stage ( simulation%domain, 1, Record )
      case ('begin-open')
        call Shared_Step_Begin ( simulation%domain )
        call Shared_Step_Stage_Open ( simulation%domain, 1, Record )
        call Shared_Step_Begin ( simulation%domain )
      case ('end-open')
        call Shared_Step_Begin ( simulation%domain )
        call Shared_Step_Stage_Open ( simulation%domain, 1, Record )
        call Shared_Step_End ( simulation%domain )
      case ('stage-range')
        call Shared_Step_Stage ( simulation%domain, nrk + 1, Record )
      case ('open-range')
        call Shared_Step_Stage_Open ( simulation%domain, nrk + 1, Record )
      case ('retry-zero')
        call Shared_Step_Stage_Retry ( simulation%domain, 0, Record )
      case ('update-zero')
        call Shared_Step_Stage_Update ( simulation%domain, 0 )
      case default
        write(*,'(A)') '   FAIL misuse: retry-closed | update-closed | open-twice | retry-other-stage | stage-open | '// &
                       'begin-open | end-open | stage-range | open-range | retry-zero | update-zero'
        return
    end select
    write(*,'(A)') '   FAIL misuse '//trim(which)//': the run went on'
  end subroutine Misuse

  !> The node coordinates of block b (node(0:ni, 0:nj, 0:nk): no ghost nodes)
  subroutine Node_Copy ( b, x )
    integer, intent(in) :: b
    real(R8), allocatable, intent(out) :: x(:,:,:,:)
    integer :: i, j, kk
    associate ( nd => simulation%domain(1) % blk(b) % node )
      allocate ( x(3, lbound(nd,1):ubound(nd,1), lbound(nd,2):ubound(nd,2), lbound(nd,3):ubound(nd,3)) )
      do kk = lbound(nd,3), ubound(nd,3) ; do j = lbound(nd,2), ubound(nd,2) ; do i = lbound(nd,1), ubound(nd,1)
        x(:,i,j,kk) = nd(i,j,kk) % c
      enddo ; enddo ; enddo
    end associate
  end subroutine Node_Copy

  !> The interior chi of block b (its ghost layers are not all written: Fill_Ghost_chi mirrors wall faces only)
  subroutine Chi_Copy ( b, x )
    integer, intent(in) :: b
    real(R8), allocatable, intent(out) :: x(:,:,:,:)
    associate ( blk => simulation%domain(1) % blk(b) )
      x = blk % chi(:, 1:blk%dim(1), 1:blk%dim(2), 1:blk%dim(3))
    end associate
  end subroutine Chi_Copy

  !> Evidence that a leg exercises what it names, printed and not counted: "OK" when it holds, "--" when it does not
  !> (shared_step.sh requires per leg the lines that leg must show)
  subroutine note ( ok, what )
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    if (ok) then
      write(*,'(A)') '   OK   '//what
    else
      write(*,'(A)') '   --   '//what//' (not seen)'
    endif
  end subroutine note

  !> What the leg exercises, over every block and record of every rank (note): the mesh moved, the reactions advanced,
  !> the wall temperature of every 306/307 face moved, every 307 face had its exchange values
  subroutine Not_Vacuous ()
    real(R8), allocatable :: x1(:,:,:,:)
    real(R8) :: dloc, dglob, nloc, nglob, ploc, pglob
    integer  :: b, i
    if (obj_mesh_motion%enabled) then
      dloc = 0._R8
      do b = 1, simulation%domain(1) % nb
        if (.not. is_local_block(b)) cycle
        call Node_Copy ( b, x1 )
        dloc = max(dloc, maxval(abs(x1 - start(b) % x)))
      enddo
      call mpi_allreduce_max_r8 ( dloc, dglob )
      call note(dglob > 0._R8, 'not vacuous: the mesh moved over the run')
    endif
    if (obj_pyrolysis%enabled) then
      dloc = 0._R8
      do b = 1, simulation%domain(1) % nb
        if (.not. is_local_block(b)) cycle
        call Chi_Copy ( b, x1 )
        dloc = max(dloc, maxval(abs(x1 - start(b) % chi)))
      enddo
      call mpi_allreduce_max_r8 ( dloc, dglob )
      ! on a moving mesh the remap of the reaction state moves chi too (seen with frozen kinetics): no moving leg
      ! requires this line
      call note(dglob > 0._R8, 'not vacuous: the reactions advanced over the run')
    endif
    if (obj_ablation%enabled) then
      ! the surface energy balance acted: every 306/307 face's wall temperature differs from its value at the start
      nloc = 0._R8 ; ploc = 0._R8
      do i = 1, simulation%domain(1) % nbound
        if (simulation%domain(1) % bc(i) % type /= 306 .and. simulation%domain(1) % bc(i) % type /= 307) cycle
        if (.not. is_local_block(simulation%domain(1) % bc(i) % b)) cycle
        nloc = nloc + 1._R8
        if (simulation%domain(1) % bca(simulation%domain(1) % bc(i) % aux) % Tw_prev /= tw0(i)) ploc = ploc + 1._R8
      enddo
      call mpi_allreduce_sum_r8 ( nloc, nglob )
      call mpi_allreduce_sum_r8 ( ploc, pglob )
      if (nglob > 0._R8) call note(pglob == nglob, 'not vacuous: the wall temperature of every 306/307 face moved')
      nloc = 0._R8 ; ploc = 0._R8
      do i = 1, simulation%domain(1) % nbound
        if (simulation%domain(1) % bc(i) % type /= 307) cycle
        if (.not. is_local_block(simulation%domain(1) % bc(i) % b)) cycle
        nloc = nloc + 1._R8
        if (simulation%domain(1) % bca(simulation%domain(1) % bc(i) % aux) % env_now(1) > 0._R8) ploc = ploc + 1._R8
      enddo
      call mpi_allreduce_sum_r8 ( nloc, nglob )
      call mpi_allreduce_sum_r8 ( ploc, pglob )
      if (nglob > 0._R8) call note(pglob == nglob, 'not vacuous: every 307 face has its exchange values (p_w > 0)')
    endif
  end subroutine Not_Vacuous

  !> The record of a step: the same on both paths, byte for byte, when the step is the same
  subroutine Dump_State ( istep )
    integer, intent(in) :: istep
    integer :: b, i, j, kk, m
    real(R8) :: ab5(5)
    associate ( d => simulation%domain(1) )
      write(ust) istep, d % time, d % iter, obj_sim_param%TODO, obj_sim_param%residuotot, nrec, wall_newton_capped
      m = min(nrec, MAXREC)
      if (m > 0) write(ust) rec_time(1:m), rec_sum(1:m)
      do b = 1, d % nb
        if (.not. is_local_block(b)) cycle
        ! the interior cells only: not every ghost (corner) cell is written by a step
        associate ( blk => d % blk(b), n1 => d % blk(b) % dim(1), n2 => d % blk(b) % dim(2), n3 => d % blk(b) % dim(3) )
          write(ust) blk % T(1:n1, 1:n2, 1:n3)
          if (allocated(blk % chi))      write(ust) blk % chi(:, 1:n1, 1:n2, 1:n3)
          if (allocated(blk % mdot_pg))  write(ust) blk % mdot_pg(1:n1, 1:n2, 1:n3)
          if (allocated(blk % p_pg))     write(ust) blk % p_pg(1:n1, 1:n2, 1:n3)
          if (allocated(blk % eta_st))   write(ust) blk % eta_st(1:n1, 1:n2, 1:n3)
          if (allocated(blk % eta_prev)) write(ust) blk % eta_prev(1:n1, 1:n2, 1:n3)
          if (allocated(blk % T_prev))   write(ust) blk % T_prev(1:n1, 1:n2, 1:n3)
        end associate
        if (obj_mesh_motion%enabled) then
          do kk = lbound(d % blk(b) % node, 3), ubound(d % blk(b) % node, 3)
          do j  = lbound(d % blk(b) % node, 2), ubound(d % blk(b) % node, 2)
          do i  = lbound(d % blk(b) % node, 1), ubound(d % blk(b) % node, 1)
            write(ust) d % blk(b) % node(i,j,kk) % c
          enddo; enddo; enddo
        endif
      enddo
      ! every record of the rank (each component has a default initialiser, Advanced_Types_m: defined where no step
      ! writes it)
      do i = 1, d % nbound
        if (.not. is_local_block(d % bc(i) % b)) cycle
        ! Tw_prev, qw_last, sdot, beta, rhoeUeCH0 of the record's row of the ablating walls' table; a record without
        ! such a row writes the default values of a row, so that the record of a step keeps one layout
        ab5 = [ 0._R8, 0._R8, 0._R8, 1._R8, 0._R8 ]
        if (d % bc(i) % type == 306 .or. d % bc(i) % type == 307) &
          ab5 = [ d % bca(d % bc(i) % aux) % Tw_prev, d % bca(d % bc(i) % aux) % qw_last, d % bca(d % bc(i) % aux) % sdot, &
                  d % bca(d % bc(i) % aux) % beta, d % bca(d % bc(i) % aux) % rhoeUeCH0 ]
        write(ust) ab5(1), ab5(2), ab5(3), d % bc(i) % mdot_pg, d % bc(i) % edot_pg, &
                   d % bcv(d % bc(i) % val) % Tw_face, ab5(4), ab5(5), d % bc(i) % pw
      enddo
    end associate
  end subroutine Dump_State

  !> The stage-by-stage env-dump of hydra-MF: "// stages <n_RK> steps <N>", then per 307 face "// face b i j k f" and its
  !> rows "n k dt p_w rhoeUeCH h_r q_rad" (n = 1 .. N; k = 0: the values the coupler wrote before Begin, k = 1 .. n_RK:
  !> the last it wrote for stage k, which differ from row 0 at k = 1 when the coupler evaluated the stage again); other
  !> "//" lines are comments
  subroutine Read_Dump ( path )
    character(len=*), intent(in) :: path
    integer :: u, ios2, nn, kk, f, key(5), ii, nrow, nface
    character(len=1024) :: line
    real(R8) :: v(5)
    open(newunit=u, file=path, status='old', action='read', iostat=ios2)
    if (ios2 /= 0) then
      write(*,'(A)') '   FAIL cannot open the dump '//path
      error stop 1
    endif
    nst_d = 0 ; nrk_d = 0 ; nf_d = 0
    ! pass 1: the sizes
    do
      read(u,'(A)',iostat=ios2) line
      if (ios2 /= 0) exit
      line = adjustl(line)
      if (line(1:10) == '// stages ') read(line(11:),*) nrk_d, arg, nst_d
      if (line(1:8) == '// face ') nf_d = nf_d + 1
    enddo
    if (nrk_d /= nrk .or. nst_d < 1 .or. nf_d < 1) then
      write(*,'(A,3(1X,I0))') '   FAIL the dump is not a stage-by-stage one of this scheme (n_RK, steps, faces):', &
        nrk_d, nst_d, nf_d
      error stop 1
    endif
    allocate ( f_bc(nf_d), env(4, 0:nrk_d, nst_d, nf_d), dts(nst_d) )
    f_bc = 0 ; env = 0._R8 ; dts = 0._R8
    rewind(u)
    f = 0 ; nrow = 0 ; nface = 0
    do
      read(u,'(A)',iostat=ios2) line
      if (ios2 /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:8) == '// face ') then
        f = f + 1
        nface = 0
        read(line(9:),*) key
        do ii = 1, simulation%domain(1) % nbound
          associate ( bc => simulation%domain(1) % bc(ii) )
            if (bc%type == 307 .and. bc%b == key(1) .and. bc%i == key(2) .and. bc%j == key(3) .and. bc%k == key(4) &
                .and. bc%f == key(5)) f_bc(f) = ii
          end associate
        enddo
        if (f_bc(f) == 0) then
          write(*,'(A,5(1X,I0))') '   FAIL a dump face is no 307 face of bc.txt:', key
          error stop 1
        endif
        cycle
      endif
      if (line(1:2) == '//') cycle
      read(line,*,iostat=ios2) nn, kk, dt, v(1:4)
      if (ios2 /= 0 .or. f == 0 .or. nn < 1 .or. nn > nst_d .or. kk < 0 .or. kk > nrk_d) then
        write(*,'(A)') '   FAIL a dump row is not "n k dt p_w rhoeUeCH h_r q_rad" (k = 0 .. n_RK): '//trim(line)
        error stop 1
      endif
      ! the rows of a face in the order hydra-MF writes them: every step n = 1 .. N with k = 0 .. n_RK
      if (nn /= nface / (nrk_d + 1) + 1 .or. kk /= mod(nface, nrk_d + 1)) then
        write(*,'(A)') '   FAIL the rows of a dump face are not its steps n = 1 .. N, each with k = 0 (the values '// &
                       'before Begin) .. n_RK: '//trim(line)
        error stop 1
      endif
      env(1:4, kk, nn, f) = v(1:4)
      if (f == 1 .and. kk == 0) then
        dts(nn) = dt
      elseif (dt /= dts(nn)) then
        write(*,'(A)') '   FAIL a dump row has another dt than the first row of its step: '//trim(line)
        error stop 1
      endif
      nface = nface + 1
      nrow = nrow + 1
    enddo
    close(u)
    call check(nrow == nst_d * (nrk_d + 1) * nf_d, 'the dump holds every (step, face) before Begin (k = 0) and at '// &
               'every stage')
    call check(all(env(1, :, :, :) > 0._R8), 'every row of the dump has p_w > 0')
    ! a dump that fails a check is not replayed: a row it lacks would be given as zeros, one never written as it is
    if (nfail > 0) error stop 1
  end subroutine Read_Dump

  !> env_now of every 307 face of the dump from row (step nn, stage kk)
  subroutine Set_Env ( kk, nn )
    integer, intent(in) :: kk, nn
    integer :: q
    do q = 1, nf_d
      if (.not. is_local_block(simulation%domain(1) % bc(f_bc(q)) % b)) cycle
      simulation%domain(1) % bca(simulation%domain(1) % bc(f_bc(q)) % aux) % env_now = env(1:4, kk, nn, q)
    enddo
  end subroutine Set_Env

  !> hydra-MF's stage-by-stage step (MF_Mod_Stages Advance_Stages) for FUSS alone: the values before Begin (row 0: Begin
  !> takes the step's p_w, and a new type-2 run's provisional pass the other three), then those of each stage (row k: the
  !> last hydra-MF wrote for it, after its retries); FUSS's postprocess after the step when FUSS goes on (as hydra-MF's
  !> coupling loop), and once at the end with TODO = 3 (as hydra-MF's end of run)
  subroutine Replay ()
    integer :: nn, kk
    do nn = 1, nst_d
      simulation%domain(1) % dtglobal = dts(nn)
      if (begin_stage) then
        call Set_Env ( 1, nn )
      else
        call Set_Env ( 0, nn )
      endif
      call Shared_Step_Begin ( simulation%domain, No_Op )
      do kk = 1, nrk
        if (freeze) then
          call Set_Env ( 1, nn )
        else
          call Set_Env ( kk, nn )
        endif
        call Shared_Step_Stage ( simulation%domain, kk, No_Op )
      enddo
      call Shared_Step_End ( simulation%domain )
      if (obj_sim_param%TODO <= 2) call FUSS%postprocess( simulation )
    enddo
    obj_sim_param%TODO = 3
    call FUSS%postprocess( simulation )
  end subroutine Replay

end program shared_step_check
