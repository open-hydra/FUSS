!> The step a coupler drives stage by stage (Shared_Step_Begin, Shared_Step_Stage, Shared_Step_End) is Explicit_Step's:
!> from one set-up, two copies of the domain take the same steps, one by Explicit_Step, the other by the three calls with
!> Explicit_Step's dtglobal, as a coupler gives it. Run in a copy of a time-accurate case whose wall temperature follows a
!> time table (transient/oscillating_Rod), so that a stage taken at another time changes the state. For each step:
!>   - the temperature of every cell, bit for bit
!>   - the time t0 + dt and the iteration counter
!>   - the time and the state that the external function sees at each stage, bit for bit, and the stage times
!>     t0 + c dt (c = 0; 0, 1; 0, 1, 1/2 for euler, RK2, RK3)
!>   - the control of the end of the step (TODO) and the residual of the step
!> Prints every check and exits non-zero if any failed.
module shared_step_record
  use iso_fortran_env, only: R8 => real64
  implicit none
  integer,  parameter :: MAXREC = 8
  integer             :: nrec = 0
  real(R8)            :: rec_time(MAXREC) = 0._R8, rec_sum(MAXREC) = 0._R8
contains

  !> The external function of both paths: the stage time and a sum of the stage's state (one thread)
  subroutine Record ( domain )
    use FUSS_Advanced_Types_m, only: FUSS_domain_type
    type(FUSS_domain_type), intent(inout) :: domain
    integer :: b
    !$omp single
    nrec = nrec + 1
    if (nrec <= MAXREC) then
      rec_time(nrec) = domain % time
      rec_sum(nrec)  = 0._R8
      do b = 1, domain % nb
        rec_sum(nrec) = rec_sum(nrec) + sum(domain % blk(b) % T)
      enddo
    endif
    !$omp end single
  end subroutine Record

end module shared_step_record


program shared_step_check
  use iso_fortran_env,       only: R8 => real64
  use FUSS_Advanced_Types_m, only: FUSS_simulation_type, FUSS_domain_type
  use FUSS_Config_Types_m,   only: obj_sim_param, obj_time_scheme, obj_multigrid
  use FUSS_Procedures_m,     only: FUSS_type
  use FUSS_Mod_Explicit,     only: Explicit_Step, Shared_Step_Begin, Shared_Step_Stage, Shared_Step_End
  use FUSS_Mod_MPI,          only: mpi_init_env, mpi_finalize_env
  use shared_step_record
  implicit none
  integer, parameter :: NSTEP = 4
  real(R8), parameter :: C(3,3) = reshape([0._R8, 0._R8, 0._R8, 0._R8, 1._R8, 0._R8, 0._R8, 1._R8, 0.5_R8], [3,3], &
                                          order=[2,1])
  type(FUSS_type)            :: FUSS
  type(FUSS_simulation_type) :: simulation
  type(FUSS_domain_type), allocatable :: dE(:), dS(:)
  integer  :: n, k, b, nrk, nfail, nA, todoA, itc, itg
  real(R8) :: t0, dt, tA, resA, timeA(MAXREC), sumA(MAXREC)
  logical  :: same
  character(len=8) :: tag

  nfail = 0
  call mpi_init_env()
  obj_sim_param%nthreads = 1
  call FUSS%setup( simulation )
  nrk = obj_time_scheme%n_RK
  write(tag,'(A,I0)') 'n_RK=', nrk
  call check(obj_time_scheme%time_accurate .and. obj_multigrid%MGL == 1 .and. trim(obj_multigrid%cycle) == 'none', &
             'the case is time-accurate, on one grid level ('//trim(tag)//')')

  dE = simulation%domain
  dS = simulation%domain

  do n = 1, NSTEP
    ! Explicit_Step, the counters of the run saved first so that the shared step starts from the same ones
    t0 = dE(1) % time
    itc = obj_sim_param%iter_from_call
    itg = obj_sim_param%iter_general
    nrec = 0
    call Explicit_Step ( dE, Record )
    nA = nrec; timeA = rec_time; sumA = rec_sum
    dt = dE(1) % dtglobal; tA = dE(1) % time; todoA = obj_sim_param%TODO; resA = obj_sim_param%residuotot
    obj_sim_param%iter_from_call = itc
    obj_sim_param%iter_general   = itg

    ! The same step by the three calls, with Explicit_Step's step
    nrec = 0
    dS(1) % dtglobal = dt
    call Shared_Step_Begin ( dS )
    do k = 1, nrk
      call Shared_Step_Stage ( dS, k, Record )
    enddo
    call Shared_Step_End ( dS )

    write(tag,'(A,I0)') 'step ', n
    same = .true.
    do b = 1, dE(1) % nb
      same = same .and. all(dE(1) % blk(b) % T == dS(1) % blk(b) % T)
    enddo
    call check(same, trim(tag)//': the temperature of every cell, bit for bit')
    call check(dS(1) % time == tA .and. tA == t0 + dt .and. dS(1) % iter == dE(1) % iter, &
               trim(tag)//': the time t0 + dt and the iteration counter')
    call check(nA == nrk .and. nrec == nrk, trim(tag)//': the external function once per stage')
    call check(all(rec_time(1:nrk) == timeA(1:nrk)) .and. all(rec_sum(1:nrk) == sumA(1:nrk)), &
               trim(tag)//': each stage at the time and the state of Explicit_Step''s, bit for bit')
    call check(all(rec_time(1:nrk) == t0 + C(nrk,1:nrk)*dt), trim(tag)//': the stage times t0 + c dt')
    call check(obj_sim_param%TODO == todoA .and. obj_sim_param%residuotot == resA, &
               trim(tag)//': the control of the end of the step and the residual')
    if (n == 1 .and. nrk > 1) call check(any(sumA(2:nrk) /= sumA(1)), trim(tag)//': the stages see different states')
  enddo

  call mpi_finalize_env()
  if (nfail > 0) error stop 1
  write(*,'(A)') ' shared_step_check: all passed'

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

end program shared_step_check
