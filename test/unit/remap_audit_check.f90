!> Unit check of the pyrolysis remap's block audit (Remap_Audit) and of the remap's end that stops every rank on its
!> verdict (Remap_Verdicts: Remap_Audit_Stop, then the pair audit), both run through Remap_Audit_Test as the remap runs
!> them, and of its recovery of a cell (Remap_Recover_Cell, with its range test Remap_Energy_Inside), on hand-made
!> states of one block of 2 x 1 x 1 cells whose cell 1 receives through its i-low face, a shared face (101) with a
!> column, and whose cell 2 does not move. The states are a replica of the remap's face sums (cell 1:
!> q_new = (q_old V_old + q_f dV) / V_new); the values were chosen so that the audit's sums differ by a few roundings:
!> - no argument: (0) the recovery of a cell whose energy has a temperature in the table: that temperature, and no
!>   verdict (the audits below would stop on one); (1) a block without reactive solid and without stored gas receiving
!>   both through the face, balanced to round-off, which a tolerance from the block's own content alone (here 0)
!>   refuses; (2) the same face into a block with content, balanced; (3) the energies that have a temperature in the
!>   table, under both gas closures: outside, inside, at the ends of the bracket, a NaN; (4) the wall temperatures a
!>   material has a state at. Prints
!>   RemapAudit: PASS.
!> - "imbalance": the block with content, the energy of cell 1 off by 1e-13 of the block's content: the run stops
!>   (RemapAuditStop); "imbalance0": the block without content, the first mass of cell 1 off by 1e-12 of what crossed
!>   the face (RemapAuditStopZero); "nan": a NaN in that mass (RemapAuditNaN); "recover": the recovery of a cell
!>   whose energy lies above the table: the verdict, the run stops (RemapRecoverStop).
!> - On three ranks (RemapAuditStopMPI, remap_audit_mpi.sh): "auditone", rank 1 with the imbalance and ranks 0 and 2
!>   with the balanced block with content; "handoff", Remap_Audit_Stop given rank 1's verdict alone. Every rank must
!>   stop; a rank that returned goes on to the next collective call, as the step does (the pair audit's reduction).
!> The stop makes a collective call on every rank, so the program starts MPI in a build with MPI.
program remap_audit_check
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use FUSS_Advanced_Types_m, only: FUSS_domain_type
  use FUSS_Config_Types_m,   only: obj_mesh_motion, obj_darcy, obj_pyrolysis
  use FUSS_Mod_MPI,          only: mpi_rank_, mpi_size_, mpi_init_env, mpi_finalize_env, mpi_allreduce_max_r8
  use FUSS_Mod_ALE_Remap,    only: Remap_Common_Setup, Remap_Setup, Remap_Audit_Test, Remap_Audit_Stop, &
                                    Remap_Wall_T_Inside, Remap_Energy_Inside, Remap_Recover_Cell
  implicit none
  integer,  parameter :: R8 = kind(1d0)
  integer,  parameter :: NQ = 7                    ! E, G, p_pg, eta_prev, T_prev, two sub-phase masses (from slot 6)
  integer,  parameter :: NQM0 = 5                  ! the last mass slot of the material without reactions (none)
  real(R8), parameter :: VOLD = 1.6593070326377462d-07, DV = 1.111364894884813d-09
  real(R8), parameter :: E1 = 163939059.7351251d0, E2 = 125343110.17513117d0
  ! the face's carried vector: E, G, p_pg, eta_prev, T_prev, the two masses
  real(R8), parameter :: QF(NQ) = [ 122825862.24071473d0, 1.2357679425472563d0, 1.0d5, 0.0d0, 300.0d0, &
                                     283.8711056904748d0, 97.22494682262132d0 ]
  type(FUSS_domain_type) :: d
  ! SAVE: with ifx 2023.1 and OpenMP an array of a main program without it, once the program passes it to an
  ! assumed-shape dummy argument, is not the array an internal procedure of the program writes (states fills these,
  ! Remap_Audit_Test receives them)
  real(R8), save :: qo(NQ,2,1,1), qn(NQ,2,1,1), qface(3,1), acc(NQ), vnew, x, qc(NQ)
  logical,  save :: mv(2,1,1)
  character(len=16) :: arg
  integer  :: nfail

  nfail = 0
  call mpi_init_env ()
  call get_command_argument ( 1, arg )
  call one_block ()
  obj_mesh_motion%enabled = .false. ; obj_darcy%enabled = .true.
  call Remap_Common_Setup ( d )
  call Remap_Setup ( d, NQ, NQ, NQ )

  select case ( trim(arg) )
    case ( 'imbalance' )
      call states ( .true. )
      qn(1,1,1,1) = qn(1,1,1,1) + 1.0d-13 * ( abs(E1) * VOLD + abs(E2) * VOLD ) / vnew
      call Remap_Audit_Test ( d, 1, NQ, qo, qn, mv, qface )
      call went_on ()
    case ( 'imbalance0' )
      call states ( .false. )
      qn(6,1,1,1) = qn(6,1,1,1) + 1.0d-12 * abs( ( QF(6) + QF(7) ) * DV ) / vnew
      call Remap_Audit_Test ( d, 1, NQ, qo, qn, mv, qface )
      call went_on ()
    case ( 'nan' )
      call states ( .false. )
      qn(6,1,1,1) = ieee_value ( x, ieee_quiet_nan )
      call Remap_Audit_Test ( d, 1, NQ, qo, qn, mv, qface )
      call went_on ()
    case ( 'auditone' )
      call three_ranks ()
      call states ( .true. )
      if ( mpi_rank_ == 1 ) qn(1,1,1,1) = qn(1,1,1,1) + 1.0d-13 * ( abs(E1) * VOLD + abs(E2) * VOLD ) / vnew
      call Remap_Audit_Test ( d, 1, NQ, qo, qn, mv, qface )
      call went_on ()
    case ( 'recover' )
      call material ()
      obj_darcy%enabled = .false.
      qc = 0.0d0 ; qc(1) = 5.0d5                     ! above the table's energy at the bracket's top, 3.99e5
      call Remap_Recover_Cell ( d%blk(1), 1, 1, 1, 1, qc, NQM0, .false., .false., .false. )
      call Remap_Audit_Stop ( )
      call went_on ()
    case ( 'handoff' )
      call three_ranks ()
      call Remap_Audit_Stop ( mpi_rank_ == 1, ' [ERROR] remap conservation: the energy remapped in block 1 '// &
                              'does not balance its block-boundary sweeps' )
      call went_on ()
  end select

  ! (0) the recovery of a cell whose energy has a temperature in the table: T = E / 1000 from T_guess 300 K, and no
  ! verdict (a recorded one would stop the first audit below, through the remap's end)
  call material ()
  obj_darcy%enabled = .false.
  qc = 0.0d0 ; qc(1) = 2.5d5
  call Remap_Recover_Cell ( d%blk(1), 1, 1, 1, 1, qc, NQM0, .false., .false., .false. )
  call check ( abs( d%blk(1)%T(1,1,1) - 250.0d0 ) < 1.0d-6, 'the recovery of an energy inside the table' )
  obj_darcy%enabled = .true.
  ! (1) a block without reactive solid and stored gas receiving both through the shared face; (2) with content
  call states ( .false. )
  call Remap_Audit_Test ( d, 1, NQ, qo, qn, mv, qface )      ! a stop here: no PASS line
  call states ( .true. )
  call Remap_Audit_Test ( d, 1, NQ, qo, qn, mv, qface )
  ! (3) the energies with a temperature in the table: a material of tables 200-400 K, E = 1000 T exactly at every
  ! temperature of the bracket 201-399 K (densities 1, no reaction), so its ends are at 2.01e5 and 3.99e5
  obj_darcy%enabled = .false.                       ! the gas closure of type 1
  call check ( .not. Remap_Energy_Inside ( d%blk(1), 1, 1, 1, 5.0d5 ), 'type 1: an energy above the table' )
  call check ( .not. Remap_Energy_Inside ( d%blk(1), 1, 1, 1, 2.0099d5 ), 'type 1: an energy below the table' )
  call check ( Remap_Energy_Inside ( d%blk(1), 1, 1, 1, 2.5d5 ), 'type 1: an energy inside the table' )
  call check ( Remap_Energy_Inside ( d%blk(1), 1, 1, 1, 2.01d5 ) .and. &
               Remap_Energy_Inside ( d%blk(1), 1, 1, 1, 3.99d5 ), &
               'type 1: the energies at the ends of the bracket' )
  call check ( .not. Remap_Energy_Inside ( d%blk(1), 1, 1, 1, ieee_value ( x, ieee_quiet_nan ) ), 'type 1: a NaN' )
  ! type 2 with stored gas G = eta_st p_pg = 0.1 kg/m3 of h_g = 2000 T: the bracket's ends move to 2.412e5 and 4.788e5,
  ! so an energy inside the type-1 range is outside here and the other way round
  obj_darcy%enabled = .true. ; obj_darcy%quasi_steady = .false.
  d%blk(1)%eta_st = 1.0d-6
  call check ( .not. Remap_Energy_Inside ( d%blk(1), 1, 1, 1, 2.2d5 ), &
               'type 2: an energy below the table (inside type 1)' )
  call check ( Remap_Energy_Inside ( d%blk(1), 1, 1, 1, 4.5d5 ), 'type 2: an energy inside the table (above type 1)' )
  ! type 2 quasi-steady: E = the solid's energy, the stored gas not read
  obj_darcy%quasi_steady = .true.
  call check ( .not. Remap_Energy_Inside ( d%blk(1), 1, 1, 1, 1.0d5 ), &
               'type 2 quasi-steady: an energy below the table' )
  call check ( Remap_Energy_Inside ( d%blk(1), 1, 1, 1, 3.99d5 ), 'type 2 quasi-steady: the bracket''s upper end' )
  obj_darcy%quasi_steady = .false.
  ! (4) the wall temperatures at which the material has a state: its bracket, ends included, no NaN
  call check ( Remap_Wall_T_Inside ( 1, 201.0d0 ) .and. Remap_Wall_T_Inside ( 1, 399.0d0 ) .and. &
               Remap_Wall_T_Inside ( 1, 300.0d0 ), 'a wall temperature inside the bracket' )
  call check ( .not. Remap_Wall_T_Inside ( 1, 200.5d0 ), 'a wall temperature below the bracket' )
  call check ( .not. Remap_Wall_T_Inside ( 1, 399.5d0 ), 'a wall temperature above the bracket' )
  call check ( .not. Remap_Wall_T_Inside ( 1, ieee_value ( x, ieee_quiet_nan ) ), 'a wall temperature that is a NaN' )

  if ( nfail == 0 ) then
    print '(A)', 'RemapAudit: PASS (a block that receives what it does not hold, a block with content, the '// &
                 'energies with a temperature in the table under both closures, the wall temperatures of a state)'
    call mpi_finalize_env ()
  else
    print '(A,I0,A)', 'RemapAudit: FAIL (', nfail, ' check(s))'
    error stop 1
  endif

contains

  !> The block: 2 x 1 x 1 cells, one record (101, the i-low face of cell 1), this rank's; the material array with its
  !> two ghost layers, as the solver allocates it (the audit reads the material of the ghost cell across the face).
  subroutine one_block ()
    d%nb = 1
    d%nbound = 1
    allocate ( d%bc(1) )
    d%bc(1)%type = 101 ; d%bc(1)%b = 1 ; d%bc(1)%bs = 1 ; d%bc(1)%f = 1 ; d%bc(1)%rec = 1
    d%bc(1)%i = 1 ; d%bc(1)%j = 1 ; d%bc(1)%k = 1
    d%n_local_bc = 1
    allocate ( d%local_bc_idx(1) ) ; d%local_bc_idx = 1
    allocate ( d%blk(1) )
    d%blk(1)%dim = [ 2, 1, 1 ]
    allocate ( d%blk(1)%vol(2,1,1), d%blk(1)%vol_old(2,1,1), d%blk(1)%dV_swept(6,2,1,1) )
    allocate ( d%blk(1)%matID(-1:4,-1:3,-1:3) )
    allocate ( d%blk(1)%chi(1,2,1,1), d%blk(1)%p_pg(2,1,1), d%blk(1)%eta_st(2,1,1), d%blk(1)%T(2,1,1) )
    allocate ( d%blk(1)%rho_s(2,1,1), d%blk(1)%cp_s(2,1,1), d%blk(1)%k_s(2,1,1) )
    d%blk(1)%matID = 1.0d0 ; d%blk(1)%chi = 0.0d0 ; d%blk(1)%p_pg = 1.0d5 ; d%blk(1)%eta_st = 0.0d0
    d%blk(1)%T = 300.0d0
  end subroutine one_block

  !> The states of the block: cell 1 receives the face vector QF over DV (the face sums of the remap's first phase,
  !> in their order), cell 2 keeps its own; content: the cells hold reactive solid and stored gas too.
  subroutine states ( content )
    logical, intent(in) :: content
    qo = 0.0d0
    qo(:,1,1,1) = [ E1, 0.0d0, 1.0d5, 0.0d0, 300.0d0, 0.0d0, 0.0d0 ]
    qo(:,2,1,1) = [ E2, 0.0d0, 1.0d5, 0.0d0, 300.0d0, 0.0d0, 0.0d0 ]
    if ( content ) then
      qo(2,1,1,1) = 1.5d0 ; qo(6,1,1,1) = 400.0d0 ; qo(7,1,1,1) = 200.0d0
      qo(2,2,1,1) = 1.4d0 ; qo(6,2,1,1) = 380.0d0 ; qo(7,2,1,1) = 190.0d0
    endif
    vnew = VOLD + DV
    acc = qo(:,1,1,1) * VOLD
    acc = acc + QF * DV
    qn(:,1,1,1) = acc / vnew
    qn(:,2,1,1) = qo(:,2,1,1)
    qface(:,1) = [ QF(1), QF(6) + QF(7), QF(2) ]
    mv = .false. ; mv(1,1,1) = .true.
    d%blk(1)%vol_old = VOLD
    d%blk(1)%vol(1,1,1) = vnew ; d%blk(1)%vol(2,1,1) = VOLD
    d%blk(1)%dV_swept = 0.0d0 ; d%blk(1)%dV_swept(1,1,1,1) = DV
  end subroutine states

  !> One material without reactions (tau = 1): virgin and char tables of 200-400 K with h = 1000 T (cp 1000, k 0.4),
  !> densities 1, a gas
  !> table of one pressure level over the same temperatures with h_g = 2000 T (W and mu 1), porosity 0; the bracket
  !> 201-399 K.
  subroutine material ()
    integer :: Tk
    obj_pyrolysis%nmat = 1 ; obj_pyrolysis%nsub = 0
    allocate ( obj_pyrolysis%mat(1), obj_pyrolysis%mat_sub_offset(0:1), obj_pyrolysis%reac(0) )
    obj_pyrolysis%mat_sub_offset = 0
    obj_pyrolysis%mat(1)%hbar_guard = .true.
    obj_pyrolysis%mat(1)%rho_v = 1.0d0 ; obj_pyrolysis%mat(1)%rho_c = 1.0d0
    obj_pyrolysis%mat(1)%Tlo_s = 200 ; obj_pyrolysis%mat(1)%Thi_s = 400
    obj_pyrolysis%mat(1)%Tlo_g = 200 ; obj_pyrolysis%mat(1)%Thi_g = 400
    obj_pyrolysis%mat(1)%T_brk_lo = 201 ; obj_pyrolysis%mat(1)%T_brk_hi = 399
    obj_pyrolysis%mat(1)%Np = 1
    allocate ( obj_pyrolysis%mat(1)%h_v(200:400), obj_pyrolysis%mat(1)%h_c(200:400) )
    allocate ( obj_pyrolysis%mat(1)%cp_v(200:400), obj_pyrolysis%mat(1)%cp_c(200:400), &
               obj_pyrolysis%mat(1)%k_v(200:400), obj_pyrolysis%mat(1)%k_c(200:400) )
    obj_pyrolysis%mat(1)%cp_v = 1000.0d0 ; obj_pyrolysis%mat(1)%cp_c = 1000.0d0
    obj_pyrolysis%mat(1)%k_v  = 0.4d0    ; obj_pyrolysis%mat(1)%k_c  = 0.4d0
    allocate ( obj_pyrolysis%mat(1)%W_g(200:400,1), obj_pyrolysis%mat(1)%h_g(200:400,1), &
               obj_pyrolysis%mat(1)%mu_g(200:400,1) )
    allocate ( obj_pyrolysis%mat(1)%p_lev(1) ) ; obj_pyrolysis%mat(1)%p_lev = 1.0d5
    obj_pyrolysis%mat(1)%W_g = 1.0d0 ; obj_pyrolysis%mat(1)%mu_g = 1.0d0
    do Tk = 200, 400
      obj_pyrolysis%mat(1)%h_v(Tk)   = 1000.0d0 * Tk
      obj_pyrolysis%mat(1)%h_c(Tk)   = 1000.0d0 * Tk
      obj_pyrolysis%mat(1)%h_g(Tk,1) = 2000.0d0 * Tk
    enddo
  end subroutine material

  subroutine three_ranks ()
    if ( mpi_size_ /= 3 ) then
      print '(A,I0,A)', 'RemapAudit: FAIL (', mpi_size_, ' ranks: this mode runs on 3)'
      error stop 1
    endif
  end subroutine three_ranks

  !> After a stop that did not come: the next collective call of the step, then the FAIL line.
  subroutine went_on ()
    call mpi_allreduce_max_r8 ( 1.0d0, x )
    print '(A,I0,A)', 'RemapAudit: FAIL (rank ', mpi_rank_, ' went on after a verdict that stops the run)'
    error stop 1
  end subroutine went_on

  subroutine check ( cond, what )
    logical,          intent(in) :: cond
    character(len=*), intent(in) :: what
    if ( cond ) return
    nfail = nfail + 1
    print '(A,A)', 'RemapAudit: FAIL ', what
  end subroutine check

end program remap_audit_check
