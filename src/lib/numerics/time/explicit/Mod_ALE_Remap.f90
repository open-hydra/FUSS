!>@brief Conservative remap of the state onto the moved mesh (ALE).
!>
!> WHY A REMAP RATHER THAN AN EXTRA TERM IN THE RK STAGES
!> -----------------------------------------------------
!> The mesh moves ONCE per time step, but a Runge-Kutta step evaluates its
!> residual once per STAGE. Folding the swept-volume flux and the cell-volume
!> change into the stage residual therefore applies a per-step quantity three
!> times, each with a different RK weight and a different intermediate state.
!>
!> That was measured, not guessed: with the terms inside the RK stages, global
!> energy was off by 5.7e-4 relative and -- the diagnostic that settles it --
!> the error did NOT shrink when dt was halved or quartered at fixed end time
!> (5.678e-4, 5.719e-4, 5.740e-4). A temporal-consistency artifact would have
!> converged; a constant error means the accounting itself is wrong.
!>
!> Splitting the two operations fixes it exactly:
!>
!>   1. REMAP (here). Transfer the state from the old mesh to the new one:
!>
!>        q_new = [ q_old * V_old  +  sum_f q_f * dV_swept(f) ] / V_new
!>
!>      applied ONCE per step, outside the RK stages (first order in dt, which
!>      is O(h^2) on a refinement at fixed vnn: dt is the diffusion limit).
!>
!>   2. CONDUCT. The ordinary static-mesh Runge-Kutta step, on the new mesh,
!>      completely unchanged. This is why Lib_Newstate needs no ALE branch.
!>
!> THE FACE VALUE
!>
!>   q_f is the donor cell's limited linear reconstruction integrated over the
!>   swept slab: the donor D is the cell the face moves into (chosen on the
!>   sign of dV), and with r = |dV| / V_D^old the fraction of D swept,
!>
!>        q_f = q_D + s (1 - r)/2 delta_D ,   s = +1 at D's high face, -1 low,
!>
!>   delta_D the van Leer limited change across D along the face's grid line,
!>   in the volume coordinate (neighbour differences per unit old volume,
!>   times V_D: exact for a field linear in the volume coordinate, as on a
!>   line of cells of constant section; second order where the section
!>   varies). The PRIMITIVE
!>   state is reconstructed (T; under pyrolysis T, chi, p_pg, eta_st,
!>   eta_prev, T_prev) and the carried face values are built from it, so a
!>   ratio of carried quantities (eta_st = G / p, T of E and the masses) stays
!>   bounded. A face shared by two blocks (101, 201) is reconstructed as an
!>   interior face from the neighbour's two cells along the face normal, at t_n
!>   (legacy: the ghost layers Fill_Ghost_Cell fills before the call;
!>   pyrolysis: Fill_Conn_W, T, chi and p_pg into the ghost cells and the gas
!>   histories into a row of the face, at the receding blocks' faces only), and
!>   the start geometry's ghost volumes, so both blocks form one face value, to
!>   round-off: the values are bit copies of the neighbour's cells, but a cell's
!>   old volume is the block's own on one side and its ghost cell's on the
!>   other, two formulas (the pair audit checks the sums under pyrolysis).
!>   In the pyrolysis remap a shared face between two materials (the cell next
!>   to it and the partner's first cell hold two matIDs) is any other block face
!>   instead, whether or not the partner recedes: the slope of the cell next to
!>   it along the face normal is 0 (first order in that cell) and each side's
!>   sweep carries the side's own state, since a donor's masses fill its own
!>   material's slots only; nothing passes through such a face from one block
!>   to the other, so mass and energy are not conserved across it where it
!>   sweeps a volume (a notice at set-up names it). The conduction remap
!>   reconstructs T across it and carries the donor's enthalpy, conserved.
!>   A wall face (301-307) carries the wall's own state both ways (a 306
!>   face under type 2: T_w of t_n with the env's p_w, which Step_Open sets
!>   for t^(n+1) before the remap):
!>   its T_w (302: the set value; 306/307: the last balance's; a flux wall:
!>   the face temperature of its balance), and the wall cell's slope sees the
!>   wall through the ghost 2 T_w - T. A T_w the properties table cannot
!>   evaluate (outside [Tmin, Tmax)) is replaced by the cell's own temperature,
!>   with one notice by each process; the ghost keeps 2 T_w - T, since the
!>   clip keeps the wall cell's value at its other face between the cell and
!>   its neighbour, two cell values, so the table is never read outside it.
!>
!>   ORDER. Second order in the max norm where the reconstructed fields are
!>   monotone along the swept lines, or something diffuses them (conduction
!>   the temperature, the Darcy flow the gas): a replica of the scheme and the
!>   exact-solution gates (receding, receding_wave, linear_deform). At a
!>   smooth extremum of a field nothing diffuses, the limiter sets the slope
!>   to 0 as at any extremum: first order in the max norm there, second order
!>   in the mean (the gate seam_order's second leg, with the gas held still).
!>
!> PROPERTIES
!>
!>   Exactly conservative (the pyrolysis remap: but across a shared face between
!>   two materials, above). Summing over cells, sum(V_new q_new) = sum(V_old
!>   q_old) + sum_cells sum_f q_f dV. Two cells sharing a face see equal and
!>   opposite dV (verified in test_morph_block to 2.4e-15) and, because the
!>   donor is selected on the SIGN of dV and both compute its reconstruction
!>   from the same values, they use the same q_f to round-off. The double sum
!>   therefore telescopes to zero over interior faces.
!>
!>   Free-stream preserving. For uniform q every slope is 0, q_f = q, and the
!>   bracket is q*(V_old + (V_new - V_old)) = q*V_new by the discrete GCL.
!>
!>   Inert when the mesh does not move: a cell whose six dV are 0 and whose
!>   volume did not change is skipped and keeps its state bit for bit.
module FUSS_Mod_ALE_Remap
  use FUSS_Mod_MPI, only: fuss_abort_in_thread
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Remap_State_ALE, Remap_Pyrolysis_ALE
  public :: Remap_Columns_Setup, Remap_Column_Count, Remap_Common_Setup, Remap_Map_Count, Remap_Table_T_Inside
  public :: Remap_Setup, Remap_Rows_Setup, Remap_Row_Count, Remap_Audit_Stop, Remap_Wall_T_Inside, Remap_Row_Of
  public :: Remap_Audit_Test, Remap_Energy_Inside, Remap_Recover_Cell

  ! ---- the pyrolysis remap: fixed slots of the
  ! per-cell remapped vector -- energy E, stored gas G (quasi-steady: the
  ! carry C), the intensive p_pg, eta_prev, T_prev, then the nsub sub-phase
  ! masses. Type 1 uses QE and the masses only. With time-scheme = tr-bdf2: p_prev and eta_st_prev in the two
  ! slots after the masses, QPP = nqm + 1 and QESP = nqm + 2 (nqm = QM - 1 + nsub, the last mass): every slice that
  ! means the masses ends at nqm, never at nq (Convert_Chi_From/To, Remap_Audit, the swept-out solid M_abl).
  integer, parameter :: QE = 1, QG = 2, QP = 3, QEP = 4, QTP = 5, QM = 6
  integer, parameter :: MAXSUB = 64                  ! sub-phases the fixed-size work vectors hold
  real(R8), allocatable, save :: qo(:,:,:,:), qn(:,:,:,:), qwall(:,:)
  logical,  allocatable, save :: moved(:,:,:)
  ! ---- the reconstruction
  !> per bc record, its column in the remaps' per-face work arrays (Remap_Columns_Setup): the walls (301-307) of this
  !> rank's blocks first (twall; the pyrolysis remap's qwall, wwall and qface), then its shared faces (qface only); 0
  !> for any other record; nwall and ncol count the two
  integer, allocatable, save :: lrec(:)
  integer, save :: nwall = 0, ncol = 0
  !> the primitive wall vector of every wall face of this rank, by lrec (T_w, the cell's chi, p_w of a 306 face, the
  !> cell's rest)
  real(R8), allocatable, save :: wwall(:,:)
  !> per bc record of this rank, by lrec, the carried values its face used in this step's remap (E, the total reactive
  !> mass, G), for the per-block audit and the pair audit (written by the record's own cell only)
  real(R8), allocatable, save :: qface(:,:)
  !> the pair audit: sum over this rank's connection records of qface dV, and the audit scales
  real(R8), save :: conn_acc(3) = 0.0d0, scale_acc(3) = 0.0d0
  !> the boundary's own temperature of every wall face (301-307) of this rank at t_n (Wall_States), by lrec; -1 elsewhere
  real(R8), allocatable, save :: twall(:)
  !> a wall temperature the properties table cannot evaluate was met by the conduction remap (Wall_Table_Fallback): its
  !> notice is printed once by each process
  logical, save :: table_note = .false.
  !> the partner's gas histories at the shared faces (101, 201) of this rank's receding blocks, filled at t_n by
  !> Fill_Conn_W: hrow(1:nh, g, r) holds eta_st, eta_prev, T_prev (tr-bdf2: also p_prev, eta_st_prev) of the partner's
  !> cell of layer g (1, 2) of row r; crow(bc%aux) is the row of a shared face of this rank (by its row of the
  !> connections' table, domain%bcc), 0 for a face of a block that does not move. Allocated by Remap_Rows_Setup only
  !> where such a face exists (nrow > 0).
  real(R8), allocatable, save :: hrow(:,:,:)
  integer,  allocatable, save :: crow(:)
  integer,  save :: nrow = 0, nh = 0
  !> the rows of every rank, reduced once by the first pair audit after Remap_Rows_Setup (-1 until then)
  integer,  save :: nrow_all = -1
  !> this rank's verdict in this remap: a block that does not balance (Remap_Audit) or a cell whose remapped energy
  !> has no temperature in its material's table (the recovery), and the first such line, for the stop every rank
  !> takes part in (Remap_Audit_Stop); set once, the run then stops
  logical,            save :: audit_bad = .false.
  character(len=200), save :: audit_line = ''
  !> a wall temperature outside its material's range was met (Wall_Q): its notice is printed once by each process
  logical,            save :: wall_note = .false.
  !> the values of the partners' cells on other ranks during Fill_Conn_W (gc nw per entry; freed after the exchange)
  real(R8), allocatable, save :: wsend(:,:), wrecv(:,:)
  !> per block of this rank and block face that holds records of this rank, the bc index of each cell of the face by
  !> its two tangential indices (0: none); no map for a face without such a record (the k faces of a 2-D block)
  type :: facemap_t
    integer, allocatable :: idx(:,:)
  end type facemap_t
  type :: blkmap_t
    type(facemap_t) :: f(6)
  end type blkmap_t
  type(blkmap_t), allocatable, save :: bmap(:)

contains

  !> Conservative transfer of the state onto the moved mesh.
  !>
  !> Call ONCE per time step, after the mesh has moved and before Copy_State,
  !> from inside an OpenMP parallel region (it uses `!$omp do`).
  !>
  !> The ghost temperatures must already be those of t_n (Fill_Ghost_Cell, just
  !> before): a connection's ghosts are the other block's cells, a wall's
  !> 2 T_w - T, any other face's the mirrored cell. The face values are the
  !> donor's reconstruction (module header); a wall face carries the wall's own
  !> T_w both ways (Wall_States; a receding 306 face: the T_w of its last
  !> balance, the cell's own before any balance). A T_w the properties table
  !> cannot evaluate is replaced by the cell's own temperature before the
  !> passes (Wall_Table_Fallback, one notice by each process).
  subroutine Remap_State_ALE ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_mesh_motion, obj_table
    use FUSS_Lib_Solid,      only: co_H, co_T
    use FUSS_Mod_MPI,        only: is_local_block, fuss_abort_in_thread
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: i, j, k, b, f, d, sf, ib
    real(R8) :: h, h_f, hsum, dV, vnew, vold, r, fac, T_f, sl
    real(R8) :: Tm, Tc, Tp, vm, vc, vp, mm, mc, mp
    logical  :: ghostmean

    if ( .not. obj_mesh_motion%enabled ) return

    !$omp single
    call Remap_Common_Setup ( domain )
    !$omp end single

    ! the boundary's own temperature of every wall face, at t_n (an omp do: every thread)
    call Wall_States ( domain )
    ! a T_w the properties table cannot evaluate: the face carries the cell's own temperature, with one notice by each
    ! process. One thread, after the barrier that ends Wall_States' loop; the barrier that ends the single construct
    ! holds every thread until twall is final (the passes below only read it)
    !$omp single
    call Wall_Table_Fallback ( domain )
    !$omp end single

    ! TEST ONLY remap-no-reconstruction: every slope 0, the donor's mean (first order; the red control)
    fac = 0.5d0
    if ( obj_mesh_motion%remap_no_reconstruction ) fac = 0.0d0

    do b = 1, domain%nb
      if (.not. is_local_block(b)) cycle

      ! PASS 1 -- the remapped volumetric enthalpy of every moved cell, parked
      ! in TO. Reading T and writing TO keeps every cell's donor lookup on the
      ! SAME pre-remap state; writing T in place here would let a cell see its
      ! neighbour's already-remapped value, the two sides of a face would
      ! disagree on the face value, and conservation would break.
      ! (TO is free: Copy_State overwrites it immediately after this routine.)
      !$omp do collapse(3) schedule(static) &
      !$omp&   private(i,j,k,f,d,sf,ib,h,h_f,hsum,dV,vnew,vold,r,T_f,sl,Tm,Tc,Tp,vm,vc,vp,mm,mc,mp,ghostmean)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)

        vnew = domain%blk(b)%vol(i,j,k)
        vold = domain%blk(b)%vol_old(i,j,k)
        moved(i,j,k) = any( domain%blk(b)%dV_swept(1:6,i,j,k) /= 0.0d0 ) .or. ( vnew /= vold )
        if ( .not. moved(i,j,k) ) cycle

        call co_H( domain%blk(b)%matID(i,j,k), domain%blk(b)%T(i,j,k), h )
        hsum = h * vold

        do f = 1, 6
          dV = domain%blk(b)%dV_swept(f,i,j,k)
          if ( dV == 0.0d0 ) cycle
          d  = ( f + 1 ) / 2
          sf = 2 * mod( f + 1, 2 ) - 1                 ! -1: a low face (odd f), +1: a high face
          ib = Face_Record ( b, domain%blk(b)%dim, i, j, k, d, sf )

          if ( ib > 0 ) then
            if ( domain%bc(ib)%type >= 301 .and. domain%bc(ib)%type <= 307 ) then
              ! a wall: its own temperature, swept in or out
              call co_H( domain%blk(b)%matID(i,j,k), twall(lrec(ib)), h_f )
              hsum = hsum + h_f * dV
              cycle
            endif
          endif

          if ( dV > 0.0d0 ) then
            ! Face swept outward: the volume gained used to belong to the cell
            ! across the face (the donor, sf away; the face is its side -sf).
            call Line_T ( domain, b, i, j, k, d, sf, Tc, mc, vc )
            ghostmean = ( ib < 0 )                     ! a null face (no record)
            if ( ib > 0 ) ghostmean = ( domain%bc(ib)%type /= 101 )
            if ( ghostmean ) then
              T_f = Tc                                 ! symmetry, null, chimera, coupled: the ghost's mean
            else
              call Line_T ( domain, b, i, j, k, d, sf - 1, Tm, mm, vm )
              call Line_T ( domain, b, i, j, k, d, sf + 1, Tp, mp, vp )
              sl  = Recon_Slope ( Tm, Tc, Tp, vm, vc, vp )
              r   = dV / vc
              T_f = Tc - sf * fac * ( 1.0d0 - r ) * sl
            endif
            call co_H( mc, T_f, h_f )
          else
            ! Face swept inward: this cell loses volume, carrying its own
            ! reconstruction over the slab it loses (the face is its side sf).
            call Line_T ( domain, b, i, j, k, d, -1, Tm, mm, vm )
            call Line_T ( domain, b, i, j, k, d,  1, Tp, mp, vp )
            sl  = Recon_Slope ( Tm, domain%blk(b)%T(i,j,k), Tp, vm, vold, vp )
            r   = -dV / vold
            T_f = domain%blk(b)%T(i,j,k) + sf * fac * ( 1.0d0 - r ) * sl
            call co_H( domain%blk(b)%matID(i,j,k), T_f, h_f )
          endif

          hsum = hsum + h_f * dV
        enddo

        domain%blk(b)%TO(i,j,k) = hsum / vnew

      enddo; enddo; enddo
      !$omp end do

      ! PASS 2 -- convert back to temperature (the moved cells).
      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        if ( .not. moved(i,j,k) ) cycle
        call co_T( domain%blk(b)%matID(i,j,k), domain%blk(b)%TO(i,j,k), &
                   domain%blk(b)%T(i,j,k) )
        ! co_T extrapolates an enthalpy outside the table (upstream f3401c5) and leaves the stop to
        ! Check_And_Fix_State, which the stages reach only after reading co_Kappa(T): stop here, as
        ! co_T did before (exit code 1; the master stops the run after the parallel region, and until
        ! then T is the table's edge, so the lookups of the rest of the step stay inside it)
        if ( isnan(domain%blk(b)%T(i,j,k)) .or. domain%blk(b)%T(i,j,k) <  real(obj_table%Tmin, R8) &
                                           .or. domain%blk(b)%T(i,j,k) >= real(obj_table%Tmax, R8) ) then
          write(*,'(A,4I6,ES24.15)') ' [ERROR] remapped enthalpy outside the properties table: b, i, j, k, h = ', &
            b, i, j, k, domain%blk(b)%TO(i,j,k)
          call fuss_abort_in_thread ( 1, can_continue = .true. )
          if ( domain%blk(b)%T(i,j,k) >= real(obj_table%Tmax, R8) ) then
            domain%blk(b)%T(i,j,k) = real(obj_table%Tmax - 1, R8)
          else
            domain%blk(b)%T(i,j,k) = real(obj_table%Tmin, R8)
          endif
        endif
      enddo; enddo; enddo
      !$omp end do

    enddo

  end subroutine Remap_State_ALE


  !> The pyrolysis state onto the moved mesh (phases 1-2;
  !> phase 0, the T^(n-1) shift, is Darcy_Shift_History before the call).
  !> Inside the parallel region, once per step, before Copy_State; law =
  !> nodeshift only (Check_Pyrolysis_Compatibility guard 6).
  !>
  !> First the partners' cells across every face shared by two blocks (101,
  !> 201) of a receding block, at t_n (Fill_Conn_W): T, chi and (type 2) p_pg
  !> into the ghost cells, eta_st, eta_prev, T_prev (tr-bdf2: p_prev,
  !> eta_st_prev) into the face's row; nothing else is written, and every
  !> ghost cell it writes is written again by the next fill of its field
  !> before any other reader: the stages', the pressure solve's.
  !>
  !> Phase 1 evaluates the remapped vector of every MOVED cell from the
  !> pre-remap state only: q_new = [q_old V_old + sum_f q_f dV_f] / V_new.
  !> Through an interior face AND a shared face q_f is built from the donor's
  !> reconstructed PRIMITIVE vector w = (T, chi, and under type 2 p_pg,
  !> eta_st, eta_prev, T_prev; module header): E_f = E(T_f, chi_f,
  !> ...), the masses eps_rho_F (1 - chi_f), G_f = eta_st,f p_f (quasi-steady:
  !> the carry (eta_st,f - eta_prev,f) p_f), p_f, eta_prev,f, T_prev,f; across
  !> a shared face the donor and its stencil are the neighbour's cells (Conn_W:
  !> the ghost cells and the face's row, the start geometry's ghost volumes in
  !> vol_old), so the two blocks form one face value, to round-off. Through a wall face
  !> (301-307), in or out, the WALL vector:
  !> the cell's masses and histories with E taken at the wall's
  !> T_w (t_n's) and p_w (306: the env's value at t^(n+1), which Step_Open sets
  !> before the remap; the cell's p elsewhere), the stored gas eta_st p_w; the
  !> wall cell's slopes see the wall through 2 w_wall - w. Through any other
  !> block face, and through a shared face between two materials (Material_Face:
  !> the cell next to it and the partner's first cell hold two matIDs, whether
  !> or not the partner recedes), the cell's own vector (a zero slope): nothing
  !> passes from one block to the other through such a face, so mass and energy
  !> are not conserved across it where it sweeps a volume (a notice at set-up,
  !> Check_Ablation_BC_Topology), and the pair audit leaves it out. TEST ONLY
  !> remap-no-reconstruction: every slope 0 and the cell's own vector through
  !> a shared face, the rule before the second-order remap, which the pair audit
  !> refuses where a shared face sweeps a volume. A cell whose six dV_swept
  !> are exactly 0 and whose volume did not change is skipped and keeps its
  !> state bit for bit. Phase 2 recovers, in this order: chi from the masses,
  !> p_pg, eta_prev, T_prev, eta_st = G/p_pg (quasi-steady eta_prev +
  !> C/p_pg), T last (one bracketed Newton), then the solid caches. A cell
  !> whose remapped energy has no temperature in its table is recorded, as a
  !> block that does not balance, and every rank stops after the block loop.
  !>
  !> Between the phases, single-threaded and in the fixed order (k, j, i,
  !> face), the conservation audit of each block; after every
  !> block, the pair audit of the shared faces: Remap_Audit,
  !> Remap_Pair_Audit.
  subroutine Remap_Pyrolysis_ALE ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_pyrolysis, obj_darcy, obj_mesh_motion
    use FUSS_Mod_Pyrolysis,  only: Convert_T_To, Convert_Chi_To
    use FUSS_Lib_Pyrolysis,  only: Energy_Of, Energy_Of2
    use FUSS_Mod_MPI,        only: is_local_block
    use FUSS_Global_m,       only: gc
    use FUSS_Parameters_m,   only: guide
    use FUSS_Mod_Recession,  only: recede_dir
    use FUSS_Mod_GhostExchange, only: entry_send_count, entry_recv_count, entry_send_cell, entry_recv_cell, &
                                      exchange_entry_values, TAG_REMAP_W
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, i, j, k, f, d, sf, n, nq, nw, nsub, ib, nqm, QPP, QESP
    real(R8) :: acc(QM + 1 + MAXSUB), qup(QM + 1 + MAXSUB)
    real(R8) :: wf(7 + MAXSUB), wc(7 + MAXSUB), wm(7 + MAXSUB), wp(7 + MAXSUB)
    real(R8) :: dV, vnew, vold, vm, vc, vp, mm, mc, mp, r, fac
    logical  :: type2, qs, wallf, own_conn, trh

    nsub  = obj_pyrolysis%nsub
    nqm   = QM - 1 + nsub
    nq    = nqm
    trh   = obj_darcy%trbdf2
    if ( trh ) nq = nqm + 2
    QPP   = nqm + 1 ; QESP = nqm + 2
    type2 = obj_darcy%enabled
    qs    = type2 .and. obj_darcy%quasi_steady
    nw    = 1 + nsub
    if ( type2 ) nw = 5 + nsub
    if ( trh ) nw = 7 + nsub
    ! TEST ONLY remap-no-reconstruction: every slope 0 and the own vector through a shared face (the red control)
    fac = 0.5d0
    own_conn = obj_mesh_motion%remap_no_reconstruction
    if ( own_conn ) fac = 0.0d0

    !$omp single
    call Remap_Common_Setup ( domain )
    call Remap_Setup ( domain, nq, nqm, nw )
    conn_acc  = 0.0d0
    scale_acc = 0.0d0
    !$omp end single

    ! the partners' cells through the shared faces of the receding blocks, at t_n (an omp do; MPI on the master)
    call Fill_Conn_W ( )

    ! the boundary's own temperature of every wall face, at t_n (an omp do: every thread)
    call Wall_States ( domain )

    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      ! The block is named in full, domain%blk(b), inside the worksharing constructs below and not through an
      ! ASSOCIATE name: ifx (2023.1, 2024.1.0) with OpenMP takes an associate name established outside an orphaned
      ! construct to designate an undefined object inside it (OpenMP predetermines such a name shared).

      ! PHASE 1a -- the pre-remap carried vector of every cell
      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        call State_To_Q ( domain%blk(b), i, j, k, qo(1:nq,i,j,k) )
      enddo ; enddo ; enddo
      !$omp end do

      ! the wall vectors of every wall face of this block
      !$omp single
      do ib = 1, domain%nbound
        if ( domain%bc(ib)%b /= b ) cycle
        if ( domain%bc(ib)%type < 301 .or. domain%bc(ib)%type > 307 ) cycle
        call Wall_Q ( domain%blk(b), domain%bc(ib), twall(lrec(ib)), qwall(1:nq,lrec(ib)), wwall(1:nw,lrec(ib)) )
      enddo
      !$omp end single

      ! PHASE 1b -- the face sums of the moved cells
      !$omp do collapse(3) schedule(static) private(i,j,k,f,d,sf,n,ib,acc,qup,wf,wc,wm,wp,dV,vnew,vold,vm,vc,vp,mm,mc,mp,r,wallf)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        vnew = domain%blk(b)%vol(i,j,k)
        vold = domain%blk(b)%vol_old(i,j,k)
        moved(i,j,k) = any( domain%blk(b)%dV_swept(1:6,i,j,k) /= 0.0d0 ) .or. ( vnew /= vold )
        if ( .not. moved(i,j,k) ) cycle
        acc(1:nq) = qo(1:nq,i,j,k) * vold
        do f = 1, 6
          dV = domain%blk(b)%dV_swept(f,i,j,k)
          if ( dV == 0.0d0 ) cycle
          d  = ( f + 1 ) / 2
          sf = 2 * mod( f + 1, 2 ) - 1               ! -1: a low face (odd f), +1: a high face
          ib = Face_Record ( b, domain%blk(b)%dim, i, j, k, d, sf )
          wallf = .false.
          if ( ib > 0 ) wallf = domain%bc(ib)%type >= 301 .and. domain%bc(ib)%type <= 307
          if ( wallf ) then
            qup(1:nq) = qwall(1:nq,lrec(ib))         ! a wall: its own state, in or out
          elseif ( dV > 0.0d0 ) then
            ! inflow: the donor is the cell across the face (of the block, a shared face's neighbour, or the mirrored
            ! cell), the face its side -sf
            call W_Line ( i, j, k, d, sf,     wc, mc, vc )
            call W_Line ( i, j, k, d, sf - 1, wm, mm, vm )
            call W_Line ( i, j, k, d, sf + 1, wp, mp, vp )
            r = dV / vc
            do n = 1, nw
              wf(n) = wc(n) - sf * fac * ( 1.0d0 - r ) * Recon_Slope ( wm(n), wc(n), wp(n), vm, vc, vp )
            enddo
            call W_To_Q ( nint( mc ), wf, qup )
          else
            ! outflow: the cell's own reconstruction over the slab it loses (the face is its side sf)
            call State_To_W ( domain%blk(b), i, j, k, wc )
            call W_Line ( i, j, k, d, -1, wm, mm, vm )
            call W_Line ( i, j, k, d,  1, wp, mp, vp )
            r = -dV / vold
            do n = 1, nw
              wf(n) = wc(n) + sf * fac * ( 1.0d0 - r ) * Recon_Slope ( wm(n), wc(n), wp(n), vm, vold, vp )
            enddo
            call W_To_Q ( nint( domain%blk(b)%matID(i,j,k) ), wf, qup )
          endif
          acc(1:nq) = acc(1:nq) + qup(1:nq) * dV
          if ( ib > 0 ) then
            if ( lrec(ib) > 0 ) qface(1:3,lrec(ib)) = [ qup(QE), sum( qup(QM:nqm) ), qup(QG) ]
          endif
        enddo
        qn(1:nq,i,j,k) = acc(1:nq) / vnew
      enddo ; enddo ; enddo
      !$omp end do

      ! the conservation audit and the swept-out totals (serial, fixed order)
      !$omp single
      call Remap_Audit ( domain, b, nqm )   ! the masses are its slices QM:nqm (the tr-bdf2 slots follow)
      !$omp end single
      ! a block that does not balance, or a cell of an earlier block without a temperature: the blocks left are not
      ! recovered and every rank stops after the loop. The verdict is written in the single construct above or in
      ! the recovery's critical section below; every thread reads it after the construct's barrier, and the barrier
      ! after the test holds the recovery's writes until every thread has read it, so all threads leave together or
      ! none. The loop makes no MPI call: a rank that leaves it early meets the others at Remap_Audit_Stop.
      if ( audit_bad ) exit
      !$omp barrier

      ! PHASE 2 -- recovery of the moved cells, in the fixed order
      !$omp do collapse(3) schedule(static) private(i,j,k)
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        if ( .not. moved(i,j,k) ) cycle
        call Remap_Recover_Cell ( domain%blk(b), b, i, j, k, qn(:,i,j,k), nqm, type2, qs, trh )
      enddo ; enddo ; enddo
      !$omp end do

    enddo

    ! the verdict of every rank's blocks, one stop for every rank when one failed, then the pair audit of the shared
    ! faces (Remap_Verdicts). Every rank arrives here once per remap: the call of the remap depends on input switches
    ! only, and a rank without a receding block, or without a block, runs the loop without a moved cell (or not at
    ! all) and records nothing
    call Remap_Verdicts ( )

  contains

    !> The pre-remap vector of cell (i, j, k): energy, masses and (type 2) the gas state.
    subroutine State_To_Q ( bk, ic, jc, kc, q )
      type(FUSS_block_type), intent(inout) :: bk
      integer,  intent(in)  :: ic, jc, kc
      real(R8), intent(out) :: q(:)
      q = 0.0d0
      call Convert_Chi_To ( bk, ic, jc, kc, q(QM:nqm) )
      call Convert_T_To   ( bk, ic, jc, kc, q(QE:QE) )
      if ( type2 ) then
        q(QP)  = bk%p_pg(ic,jc,kc)
        q(QEP) = bk%eta_prev(ic,jc,kc)
        q(QTP) = bk%T_prev(ic,jc,kc)
        if ( trh ) then
          q(QPP)  = bk%p_prev(ic,jc,kc)
          q(QESP) = bk%eta_st_prev(ic,jc,kc)
        endif
        if ( qs ) then
          q(QG) = ( bk%eta_st(ic,jc,kc) - bk%eta_prev(ic,jc,kc) ) * bk%p_pg(ic,jc,kc)
        else
          q(QG) = bk%eta_st(ic,jc,kc) * bk%p_pg(ic,jc,kc)
        endif
      endif
    end subroutine State_To_Q

    !> The primitive vector of cell (i, j, k) of bk, a cell of the block or a ghost cell (the six fields carry ghost
    !> layers): T, chi(1:nsub), and (type 2) p_pg, eta_st, eta_prev, T_prev.
    subroutine State_To_W ( bk, ic, jc, kc, w )
      type(FUSS_block_type), intent(in) :: bk
      integer,  intent(in)  :: ic, jc, kc
      real(R8), intent(out) :: w(:)
      w(1)        = bk%T(ic,jc,kc)
      w(2:1+nsub) = bk%chi(1:nsub,ic,jc,kc)
      if ( type2 ) then
        w(nsub+2) = bk%p_pg(ic,jc,kc)
        w(nsub+3) = bk%eta_st(ic,jc,kc)
        w(nsub+4) = bk%eta_prev(ic,jc,kc)
        w(nsub+5) = bk%T_prev(ic,jc,kc)
        if ( trh ) then
          w(nsub+6) = bk%p_prev(ic,jc,kc)
          w(nsub+7) = bk%eta_st_prev(ic,jc,kc)
        endif
      endif
    end subroutine State_To_W

    !> The carried vector of the primitive face state w of material mm, by the formulas of State_To_Q (so that
    !> W_To_Q of a cell's own w is its qo bit for bit).
    subroutine W_To_Q ( mm, w, q )
      integer,  intent(in)  :: mm
      real(R8), intent(in)  :: w(:)
      real(R8), intent(out) :: q(:)
      integer  :: rr
      real(R8) :: G
      q(1:nq) = 0.0d0
      do rr = obj_pyrolysis%mat_sub_offset(mm-1) + 1, obj_pyrolysis%mat_sub_offset(mm)
        q(QM-1+rr) = obj_pyrolysis%reac(rr)%eps_rho_F * ( 1.0d0 - w(1+rr) )
      enddo
      if ( type2 ) then
        G = w(nsub+3) * w(nsub+2)
        q(QE)  = Energy_Of2( mm, w(1), w(2:1+nsub), w(nsub+2), G )
        q(QP)  = w(nsub+2)
        q(QEP) = w(nsub+4)
        q(QTP) = w(nsub+5)
        if ( trh ) then
          q(QPP)  = w(nsub+6)
          q(QESP) = w(nsub+7)
        endif
        if ( qs ) then
          q(QG) = ( w(nsub+3) - w(nsub+4) ) * w(nsub+2)
        else
          q(QG) = G
        endif
      else
        q(QE) = Energy_Of( mm, w(1), w(2:1+nsub), obj_pyrolysis%p_gas )
      endif
    end subroutine W_To_Q

    !> The primitive vector, material and old volume of the cell mo steps (|mo| <= 2) from cell (ic, jc, kc) of block
    !> b along direction dd: a cell of the block, or the ghost of layer g beyond a block face -- across a shared face
    !> (101, 201) the neighbour's cell the fill copied (Conn_W), with the start geometry's ghost volume in vol_old (TEST ONLY
    !> remap-no-reconstruction: the mirrored cell, the rule before the second-order remap); at a wall (301-307) 2 w_wall - w of the
    !> mirrored cell (the wall at the half cell: T_w, the cell's chi, p_w of a 306 face); at any other face the mirrored
    !> cell itself (a zero difference: the slope there is 0, the face carries the cell's own state). A shared face
    !> between two materials (Material_Face: the cell next to it and the partner's first cell) is any other face, for
    !> both layers and whether or not the partner recedes: the slope of the cell next to it along dd is 0 (first order
    !> in that cell) and each side's sweep carries its own state, so nothing passes from one block to the other (a
    !> donor's masses would fill its own material's slots, W_To_Q, which a cell of another material does not read).
    subroutine W_Line ( ic, jc, kc, dd, mo, w, mat, v )
      integer,  intent(in)  :: ic, jc, kc, dd, mo
      real(R8), intent(out) :: w(:), mat, v
      integer :: c(3), cm(3), g, jb
      logical :: mf
      associate ( bk => domain%blk(b) )
      c = [ ic, jc, kc ]
      c(dd) = c(dd) + mo
      if ( c(dd) >= 1 .and. c(dd) <= bk%dim(dd) ) then
        call State_To_W ( bk, c(1), c(2), c(3), w )
        mat = bk%matID(c(1),c(2),c(3))
        v   = bk%vol_old(c(1),c(2),c(3))
      else
        cm = [ ic, jc, kc ]
        if ( c(dd) < 1 ) then
          g      = 1 - c(dd)
          cm(dd) = 1
          jb     = Face_Record ( b, bk%dim, cm(1), cm(2), cm(3), dd, -1 )
          mf     = Material_Face ( bk, cm, dd, -1 )
          cm(dd) = min( g, bk%dim(dd) )
        else
          g      = c(dd) - bk%dim(dd)
          cm(dd) = bk%dim(dd)
          jb     = Face_Record ( b, bk%dim, cm(1), cm(2), cm(3), dd, +1 )
          mf     = Material_Face ( bk, cm, dd, +1 )
          cm(dd) = max( bk%dim(dd) - g + 1, 1 )
        endif
        call State_To_W ( bk, cm(1), cm(2), cm(3), w )
        mat = bk%matID(cm(1),cm(2),cm(3))
        v   = bk%vol_old(cm(1),cm(2),cm(3))
        if ( jb > 0 ) then
          ! a shared face between two materials is any other block face: the mirrored cell, for both layers
          if ( domain%bc(jb)%type == 101 .and. .not. own_conn .and. .not. mf ) then
            call Conn_W ( bk, jb, g, c, w )
            mat = bk%matID(c(1),c(2),c(3))
            v   = bk%vol_old(c(1),c(2),c(3))
          elseif ( domain%bc(jb)%type >= 301 .and. domain%bc(jb)%type <= 307 ) then
            w(1:nw) = 2.0d0 * wwall(1:nw,lrec(jb)) - w(1:nw)
          endif
        endif
      endif
      end associate
    end subroutine W_Line

    !> The wall vectors of a wall face: q the carried vector, the cell's with E
    !> at (T_w, the cell's chi, p_w) and the stored gas at p_w; w the primitive wall state (T_w, the cell's chi, p_w
    !> and the cell's eta_st, eta_prev, T_prev). p_w is the env's for a 306 face, the value Ablation_Update_Env has
    !> just set for t^(n+1) (Step_Open runs before the remap; T_w and the tr-bdf2 slot p_prev are t^n's), the cell's
    !> p_pg for any other wall.
    !> At a T_w outside the material's tables (Remap_Wall_T_Inside), the cell's own q and w, with a notice printed
    !> once by each process.
    subroutine Wall_Q ( bk, bcf, Tw, q, w )
      type(FUSS_block_type), intent(inout) :: bk
      type(FUSS_bc_type),    intent(in)    :: bcf
      real(R8), intent(in)  :: Tw
      real(R8), intent(out) :: q(:), w(:)
      real(R8) :: pw
      integer  :: mm
      q(1:nq) = qo(1:nq,bcf%i,bcf%j,bcf%k)
      call State_To_W ( bk, bcf%i, bcf%j, bcf%k, w )
      mm = nint( bk%matID(bcf%i,bcf%j,bcf%k) )
      if ( .not. Remap_Wall_T_Inside ( mm, Tw ) ) then
        ! the material has no state at T_w (its tables end before it): the face carries the cell's own state, q and
        ! w as set above, the rule before the wall's own state; a notice, once by each process (each rank prints its own)
        if ( .not. wall_note ) write(*,'(A,I0,A,I0,A,ES12.4,A)') ' [NOTICE] pyrolysis remap: the wall of bc.txt '// &
          'record ', bcf%rec, ' (type ', bcf%type, ') is at T_w = ', Tw, ' K, outside its material''s tables: '// &
          'its face carries the cell''s own state (printed once by each process)'
        wall_note = .true.
        return
      endif
      w(1)    = Tw
      if ( type2 ) then
        pw = bk%p_pg(bcf%i,bcf%j,bcf%k)
        if ( bcf%type == 306 ) pw = bcf%pw
        w(nsub+2) = pw
        q(QP) = pw
        if ( trh .and. bcf%type == 306 ) then   ! tr-bdf2: the wall's p one step before (qst(1) = p_w at t^n); QESP: the cell's
          q(QPP)    = domain%bctr(bcf%tro)%qst(1)
          w(nsub+6) = domain%bctr(bcf%tro)%qst(1)
        endif
        if ( qs ) then
          q(QG) = ( bk%eta_st(bcf%i,bcf%j,bcf%k) - bk%eta_prev(bcf%i,bcf%j,bcf%k) ) * pw
        else
          q(QG) = bk%eta_st(bcf%i,bcf%j,bcf%k) * pw
        endif
        q(QE) = Energy_Of2( mm, Tw, bk%chi(:,bcf%i,bcf%j,bcf%k), pw, bk%eta_st(bcf%i,bcf%j,bcf%k) * pw )
      else
        q(QE) = Energy_Of( mm, Tw, bk%chi(:,bcf%i,bcf%j,bcf%k), obj_pyrolysis%p_gas )
      endif
    end subroutine Wall_Q

    !> The primitive vector of layer g beyond the shared face jb, at its ghost cell c of bk: T, chi and p_pg from the
    !> ghost cell, the gas histories from the face's row (Fill_Conn_W wrote both from the partner's cell, at t_n).
    subroutine Conn_W ( bk, jb, g, c, w )
      type(FUSS_block_type), intent(in)  :: bk
      integer,               intent(in)  :: jb, g, c(3)
      real(R8),              intent(out) :: w(:)
      w(1)        = bk%T(c(1),c(2),c(3))
      w(2:1+nsub) = bk%chi(1:nsub,c(1),c(2),c(3))
      if ( type2 ) then
        w(nsub+2)           = bk%p_pg(c(1),c(2),c(3))
        w(nsub+3:nsub+2+nh) = hrow(1:nh,g,crow(domain%bc(jb)%aux))
      endif
    end subroutine Conn_W

    !> Layer g of row r from w, the primitive vector of the partner's cell: T, chi and (type 2) p_pg into the ghost
    !> cell (ic, jc, kc) of bk, (type 2) the gas histories into the row.
    subroutine Put_Conn_W ( bk, ic, jc, kc, r, g, w )
      type(FUSS_block_type), intent(inout) :: bk
      integer,               intent(in)    :: ic, jc, kc, r, g
      real(R8),              intent(in)    :: w(:)
      bk%T(ic,jc,kc)          = w(1)
      bk%chi(1:nsub,ic,jc,kc) = w(2:1+nsub)
      if ( type2 ) then
        bk%p_pg(ic,jc,kc)     = w(nsub+2)
        hrow(1:nh,g,r)        = w(nsub+3:nsub+2+nh)
      endif
    end subroutine Put_Conn_W

    !> At t_n, before the face sums: at every row (a shared face 101 or 201 of a receding block of this rank) the
    !> partner's cells of layers 1 and 2, stepped along the partner's face normal: T, chi and p_pg into the receiving
    !> block's ghost cells (layer g at Im - g guide(Fm,:)), the gas histories into the row. A partner on this rank is
    !> copied. A partner on another rank sends its two cells, one message per rank pair, for the entries whose receiving
    !> block recedes only; its rank takes part whether or not it holds rows itself. Every thread calls it (omp do over
    !> the records and the entries; MPI on the master thread).
    subroutine Fill_Conn_W ( )
      integer  :: ii, ib, g, r, e, Bs, Is, Js, Ks, Fs, Bm, Im, Jm, Km, Fm, rb, nv, ns, nr
      real(R8) :: w(7 + MAXSUB)

      if ( nrow > 0 ) then
        !$omp do schedule(dynamic) private(ii, ib, g, r, Bs, Is, Js, Ks, Fs, Bm, Im, Jm, Km, Fm, w)
        do ii = 1, domain%n_local_bc
          ib = domain%local_bc_idx(ii)
          if ( domain%bc(ib)%type /= 101 ) cycle
          r = crow(domain%bc(ib)%aux)
          if ( r == 0 ) cycle
          Bs = domain%bc(ib)%bs
          if ( .not. is_local_block(Bs) ) cycle          ! another rank's: the exchange, below
          Is = domain%bc(ib)%is ; Js = domain%bc(ib)%js ; Ks = domain%bc(ib)%ks ; Fs = domain%bc(ib)%fs
          Bm = domain%bc(ib)%b  ; Im = domain%bc(ib)%i  ; Jm = domain%bc(ib)%j  ; Km = domain%bc(ib)%k ; Fm = domain%bc(ib)%f
          do g = 1, gc
            call State_To_W ( domain%blk(Bs), Is + guide(Fs,1)*(g-1), Js + guide(Fs,2)*(g-1), Ks + guide(Fs,3)*(g-1), w )
            call Put_Conn_W ( domain%blk(Bm), Im - guide(Fm,1)*g, Jm - guide(Fm,2)*g, Km - guide(Fm,3)*g, r, g, w(1:nw) )
          enddo
        enddo
        !$omp end do
      endif

      ns = entry_send_count()
      nr = entry_recv_count()
      if ( ns + nr == 0 ) return
      nv = gc * nw
      !$omp single
      allocate( wsend(nv, max(ns, 1)), wrecv(nv, max(nr, 1)) )
      wsend = 0.0d0
      wrecv = 0.0d0
      !$omp end single
      !$omp do schedule(static) private(e, g, Bs, Is, Js, Ks, Fs, rb, w)
      do e = 1, ns
        call entry_send_cell ( e, Bs, Is, Js, Ks, Fs, rb )
        if ( recede_dir(rb) == 0 ) cycle                  ! a receiving block that does not move: nothing travels
        do g = 1, gc
          call State_To_W ( domain%blk(Bs), Is + guide(Fs,1)*(g-1), Js + guide(Fs,2)*(g-1), Ks + guide(Fs,3)*(g-1), w )
          wsend(nw*(g-1)+1:nw*g, e) = w(1:nw)
        enddo
      enddo
      !$omp end do
      !$omp master
      call exchange_entry_values ( nv, wsend, wrecv, TAG_REMAP_W, recede_dir(1:domain%nb) > 0 )
      !$omp end master
      !$omp barrier
      !$omp do schedule(static) private(e, ib, r, g, Bs, Is, Js, Ks, Im, Jm, Km, Fm)
      do e = 1, nr
        call entry_recv_cell ( e, Bs, Is, Js, Ks, ib )
        if ( recede_dir(domain%bc(ib)%b) == 0 ) cycle
        r  = crow(domain%bc(ib)%aux)
        Im = domain%bc(ib)%i ; Jm = domain%bc(ib)%j ; Km = domain%bc(ib)%k ; Fm = domain%bc(ib)%f
        do g = 1, gc
          call Put_Conn_W ( domain%blk(domain%bc(ib)%b), Im - guide(Fm,1)*g, Jm - guide(Fm,2)*g, Km - guide(Fm,3)*g, &
                            r, g, wrecv(nw*(g-1)+1:nw*g, e) )
        enddo
      enddo
      !$omp end do
      !$omp single
      deallocate( wsend, wrecv )
      !$omp end single
    end subroutine Fill_Conn_W

  end subroutine Remap_Pyrolysis_ALE


  !> Once (single thread): the work arrays of the pyrolysis remap, sized by this rank's blocks and by the columns of
  !> its walls and shared faces (lrec, Remap_Columns_Setup), those the remap walks.
  subroutine Remap_Setup ( domain, nq, nqm, nw )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation
    use FUSS_Mod_MPI,        only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer, intent(in) :: nq, nqm, nw
    integer :: b, n(3)

    if ( allocated(qo) ) return
    if ( nqm > QM - 1 + MAXSUB ) then
      write(*,'(A,I0,A,I0)') ' [ERROR] pyrolysis remap: more than ', MAXSUB, ' sub-phases (reactions): ', nqm - QM + 1
#ifdef USE_MPI
      call fuss_abort_in_thread ( 1 )   ! with MPI; the line below is then not reached
#endif
      error stop 1
    endif
    n = 0
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      n = max( n, domain%blk(b)%dim )
    enddo
    allocate( qo(nq, n(1), n(2), n(3)), qn(nq, n(1), n(2), n(3)) )
    allocate( qwall(nq, max(nwall, 1)), wwall(nw, max(nwall, 1)) )
    allocate( qface(3, max(ncol, 1)) )
    qwall = 0.0d0
    wwall = 0.0d0
    qface = 0.0d0
    call Remap_Rows_Setup ( domain )
    if ( .not. allocated(obj_ablation%abl) ) then
      allocate( obj_ablation%abl(3, domain%nb) )
      obj_ablation%abl = 0.0d0
    endif
  end subroutine Remap_Setup


  !> The rows of the partner's gas histories (hrow, crow): one row per shared face (101; a periodic face 201 is one) of
  !> this rank's blocks that recede. Under nodeshift, the one law of the pyrolysis remap, only a block with an ablating
  !> face moves (recede_dir > 0, set for every block on every rank); a block that does not move sweeps no volume, so
  !> its faces read no neighbour. Nothing is allocated without mesh motion, without the pressure model (gas-closure
  !> type 1, which the set-up refuses on a mesh with a shared face) or without such a face (one block, no periodic
  !> face). Called by Remap_Setup at the first remap; a second call starts again (the count over the ranks too, which
  !> the next pair audit reduces).
  subroutine Remap_Rows_Setup ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Global_m,       only: gc
    use FUSS_Config_Types_m, only: obj_mesh_motion, obj_darcy
    use FUSS_Mod_Recession,  only: recede_dir
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer :: ii, ib

    if ( allocated(hrow) ) deallocate( hrow )
    if ( allocated(crow) ) deallocate( crow )
    nrow = 0
    nh   = 0
    nrow_all = -1
    if ( .not. obj_mesh_motion%enabled .or. .not. obj_darcy%enabled ) return
    if ( .not. allocated(recede_dir) ) return
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      if ( domain%bc(ib)%type == 101 .and. recede_dir(domain%bc(ib)%b) > 0 ) nrow = nrow + 1
    enddo
    if ( nrow == 0 ) return
    nh = 3
    if ( obj_darcy%trbdf2 ) nh = 5
    allocate( crow(lbound(domain%bcc,1):ubound(domain%bcc,1)), hrow(nh, gc, nrow) )
    crow = 0
    nrow = 0
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      if ( domain%bc(ib)%type == 101 .and. recede_dir(domain%bc(ib)%b) > 0 ) then
        nrow = nrow + 1
        crow(domain%bc(ib)%aux) = nrow
      endif
    enddo
    hrow = 0.0d0
  end subroutine Remap_Rows_Setup

  !> The rows Remap_Rows_Setup keeps (0 when it allocated none) and whether its two arrays are allocated.
  subroutine Remap_Row_Count ( n, allocd )
    implicit none
    integer, intent(out) :: n
    logical, intent(out) :: allocd
    n      = nrow
    allocd = allocated(hrow) .or. allocated(crow)
  end subroutine Remap_Row_Count

  !> The row Remap_Rows_Setup gave the connection of row aux of the connections' table (crow(aux)): 0 for a face of a
  !> block that does not recede, for an aux outside the table, or when no row was made.
  integer function Remap_Row_Of ( aux )
    implicit none
    integer, intent(in) :: aux
    Remap_Row_Of = 0
    if ( .not. allocated(crow) ) return
    if ( aux < lbound(crow,1) .or. aux > ubound(crow,1) ) return
    Remap_Row_Of = crow(aux)
  end function Remap_Row_Of


  !> The conservation audit of one block's remap and the swept-out
  !> totals of its 306 faces. Single thread, fixed order. The audit checks
  !> what the remap carries -- E, the reactive masses F (1 - chi) and G --
  !> exactly; the swept-out solid M_abl adds the non-reacting part rho_c of
  !> the material (rho_s = rho_c + sum F (1 - chi), Solid_State), so that
  !> M_s + M_abl of energy-budget.txt closes. Under quasi-steady G is the
  !> carry, the only stored gas the mass balance holds. The values of the
  !> block faces are those the remap used (qface: a wall's vector both ways, a
  !> shared face's reconstruction, the cell's own vector at a face between two
  !> materials; at any other face, a null face without a
  !> record included, the cell's own vector qb). The shared faces'
  !> sums go to the pair audit (Remap_Pair_Audit): this audit balances one
  !> block, the pair audit the two sides of every shared face but a face between
  !> two materials (Material_Face), whose two sides carry two states and are left
  !> out. Such a face whose partner does not recede sweeps nothing: its nodes are
  !> the partner's (Assert_Interface_Nodes; a periodic face by its images,
  !> Check_Periodic_Faces), which do not move, so the material alone selects
  !> it. The tolerance
  !> is 1e-14 of the content sum |q_old| V_old and of the transport sum
  !> |q_f dV| over the block-boundary sweeps: a block can receive through a
  !> shared face what it does not hold (no reactive solid left, no stored gas
  !> change), and the remap's roundings of q_new V_new are then those of the
  !> transport. A sum that is not a number fails. A block that does not
  !> balance is recorded (audit_bad, audit_line) and the run stops on every
  !> rank after the block loop (Remap_Audit_Stop).
  subroutine Remap_Audit ( domain, b, nq )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy, obj_ablation, obj_pyrolysis
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer, intent(in) :: b, nq
    integer  :: i, j, k, f, d, sf, ib, a
    real(R8) :: lhs(3), rhs(3), scale(3), xs(3), qa(3), qb(3), qu(3), dV, tol
    logical  :: bad
    character(len=14), parameter :: names(3) = [ 'energy        ', 'reactive solid', 'gas           ' ]
    character(len=200) :: line

    lhs = 0.0d0 ; rhs = 0.0d0 ; scale = 0.0d0 ; xs = 0.0d0
    associate ( blk => domain%blk(b) )
    do k = 1, blk%dim(3)
    do j = 1, blk%dim(2)
    do i = 1, blk%dim(1)
      qb = [ qo(QE,i,j,k), sum( qo(QM:nq,i,j,k) ), qo(QG,i,j,k) ]
      qa = qb
      if ( moved(i,j,k) ) qa = [ qn(QE,i,j,k), sum( qn(QM:nq,i,j,k) ), qn(QG,i,j,k) ]
      lhs   = lhs + qa * blk%vol(i,j,k) - qb * blk%vol_old(i,j,k)
      scale = scale + abs( qb ) * blk%vol_old(i,j,k)
      if ( .not. moved(i,j,k) ) cycle
      do f = 1, 6
        dV = blk%dV_swept(f,i,j,k)
        if ( dV == 0.0d0 ) cycle
        d  = ( f + 1 ) / 2
        sf = 2 * mod( f + 1, 2 ) - 1
        ib = Face_Record ( b, blk%dim, i, j, k, d, sf )
        if ( ib == 0 ) cycle
        if ( ib < 0 ) then
          rhs = rhs + qb * dV      ! a null face: its sweep carried the cell's own vector (W_To_Q of its own state)
          xs  = xs + abs( qb * dV )
          cycle
        endif
        if ( lrec(ib) == 0 ) then
          ! a face without a column (symmetry, open, coupled, a null record): its sweep carried the cell's own
          ! vector, as at a null face (W_Line mirrors the cell there, so the slope is 0 and W_To_Q gives qo)
          rhs = rhs + qb * dV
          xs  = xs + abs( qb * dV )
          cycle
        endif
        qu = qface(1:3,lrec(ib))
        if ( domain%bc(ib)%type == 306 .and. dV < 0.0d0 ) then
          obj_ablation%abl(1,b) = obj_ablation%abl(1,b) - qu(1) * dV
          obj_ablation%abl(2,b) = obj_ablation%abl(2,b) - &
            ( obj_pyrolysis%mat(nint(blk%matID(i,j,k)))%rho_c + qu(2) ) * dV
          obj_ablation%abl(3,b) = obj_ablation%abl(3,b) - qu(3) * dV
        endif
        ! a face between two materials carries each side's own state (W_Line): left out of the pair audit
        if ( domain%bc(ib)%type == 101 ) then
          if ( .not. Material_Face ( blk, [ i, j, k ], d, sf ) ) conn_acc = conn_acc + qu * dV
        endif
        rhs = rhs + qu * dV
        xs  = xs + abs( qu * dV )
      enddo
    enddo ; enddo ; enddo
    end associate
    scale_acc = scale_acc + scale + xs

    do a = 1, 3
      if ( a == 3 .and. .not. obj_darcy%enabled ) cycle
      tol = 1.0d-14 * ( scale(a) + xs(a) )
      bad = abs( lhs(a) - rhs(a) ) > tol
      if ( isnan( lhs(a) ) .or. isnan( rhs(a) ) ) bad = .true.      ! a NaN compares false: refused on its own
      if ( bad ) then
        line = ' [ERROR] remap conservation: the '//trim(names(a))//' remapped in block '// &
          trim(adjustl(itoa(b)))//' does not balance its block-boundary sweeps'
        write(*,'(A)') trim(line)
        write(*,'(A,ES12.4,A,ES12.4,A,ES12.4)') '         sum q_new V_new - sum q_old V_old = ', lhs(a), &
          ', sum of boundary sweeps = ', rhs(a), ', tolerance ', tol
        ! the stop is every rank's, after the block loop (Remap_Audit_Stop); one thread (a single construct)
        if ( .not. audit_bad ) audit_line = line
        audit_bad = .true.
      endif
    enddo

  contains

    function itoa ( n ) result ( s )
      integer, intent(in) :: n
      character(len=12) :: s
      write(s,'(I0)') n
    end function itoa

  end subroutine Remap_Audit


  !> The stop of the remap's verdict (the blocks' audits, the recovery), on every rank: the master thread, once per
  !> pyrolysis remap on every rank, outside the worksharing constructs. Without arguments the module's verdict
  !> (audit_bad, audit_line); found and line give one instead (the unit check of the hand-off). When a rank found
  !> one, the first such rank repeats its line with its rank number and every rank stops with its STOP line and exit
  !> code 1 (mpi_stop_if_any); else nothing happens. A stop of the finding rank alone would end only its own process,
  !> from whichever thread found it.
  subroutine Remap_Audit_Stop ( found, line )
    use FUSS_Mod_MPI, only: mpi_stop_if_any
    implicit none
    logical,          intent(in), optional :: found
    character(len=*), intent(in), optional :: line
    character(len=*), parameter :: msg = 'pyrolysis remap: a block failed its conservation audit or a cell has no '// &
                                         'temperature in its table (see above)'
    if ( present(found) .and. present(line) ) then
      call mpi_stop_if_any ( found, msg, line )
    else
      call mpi_stop_if_any ( audit_bad, msg, audit_line )
    endif
  end subroutine Remap_Audit_Stop


  !> TEST ONLY (the unit check remap_audit_check; the solver never calls it): the block audit of block b on the
  !> carried vectors given, then the end of the remap (Remap_Verdicts: the stop every rank takes part in, the pair
  !> audit), as Remap_Pyrolysis_ALE runs them. q_old and q_new
  !> (nq x the block's cells), the moved cells mv and q_face, the values of the faces with a column (3 x columns,
  !> Remap_Columns_Setup), are written into the remap's work arrays, which Remap_Common_Setup and Remap_Setup
  !> allocated before. Every rank calls it (the stop is collective).
  subroutine Remap_Audit_Test ( domain, b, nq, q_old, q_new, mv, q_face )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer,  intent(in) :: b, nq
    real(R8), intent(in) :: q_old(:,:,:,:), q_new(:,:,:,:), q_face(:,:)
    logical,  intent(in) :: mv(:,:,:)
    integer :: n(3)
    n = domain%blk(b)%dim
    qo(1:nq,1:n(1),1:n(2),1:n(3)) = q_old(1:nq,1:n(1),1:n(2),1:n(3))
    qn(1:nq,1:n(1),1:n(2),1:n(3)) = q_new(1:nq,1:n(1),1:n(2),1:n(3))
    moved(1:n(1),1:n(2),1:n(3))   = mv(1:n(1),1:n(2),1:n(3))
    qface(1:3,1:size(q_face,2))   = q_face
    conn_acc  = 0.0d0
    scale_acc = 0.0d0
    call Remap_Audit ( domain, b, nq )
    call Remap_Verdicts ( )
  end subroutine Remap_Audit_Test


  !> The end of every pyrolysis remap, on every rank, after the block loop: the stop of the remap's verdict
  !> (Remap_Audit_Stop) and the pair audit of the shared faces (Remap_Pair_Audit), on the master thread between two
  !> barriers (MPI calls are the master's: MPI_THREAD_FUNNELED). Remap_Pyrolysis_ALE calls it inside the step's
  !> parallel region; Remap_Audit_Test calls it on one thread, the same lines.
  subroutine Remap_Verdicts ( )
    implicit none
    !$omp barrier
    !$omp master
    call Remap_Audit_Stop ( )
    call Remap_Pair_Audit ( )
    !$omp end master
    !$omp barrier
  end subroutine Remap_Verdicts


  !> A wall temperature at which material m has a state: inside its Newton bracket [T_brk_lo, T_brk_hi], which lies
  !> inside its solid and gas tables (Load_Pyrolysis); false for a NaN.
  logical function Remap_Wall_T_Inside ( m, Tw )
    use FUSS_Config_Types_m, only: obj_pyrolysis
    implicit none
    integer,  intent(in) :: m
    real(R8), intent(in) :: Tw
    Remap_Wall_T_Inside = Tw >= real( obj_pyrolysis%mat(m)%T_brk_lo, R8 ) .and. &
                          Tw <= real( obj_pyrolysis%mat(m)%T_brk_hi, R8 )
  end function Remap_Wall_T_Inside


  !> Whether the energy E of cell (i, j, k) of blk has a temperature in its material's table: E between the energies at
  !> the two ends of the material's Newton bracket at the cell's chi (and, under the pressure model, its p_pg and stored
  !> gas eta_st p_pg), the range test of Temperature_Of and Temperature_Of2 on the arguments Convert_T_From passes them
  !> (Energy_Of, Energy_Of2: the same functions at the same arguments). The recovery makes it before the inversion, so
  !> that a cell outside is reported and every rank stops, instead of the thread that meets it. False for a NaN.
  logical function Remap_Energy_Inside ( blk, i, j, k, E )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Config_Types_m,   only: obj_pyrolysis, obj_darcy
    use FUSS_Lib_Pyrolysis,    only: Energy_Of, Energy_Of2
    implicit none
    type(FUSS_block_type), intent(in) :: blk
    integer,  intent(in) :: i, j, k
    real(R8), intent(in) :: E
    integer  :: m
    real(R8) :: Ta, Tb, Ea, Eb
    m  = nint( blk%matID(i,j,k) )
    Ta = real( obj_pyrolysis%mat(m)%T_brk_lo, R8 )
    Tb = real( obj_pyrolysis%mat(m)%T_brk_hi, R8 )
    if ( obj_darcy%enabled ) then
      Ea = Energy_Of2( m, Ta, blk%chi(:,i,j,k), blk%p_pg(i,j,k), blk%eta_st(i,j,k) * blk%p_pg(i,j,k) )
      Eb = Energy_Of2( m, Tb, blk%chi(:,i,j,k), blk%p_pg(i,j,k), blk%eta_st(i,j,k) * blk%p_pg(i,j,k) )
    else
      Ea = Energy_Of( m, Ta, blk%chi(:,i,j,k), obj_pyrolysis%p_gas )
      Eb = Energy_Of( m, Tb, blk%chi(:,i,j,k), obj_pyrolysis%p_gas )
    endif
    Remap_Energy_Inside = E >= Ea .and. E <= Eb
  end function Remap_Energy_Inside


  !> The recovery of one moved cell of block b (PHASE 2 of Remap_Pyrolysis_ALE, any thread of its omp do), from its
  !> remapped vector q: chi from the masses q(QM:nqm); under the pressure model p_pg, eta_prev, T_prev (tr-bdf2:
  !> p_prev, eta_st_prev) and eta_st = G/p_pg (quasi-steady eta_prev + C/p_pg); T last, when its energy has a
  !> temperature in the table (Remap_Energy_Inside), else the verdict is recorded (a named critical section) and the
  !> cell keeps its T, inside the bracket, for the stop of every rank after the loop; then the solid caches. type2, qs,
  !> trh: the pressure model, quasi-steady, tr-bdf2. The lines were the loop's body; the unit check calls it too.
  subroutine Remap_Recover_Cell ( blk, b, i, j, k, q, nqm, type2, qs, trh )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    use FUSS_Mod_Pyrolysis,    only: Convert_T_From, Convert_Chi_From
    use FUSS_Lib_Pyrolysis,    only: Solid_State
    implicit none
    type(FUSS_block_type), intent(inout) :: blk
    integer,  intent(in)    :: b, i, j, k, nqm
    real(R8), intent(inout) :: q(:)
    logical,  intent(in)    :: type2, qs, trh
    integer  :: m, QPP, QESP
    real(R8) :: tau, eps_pg
    QPP = nqm + 1 ; QESP = nqm + 2
    call Convert_Chi_From ( blk, i, j, k, q(QM:nqm) )
    if ( type2 ) then
      blk%p_pg(i,j,k)     = q(QP)
      blk%eta_prev(i,j,k) = q(QEP)
      blk%T_prev(i,j,k)   = q(QTP)
      if ( trh ) then
        blk%p_prev(i,j,k)      = q(QPP)
        blk%eta_st_prev(i,j,k) = q(QESP)
      endif
      if ( qs ) then
        blk%eta_st(i,j,k) = blk%eta_prev(i,j,k) + q(QG) / q(QP)
      else
        blk%eta_st(i,j,k) = q(QG) / q(QP)
      endif
    endif
    if ( Remap_Energy_Inside ( blk, i, j, k, q(QE) ) ) then
      call Convert_T_From ( blk, i, j, k, q(QE:QE) )
    else
      !$omp critical (remap_verdict)
      if ( .not. audit_bad ) write(audit_line,'(A,I0,3(A,I0),A)') ' [ERROR] pyrolysis remap: the remapped energy '// &
        'of block ', b, ', cell (', i, ', ', j, ', ', k, ') has no temperature in its table'
      audit_bad = .true.
      !$omp end critical (remap_verdict)
    endif
    m = nint( blk%matID(i,j,k) )
    call Solid_State ( m, blk%T(i,j,k), blk%chi(:,i,j,k), blk%rho_s(i,j,k), blk%cp_s(i,j,k), blk%k_s(i,j,k), &
                       tau, eps_pg )
  end subroutine Remap_Recover_Cell


  !> The pair audit of the shared faces. Every face shared by two blocks (101, 201) is a record of
  !> each block; the two cells sweep opposite volumes (MORPH, to round-off) and the remap carries ONE face value through
  !> both (but a face between two materials, which carries each side's own state and which Remap_Audit leaves out of
  !> these sums), so the sum over every connection record of every block of q_f dV must vanish to the audit's 1e-14 of
  !> sum |q_old| V_old + sum |q_f dV| (E, the total reactive mass, G: the blocks' scales) -- else a shared face
  !> created or destroyed what it carried: every rank stops (exit code 1, its STOP line); a sum that is not a number
  !> stops it too. One MPI reduction of six numbers (master thread); every rank takes the same branch. Skipped when
  !> no rank holds a row: then no shared face belongs to a
  !> receding block, every shared face sweeps exactly nothing and every sum is 0. The rows of every rank are summed
  !> once, by the first audit after Remap_Rows_Setup, so every rank reads the same count and takes the same branch.
  subroutine Remap_Pair_Audit ( )
    use FUSS_Config_Types_m, only: obj_darcy
    use FUSS_Mod_MPI,        only: mpi_allreduce_sum_r8, mpi_allreduce_sum_r8_array, mpi_stop_all
    implicit none
    real(R8) :: g(6), c, cg
    integer  :: a
    character(len=14), parameter :: names(3) = [ 'energy        ', 'reactive solid', 'gas           ' ]

    if ( nrow_all < 0 ) then
      c = real( nrow, R8 )
      call mpi_allreduce_sum_r8 ( c, cg )
      nrow_all = nint( cg )
    endif
    if ( nrow_all == 0 ) return
    g(1:3) = conn_acc
    g(4:6) = scale_acc
    call mpi_allreduce_sum_r8_array ( g, 6 )
    do a = 1, 3
      if ( a == 3 .and. .not. obj_darcy%enabled ) cycle
      if ( .not. ( abs( g(a) ) <= 1.0d-14 * g(3+a) ) ) then
        write(*,'(A)') ' [ERROR] remap conservation across the shared faces (101, 201): the '//trim(names(a))// &
          ' carried through them does not cancel between the two blocks of each face'
        write(*,'(A,ES12.4,A,ES12.4)') '         sum over every connection record of q_f dV = ', g(a), &
          ', tolerance ', 1.0d-14 * g(3+a)
        ! every rank holds the same sums and takes this branch: each prints its STOP line (exit code 1)
        call mpi_stop_all ( 'remap conservation across the shared faces (see above)' )
      endif
    enddo
  end subroutine Remap_Pair_Audit


  ! ---- the reconstruction ------------------------------------------------------------------------------

  !> Once (single thread), for the blocks of this rank, which both remaps walk: the moved-cell flags, the columns of
  !> the per-face work arrays (lrec and the wall temperatures, Remap_Columns_Setup), and the face map of each block
  !> (the bc index of each cell of each block face).
  subroutine Remap_Common_Setup ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer :: b, ib, ii, f, n(3), t(2)
    logical, allocatable :: has(:,:)

    if ( allocated(bmap) ) return
    n = 0
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      n = max( n, domain%blk(b)%dim )
    enddo
    if ( .not. allocated(moved) ) allocate( moved(n(1), n(2), n(3)) )
    call Remap_Columns_Setup ( domain )
    ! a map only for a block face that holds a record of this rank (the null faces, kept apart from the records, have
    ! none: the k faces of a 2-D block); Face_Record answers -1 on a face without a map
    allocate( bmap(domain%nb), has(6, domain%nb) )
    has = .false.
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      has(domain%bc(ib)%f, domain%bc(ib)%b) = .true.
    enddo
    do b = 1, domain%nb
      if ( .not. is_local_block(b) ) cycle
      associate ( dm => domain%blk(b)%dim )
      do f = 1, 6
        if ( .not. has(f,b) ) cycle
        select case ( ( f + 1 ) / 2 )
          case (1)     ; allocate( bmap(b)%f(f)%idx(dm(2), dm(3)) )
          case (2)     ; allocate( bmap(b)%f(f)%idx(dm(1), dm(3)) )
          case default ; allocate( bmap(b)%f(f)%idx(dm(1), dm(2)) )
        end select
        bmap(b)%f(f)%idx = 0
      enddo
      end associate
    enddo
    deallocate( has )
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      b  = domain%bc(ib)%b
      f  = domain%bc(ib)%f
      t  = Tang ( f, domain%bc(ib)%i, domain%bc(ib)%j, domain%bc(ib)%k )
      bmap(b)%f(f)%idx(t(1), t(2)) = ib
    enddo
  end subroutine Remap_Common_Setup

  !> The face maps Remap_Common_Setup allocated over the blocks of this rank: one per block face that holds a record
  !> of this rank.
  subroutine Remap_Map_Count ( nmap )
    implicit none
    integer, intent(out) :: nmap
    integer :: b, f
    nmap = 0
    if ( .not. allocated(bmap) ) return
    do b = 1, size(bmap)
      do f = 1, 6
        if ( allocated( bmap(b)%f(f)%idx ) ) nmap = nmap + 1
      enddo
    enddo
  end subroutine Remap_Map_Count

  !> The columns of the remaps' per-face work arrays (lrec, by bc record): one per wall face (301-307) of this rank's
  !> blocks first (twall, qwall, wwall, qface), then one per shared face (101; a periodic face 201 is one; qface only),
  !> in the order of the rank's records; 0 for any other record (a null, symmetry, open or coupled face carries the
  !> cell's own state and needs none). nwall and ncol count them. Called by Remap_Common_Setup; a second call starts
  !> again.
  subroutine Remap_Columns_Setup ( domain )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer :: ii, ib

    if ( allocated(lrec) )  deallocate( lrec )
    if ( allocated(twall) ) deallocate( twall )
    allocate( lrec(max(domain%nbound, 1)) )
    lrec  = 0
    nwall = 0
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      if ( domain%bc(ib)%type >= 301 .and. domain%bc(ib)%type <= 307 ) then
        nwall    = nwall + 1
        lrec(ib) = nwall
      endif
    enddo
    ncol = nwall
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      if ( domain%bc(ib)%type == 101 ) then
        ncol     = ncol + 1
        lrec(ib) = ncol
      endif
    enddo
    allocate( twall(max(nwall, 1)) )
    twall = -1.0d0
  end subroutine Remap_Columns_Setup

  !> The columns Remap_Columns_Setup made (walls, walls and shared faces) and the columns the per-face work arrays hold
  !> (0 for an array not allocated): the
  !> pyrolysis remap's qwall and qface too.
  subroutine Remap_Column_Count ( nwall_, ncol_, ntwall, nqwall, nqface )
    implicit none
    integer, intent(out) :: nwall_, ncol_, ntwall
    integer, intent(out), optional :: nqwall, nqface
    nwall_ = nwall
    ncol_  = ncol
    ntwall = 0
    if ( allocated(twall) ) ntwall = size(twall)
    if ( present(nqwall) ) then
      nqwall = 0
      if ( allocated(qwall) ) nqwall = size(qwall, 2)
    endif
    if ( present(nqface) ) then
      nqface = 0
      if ( allocated(qface) ) nqface = size(qface, 2)
    endif
  end subroutine Remap_Column_Count


  !> The two tangential indices of cell (i, j, k) on block face f: (j, k) on an i face, (i, k) on a j face, (i, j) on a
  !> k face.
  pure function Tang ( f, i, j, k ) result ( t )
    integer, intent(in) :: f, i, j, k
    integer :: t(2)
    select case ( ( f + 1 ) / 2 )
      case (1) ; t = [ j, k ]
      case (2) ; t = [ i, k ]
      case default ; t = [ i, j ]
    end select
  end function Tang


  !> The bc index of the face of cell (i, j, k) of block b on side s (-1 low, +1 high) of direction d when that face is
  !> a block face with a record; -1 for a block face without one (a null face of bc.txt: a face of the direction a
  !> 2-D mesh does not resolve, kept apart from the records; a face with no record of this rank has no map); 0 for an
  !> interior face.
  function Face_Record ( b, dm, i, j, k, d, s ) result ( ib )
    integer, intent(in) :: b, dm(3), i, j, k, d, s
    integer :: ib, c(3), f, t(2)
    ib = 0
    c = [ i, j, k ]
    if ( s < 0 .and. c(d) > 1 ) return
    if ( s > 0 .and. c(d) < dm(d) ) return
    f = 2 * d - merge( 1, 0, s < 0 )
    ib = -1
    if ( .not. allocated( bmap(b)%f(f)%idx ) ) return    ! no record of this rank on the face: no map
    t = Tang ( f, i, j, k )
    ib = bmap(b)%f(f)%idx( t(1), t(2) )
    if ( ib == 0 ) ib = -1
  end function Face_Record


  !> A face between two materials: cell c of block bk, next to a block face on side s (-1 low, +1 high) of direction d,
  !> and the ghost cell of layer 1 beyond that face hold two matIDs. At a shared face (101, 201) that ghost is the
  !> partner's first cell, whose matID the ghost fill copies (Ghost_Connection; from another rank the one exchange of
  !> matID at set-up, exchange_matID_once), for both layers, before the first remap of a new run or a restart; every
  !> later fill writes the same value. The pyrolysis remap takes such a shared face as any other block face (W_Line)
  !> and its pair audit leaves it out (Remap_Audit).
  pure logical function Material_Face ( bk, c, d, s )
    use FUSS_Advanced_Types_m, only: FUSS_block_type
    type(FUSS_block_type), intent(in) :: bk
    integer, intent(in) :: c(3), d, s
    integer :: g(3)
    g    = c
    g(d) = g(d) + s
    Material_Face = bk%matID(g(1),g(2),g(3)) /= bk%matID(c(1),c(2),c(3))
  end function Material_Face


  !> The boundary's own temperature of every local wall face (301-307) at t_n, as Ghost_Wall computes it:
  !> 302 its T_w, 306/307 the T_w of the last converged balance (the cell's T before any balance), a flux wall (301,
  !> 303-305) the face temperature of its balance on the current state. The time tables of 301/302 are evaluated at
  !> domain%time = t_n first (Fill_Ghost_Cell does the same before the legacy remap; the pyrolysis branch fills no
  !> wall ghost, only the ghosts of the receding blocks' shared faces (Fill_Conn_W), and takes the walls' state from
  !> here; the first RK stage sets the same values again). Inside the parallel region (omp do).
  subroutine Wall_States ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Lib_BC_Fluxes_Wall, only: Wall_Temperature
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer  :: ii, ib, a
    real(R8) :: Tw, q_in

    !$omp do schedule(static) private(ii, ib, a, Tw, q_in)
    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      if ( domain%bc(ib)%type < 301 .or. domain%bc(ib)%type > 307 ) cycle
      a = domain%bc(ib)%aux
      if ( domain%bc(ib)%type >= 306 ) then
        ! an ablating wall (its row of the ablating walls): the T_w of its last balance, the cell's T before any
        Tw = domain%bca(a)%Tw_prev
        if ( .not. ( Tw > 0.0d0 ) ) Tw = domain%blk( domain%bc(ib)%b )%T( domain%bc(ib)%i, domain%bc(ib)%j, domain%bc(ib)%k )
        twall(lrec(ib)) = Tw
        cycle
      endif
      ! a wall 301-305 (its row of the walls): the time table at t_n, then the face temperature of its balance
      if ( domain%bcw(a)%BCtime%exists ) then
        if ( domain%bc(ib)%type == 301 ) domain%bcw(a)%qw = domain%bcw(a)%BCtime%update( domain%time )
        if ( domain%bc(ib)%type == 302 ) domain%bcw(a)%Tw = domain%bcw(a)%BCtime%update( domain%time )
      endif
      call Wall_Temperature ( domain%bc(ib)%i, domain%bc(ib)%j, domain%bc(ib)%k, domain%bc(ib)%f, &
                              domain%blk( domain%bc(ib)%b ), domain%bc(ib), domain%bcw(a), .false., Tw, q_in )
      twall(lrec(ib)) = Tw
    enddo
    !$omp end do
  end subroutine Wall_States


  !> The conduction remap's guard of its table reads at the walls: a wall face (301-307) of this rank whose T_w the
  !> properties table cannot evaluate (Remap_Table_T_Inside) carries the cell's own temperature instead, the rule
  !> before the wall's own state (the pyrolysis remap's Wall_Q does the same with its material's bracket), so co_H is
  !> never called outside the table; one notice, printed once by each process. One thread (an omp single, after
  !> Wall_States' barrier); the wall cell's slope keeps the ghost 2 T_w - T (module header).
  subroutine Wall_Table_Fallback ( domain )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer  :: ii, ib
    real(R8) :: Tw

    do ii = 1, domain%n_local_bc
      ib = domain%local_bc_idx(ii)
      if ( domain%bc(ib)%type < 301 .or. domain%bc(ib)%type > 307 ) cycle
      Tw = twall(lrec(ib))
      if ( Remap_Table_T_Inside ( Tw ) ) cycle
      twall(lrec(ib)) = domain%blk( domain%bc(ib)%b )%T( domain%bc(ib)%i, domain%bc(ib)%j, domain%bc(ib)%k )
      if ( .not. table_note ) write(*,'(A,I0,A,I0,A,ES12.4,A)') ' [NOTICE] conduction remap: the wall of bc.txt '// &
        'record ', domain%bc(ib)%rec, ' (type ', domain%bc(ib)%type, ') is at T_w = ', Tw, ' K, outside the '// &
        'properties table: its face carries the cell''s own temperature (printed once by each process)'
      table_note = .true.
    enddo
  end subroutine Wall_Table_Fallback


  !> A temperature the properties table can evaluate (co_H reads the rows int(T) and int(T) + 1): T >= Tmin and
  !> T < Tmax, the rule of the initial field's check and of Check_And_Fix_State; false for a NaN.
  logical function Remap_Table_T_Inside ( T )
    use FUSS_Config_Types_m, only: obj_table
    implicit none
    real(R8), intent(in) :: T
    Remap_Table_T_Inside = T >= real( obj_table%Tmin, R8 ) .and. T < real( obj_table%Tmax, R8 )
  end function Remap_Table_T_Inside


  !> The limited change of a field across the middle cell of three (van Leer), in the volume coordinate along the grid
  !> line: the differences per unit volume between the centres ((v_m + v_c)/2 and (v_c + v_p)/2 apart), times v_c;
  !> 0 at an extremum; clipped so that the value at either face of the middle cell stays between the middle and that
  !> neighbour (|s|/2 <= both differences; inactive on a field linear in the volume coordinate). Swapping the two
  !> neighbours gives exactly -s,
  !> so the two blocks of a connection compute one slope for one cell, to round-off: the values are the same, but
  !> across the connection one block takes the cell's old volume from the block, the other from its ghost cell.
  !> Order: second order in the max norm where the field is monotone along the line or something diffuses it; at a
  !> smooth extremum of a field nothing diffuses the slope is 0 as at any extremum, so the remap is of first order in
  !> the max norm there and of second order in the mean. The limiter itself is Slope_Limiter's; the clip acts on a
  !> slope that is not 0 only, so the limiter's 0 is returned as it is.
  pure function Recon_Slope ( qm, qc, qp, vm, vc, vp ) result ( s )
    real(R8), intent(in) :: qm, qc, qp, vm, vc, vp
    real(R8) :: s, a, b
    a = ( qc - qm ) / ( 0.5d0 * ( vm + vc ) ) * vc
    b = ( qp - qc ) / ( 0.5d0 * ( vc + vp ) ) * vc
    s = Slope_Limiter ( a, b )
    if ( s /= 0.0d0 ) s = sign( min( abs(s), 2.0d0 * abs(qp - qc), 2.0d0 * abs(qc - qm) ), s )
  end function Recon_Slope


  !> The slope limiter of Recon_Slope, the one place the limiter is chosen. From the two one-sided changes a and b of
  !> the middle cell (each a difference per unit volume between the centres, times v_c) it returns van Leer's slope:
  !> the harmonic mean 2 a b / (a + b) where a b > 0 (the same sign), 0 otherwise (an extremum or a flat side).
  !> Recon_Slope forms a and b and clips a result that is not 0. A NaN one-sided change gives 0 (a b > 0 is false), as
  !> the body before the hook did, so a NaN neighbour leaves no trace in the face value: a NaN in a real cell still
  !> stops the run (Check_And_Fix_State; the pyrolysis remap's block audit), and a wall's ghost is NaN only with a NaN
  !> T_w, which the conduction remap's guard reports (Remap_Table_T_Inside).
  pure function Slope_Limiter ( a, b ) result ( s )
    real(R8), intent(in) :: a, b
    real(R8) :: s
    s = 0.0d0
    if ( a * b > 0.0d0 ) s = 2.0d0 * a * b / ( a + b )
  end function Slope_Limiter


  !> T, matID and old volume of the cell m steps (|m| <= 2) from cell (i, j, k) along direction d in block b: a cell of
  !> the block, or the ghost cell of layer g beyond a block face, with the T and matID the ghost fill left there (a
  !> connection 101/201: the other block's cell; a wall 301-307: 2 T_w - T; any other face: the mirrored cell) and as
  !> volume the start geometry's ghost volume of a connection (the ghost cell of vol_old, which Update_Mesh keeps
  !> before the move) or the mirrored cell's old volume.
  subroutine Line_T ( domain, b, i, j, k, d, m, T, mat, v )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer,  intent(in)  :: b, i, j, k, d, m
    real(R8), intent(out) :: T, mat, v
    integer :: c(3), cm(3), g, ib, dm(3)

    dm   = domain%blk(b)%dim
    c    = [ i, j, k ]
    c(d) = c(d) + m
    T    = domain%blk(b)%T(c(1), c(2), c(3))
    mat  = domain%blk(b)%matID(c(1), c(2), c(3))
    if ( c(d) >= 1 .and. c(d) <= dm(d) ) then
      v = domain%blk(b)%vol_old(c(1), c(2), c(3))
      return
    endif
    cm = [ i, j, k ]
    if ( c(d) < 1 ) then
      g     = 1 - c(d)
      cm(d) = 1
      ib    = Face_Record ( b, dm, cm(1), cm(2), cm(3), d, -1 )
      cm(d) = min( g, dm(d) )
    else
      g     = c(d) - dm(d)
      cm(d) = dm(d)
      ib    = Face_Record ( b, dm, cm(1), cm(2), cm(3), d, +1 )
      cm(d) = max( dm(d) - g + 1, 1 )
    endif
    v = domain%blk(b)%vol_old(cm(1), cm(2), cm(3))
    if ( ib > 0 ) then
      if ( domain%bc(ib)%type == 101 ) v = domain%blk(b)%vol_old(c(1), c(2), c(3))
    endif
  end subroutine Line_T

end module FUSS_Mod_ALE_Remap
