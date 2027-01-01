!> The ablating wall's per-step and per-output bookkeeping: the env values of every 306 face at the step's time, the
!> restart state of the faces, and the two files the faces write.
!>
!> ENV VALUES. The env table of a 306 face (t p_w rhoeUeCH0 h_r q_rad chem
!> hconv T_edge) -- for a coupled ablating wall 307, the exchange values
!> env_now (p_w, rhoeUeCH, h_r, q_rad; chem = 1, hconv = 0), which hydra
!> writes before every FUSS step -- is evaluated ONCE per step, after the clock has advanced to
!> t^(n+1) and before the type-2 pressure solve, which reads the face's p_w as
!> its Dirichlet value: a refresh inside the BC routine (stage time) would hand
!> the backward-Euler p^(n+1) the previous step's p_w, and p-wall on step 1.
!> Every RK stage runs at t^(n+1), so the stored vector is what a stage-time
!> evaluation would give. Also called once at setup, after the clock is set.
!>
!> RESTART STATE. Besides the node positions the solution file carries, a
!> face's balance has state: the recession so far, the wall temperature (the
!> Newton start), the recession rate (it moves the mesh one step later), the
!> blowing correction (the Picard start) and the B'_pg of the last chemistry-
!> on solve (the fractional-chem rule). OUTPUT/<prefix>bc306-state.dat holds
!> them, rewritten at every solution output with 17 significant digits (an
!> exact binary64 round trip: the converged T_w depends on its start at the
!> seb-tol level) and read back when newrun = false.
!>
!> SEB FILE. OUTPUT/<prefix>seb.txt: one row per 306 face per solution output
!> with every term of the last converged balance.
!>
!> RECESSION (law = nodeshift). A block that owns 306
!> faces recedes from that block face: recede_dir(b) is the grid direction of
!> its lines (1..3) and recede_side(b) the face (1 = low index, 2 = high),
!> derived from the 306 face id; 0 = the block does not move. Every step,
!> before the per-block motion law, Compute_Node_Recession turns the faces'
!> recession rates into ONE displacement per surface node: the area-weighted
!> mean rate of every 306 face adjacent to the node, in every block, so that a
!> node shared by two blocks moves identically in both (a per-block law fed
!> per-face rates would tear the mesh). The node moves along its grid line,
!> its normal component -sdot dt. Assert_Interface_Nodes then checks after the
!> move that the four nodes of every 101 face agree bitwise on both sides.
!> A periodic pair (201) joins a node of one face and its image on the other
!> into one surface node whose images move by the image of its displacement
!> (Setup_Recession_Seams, Move_Seam_Node): its faces are checked
!> by images (Mod_Periodic_Checks), not here.
!>
!> SMOOTHING (thesis Eq. 5.1). Before the displacement,
!> the nodal rate is averaged along each surface grid line over
!> smoothing-width nodes (5: nu_k = (nu_k-2 + .. + nu_k+2)/5), in two passes,
!> one per surface direction; at a line end the window keeps the nodes that
!> exist (truncated). The lines are walked on the surface-node map, so a line
!> continues through a 101 seam whatever the index orientation of the next
!> block (from a node to the neighbour that shares no 306 face with the
!> previous one), and a shared node gets one value. Written as nu_k + mean(
!> nu_j - nu_k), so a uniform rate is returned bit for bit.
!> The surface-node map is built once, at setup, by exact coordinate equality
!> of the block-boundary nodes (they come from one MESH/ file); then the
!> periodic seams join the images, and the windows are built on the result.
module FUSS_Mod_Recession
  use FUSS_Mod_MPI, only: fuss_abort, mpi_stop_all
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use FUSS_Series_Data_m, only: time_table_t

  implicit none
  private
  public :: Ablation_Update_Env, Ablation_Stage_Env, Setup_Ablation, Write_Ablation_Outputs
  public :: Setup_Recession, Setup_Recession_Seams, Compute_Node_Recession, Assert_Interface_Nodes, Write_Interface_Flux
  public :: recede_dir, recede_side

  logical, save :: seb_file_started = .false.
  logical, save :: if_file_started  = .false.

  integer, allocatable, save :: recede_dir(:), recede_side(:)

  !> One distinct surface node: its coordinates at setup, every (b, i, j, k)
  !> incarnation, and the bc indices of the 306 faces that contain it.
  type :: surf_node_t
    real(R8) :: x(3) = 0d0
    integer  :: ninc = 0, nface = 0
    integer, allocatable :: inc(:,:)      ! (4, ninc): b, i, j, k
    integer, allocatable :: face(:)       ! bc indices
    ! periodic images (201, Setup_Recession_Seams): ngrp groups of equal coordinates, group gr at
    ! x = Q(:,:,gr) x_1 + c (Q(:,:,1) = I); grp, fgrp the group of each incarnation and face; rep the incarnation whose
    ! line gives the direction (group 1); pslot its slot in seam_e (0: no images)
    integer  :: ngrp = 1, rep = 1, pslot = 0
    integer,  allocatable :: grp(:), fgrp(:)
    real(R8), allocatable :: Q(:,:,:)
  end type surf_node_t
  type(surf_node_t), allocatable, save :: smap(:)

  real(R8), save :: min_thick = 0d0             ! resolved min-thickness [m]
  real(R8), save :: min_thick_restart = -1d0    ! the value bc306-state.dat carried, < 0 = none
  integer,  save :: nstep_mesh = 0              ! nodeshift steps so far (the TEST ONLY perturbation fires at 2)
  !> smoothing windows: win(m, f, n) = the m-th node of the window of surface
  !> node n along its surface direction f (m = 1..h one side, h+1..2h the
  !> other, nearest first; 0 = beyond the line end), h = (smoothing-width-1)/2
  integer, allocatable, save :: win(:,:,:)
  integer, save :: hwin = 0
  !> the corner map of the 306 faces (the surface node of corner q of the o-th 306 face), from Setup_Recession to
  !> Setup_Recession_Seams, which joins the periodic images and builds the windows on it
  integer, allocatable, save :: fc_set(:,:)
  !> surface nodes with periodic images: their number, the segments of their slots by the block of the
  !> representative (3 reals each, nb + 1 offsets) and the line direction of each this step (Allgather_Seam_Lines)
  integer, save :: npcls = 0
  integer,  allocatable, save :: pc_off(:)
  real(R8), allocatable, save :: seam_e(:,:)
  !> TEST ONLY [FUSS-Ablation] coupled-env-file: the exchange values of the
  !> 307 faces of a standalone run (t p_w rhoeUeCH h_r q_rad), one table for
  !> every face (coupled_env), or one per face when the file holds `// face b i
  !> j k f` blocks (env_face, by bc index: hydra's env-dump replayed);
  !> neither = hydra
  type(time_table_t), save :: coupled_env
  type(time_table_t), allocatable, save :: env_face(:)

contains

  !> Env values of every 306 and 307 face at time t (serial; outside the
  !> parallel region). A 307 face takes its exchange values env_now (from the
  !> coupled-env-file table when that TEST ONLY key is set): hydra writes them
  !> before every step, not before FUSS's setup, so at setup (setup = .true.)
  !> a face without them keeps p-wall; at a step it stops the run. A face
  !> block that opens with p_w = 0 (hydra's values at setup) has none before
  !> its second row. With more than one rank, the faces of this rank's blocks
  !> only: hydra writes a 307 face's env_now on the rank of
  !> its block, no other rank reads a face's wall values, and root's outputs
  !> gather them (Gather_Face_Outputs).
  subroutine Ablation_Update_Env ( domain, t, setup )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation
#ifdef USE_MPI
    use FUSS_Mod_MPI,        only: mpi_size_, is_local_block
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    real(R8), intent(in) :: t   ! t^(n+1) in a step (Mod_Explicit), the start time at setup; NOT domain%time,
                                ! which runs at the stage times inside a time-accurate step
    logical, intent(in), optional :: setup
    ! Local
    integer  :: i, ia
    real(R8) :: v(7)
    logical  :: at_setup, early

    if ( .not. obj_ablation%enabled ) return
    at_setup = .false.
    if ( present(setup) ) at_setup = setup
    do i = 1, domain%nbound
#ifdef USE_MPI
      if ( mpi_size_ > 1 .and. .not. is_local_block( domain%bc(i)%b ) ) cycle
#endif
      ia = domain%bc(i)%aux   ! the record's row of the ablating walls' table (read below for 306 and 307 only)
      select case ( domain%bc(i)%type )
        case (306)
          v = domain%bca(ia)%env%eval( t )
          domain%bc(i)%pw        = v(1)
          domain%bca(ia)%rhoeUeCH0 = v(2)
          domain%bca(ia)%hr        = v(3)
          domain%bca(ia)%qrad_env  = v(4)
          domain%bca(ia)%chem      = v(5)
          domain%bca(ia)%hconv_env = v(6)
          domain%bca(ia)%Tedge     = v(7)
        case (307)
          early = .false.
#ifdef USE_MPI
          ! the TEST ONLY table stands for hydra, which writes env_now on the rank
          ! of the face's block only
          if ( mpi_size_ == 1 .or. is_local_block( domain%bc(i)%b ) ) then
#endif
          if ( coupled_env%nrow > 0 ) domain%bca(ia)%env_now = coupled_env%eval( t )
          if ( allocated(env_face) ) then
            domain%bca(ia)%env_now = env_face(i)%eval( t )
            early = env_face(i)%var(1,1) == 0.0d0 .and. t < env_face(i)%time(2)
          endif
#ifdef USE_MPI
          endif
#endif
          if ( early .or. .not. ( domain%bca(ia)%env_now(1) > 0.0d0 ) ) then
            if ( at_setup ) cycle
            write(*,'(A,I0,A)') ' [ERROR] coupled ablating wall (307), bc.txt record ', domain%bc(i)%rec, &
              ': no exchange values (p_w = 0) at this step.'
            if ( early ) then
              write(*,'(A,ES24.16,A,ES24.16,A)') '         t = ', t, &
                ' s precedes the first exchange row of the face''s coupled-env-file block (t = ', env_face(i)%time(2), ' s).'
            else
              write(*,'(A)') '         hydra writes them before every FUSS step; a standalone run needs '// &
                '[FUSS-Ablation] coupled-env-file.'
            endif
            call fuss_abort ( 1 )
          endif
          domain%bc(i)%pw        = domain%bca(ia)%env_now(1)
          domain%bca(ia)%rhoeUeCH0 = domain%bca(ia)%env_now(2)
          domain%bca(ia)%hr        = domain%bca(ia)%env_now(3)
          domain%bca(ia)%qrad_env  = domain%bca(ia)%env_now(4)
          domain%bca(ia)%chem      = 1.0d0
          domain%bca(ia)%hconv_env = 0.0d0
          domain%bca(ia)%Tedge     = domain%bca(ia)%Tinf
      end select
    enddo

  end subroutine Ablation_Update_Env


  !> At each stage of the step a coupler drives stage by stage (Shared_Step_Stage; serial, outside the parallel region):
  !> every 307 face of this rank takes the exchange values the coupler wrote for the stage, env_now(2:4) = rhoeUeCH, h_r,
  !> q_rad. Its p_w, env_now(1), is taken once per step by Ablation_Update_Env, before the type-2 pressure solve: the gas
  !> mass and enthalpy fluxes of the face in the step are those of that solve, and its B' lookup keeps that p_w. A run
  !> whose env_now changes once per step (a standalone one, coupled-env-file) copies here what Ablation_Update_Env copied.
  subroutine Ablation_Stage_Env ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation
#ifdef USE_MPI
    use FUSS_Mod_MPI,        only: mpi_size_, is_local_block
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer :: i, ia

    if ( .not. obj_ablation%enabled ) return
    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 307 ) cycle
#ifdef USE_MPI
      if ( mpi_size_ > 1 .and. .not. is_local_block( domain%bc(i)%b ) ) cycle
#endif
      ia = domain%bc(i)%aux
      domain%bca(ia)%rhoeUeCH0 = domain%bca(ia)%env_now(2)
      domain%bca(ia)%hr        = domain%bca(ia)%env_now(3)
      domain%bca(ia)%qrad_env  = domain%bca(ia)%env_now(4)
    enddo

  end subroutine Ablation_Stage_Env


  !> Once at setup, after Setup_BC: on a restart, the faces' state from
  !> OUTPUT/<prefix>bc306-state.dat (every 306 face must have its row, and
  !> every row its face).
  subroutine Setup_Ablation ( domain, newrun )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation, obj_darcy
    use FUSS_Global_m,       only: FUSS_phase_prefix
    use FUSS_Mod_MPI,        only: mpi_is_root
    use FUSS_Finite_m,       only: Not_Finite
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    logical,                intent(in)    :: newrun
    ! Local
    character(len=512) :: file, line
    integer  :: u, ios, ln, i, b, ii, jj, kk, f, nrows, nval, q, ia
    real(R8) :: v(5), vh(5)
    logical  :: blocks, nohist, behist
    character(len=4), parameter :: hname(5) = [ 'nwh ', 'pw_1', 'pw_2', 't_1 ', 't_2 ' ]
    logical, allocatable :: seen(:)

    ! TEST ONLY coupled-env-file: the exchange values of the 307 faces
    if ( trim(obj_ablation%coupled_env_file) /= 'none' ) then
      if ( obj_ablation%n_coupled == 0 ) then
        write(*,'(A)') ' [ERROR] [FUSS-Ablation] coupled-env-file is set, but bc.txt has no coupled ablating wall (307).'
        call mpi_stop_all ( 'ablating wall set-up error (see above)' )
      endif
      call Load_Face_Blocks ( domain, 'INPUT/'//trim(obj_ablation%coupled_env_file), blocks )
      if ( .not. blocks ) then
        call coupled_env%load( 'INPUT/'//trim(obj_ablation%coupled_env_file), 4 )
        do i = 1, coupled_env%nrow
          v(1:4) = coupled_env%var(:,i)
          if ( .not. ( v(1) > 0.0d0 ) .or. v(2) < 0.0d0 .or. v(4) < 0.0d0 ) then
            write(*,'(A,I0,A)') ' [ERROR] coupled-env-file INPUT/'//trim(obj_ablation%coupled_env_file)//' row ', i, &
              ': needs p_w > 0, rhoeUeCH >= 0 and q_rad >= 0'
            call mpi_stop_all ( 'ablating wall set-up error (see above)' )
          endif
        enddo
      endif
    endif

    if ( .not. obj_ablation%enabled ) return
    if ( newrun ) return

    file = 'OUTPUT/'//trim(FUSS_phase_prefix)//'bc306-state.dat'
    open( newunit=u, file=trim(file), status='old', action='read', iostat=ios )
    if ( ios /= 0 ) then
      write(*,'(A)') ' [ERROR] restart with ablating faces (306): '//trim(file)//' is missing'
      write(*,'(A)') '         it holds each face''s recession, wall temperature, recession rate and Picard start'
      call mpi_stop_all ( 'ablating wall set-up error (see above)' )
    endif
    allocate( seen(domain%nbound) )
    seen = .false.
    nohist = .false. ; behist = .false.
    ln = 0 ; nrows = 0
    do
      read( u, '(A)', iostat=ios ) line
      if ( ios /= 0 ) exit
      ln = ln + 1
      line = adjustl(line)
      if ( line(1:15) == '# min-thickness' ) then
        read( line(16:), *, iostat=ios ) min_thick_restart
        if ( ios /= 0 ) call Fail( 'expected "# min-thickness <value>"' )
        cycle
      endif
      if ( len_trim(line) == 0 .or. line(1:1) == '#' ) cycle
      read( line, *, iostat=ios ) b, ii, jj, kk, f, v
      if ( ios /= 0 ) call Fail( 'expected "b i j k f s_total Tw_prev sdot beta Bpg_lag"' )
      nrows = nrows + 1
      do i = 1, domain%nbound
        if ( domain%bc(i)%type /= 306 .and. domain%bc(i)%type /= 307 ) cycle
        if ( domain%bc(i)%b == b .and. domain%bc(i)%i == ii .and. domain%bc(i)%j == jj .and. &
             domain%bc(i)%k == kk .and. domain%bc(i)%f == f ) exit
      enddo
      if ( i > domain%nbound ) call Fail( 'no 306 or 307 face of bc.txt matches this row' )
      if ( seen(i) ) call Fail( 'a second row for the same face' )
      seen(i) = .true.
      ia = domain%bc(i)%aux
      domain%bca(ia)%s_total = v(1)
      domain%bca(ia)%Tw_prev = v(2)
      domain%bca(ia)%sdot    = v(3)
      domain%bca(ia)%beta    = v(4)
      domain%bca(ia)%Bpg_lag = v(5)
      domain%bcv(domain%bc(i)%val)%Tw_face = v(2)
      ! a 307 row holds the ten values, or fifteen with the exchange history nwh pw_1 pw_2 t_1 t_2 that
      ! time-scheme = tr-bdf2 writes; time-scheme = tr-bdf2 reads it (a row without it, of a backward-euler run: none,
      ! the first step takes the step-end value), backward-euler does not
      if ( domain%bc(i)%type == 307 ) then
        nval = Row_Values( line )
        if ( nval /= 10 .and. nval /= 15 ) then
          write(line,'(A,I0,A)') 'a 307 row holds 10 values, or 15 with the tr-bdf2 exchange history '// &
            '(nwh pw_1 pw_2 t_1 t_2): this one holds ', nval, ' (truncated?)'
          call Fail( trim(line) )
        endif
        if ( nval == 15 .and. .not. obj_darcy%trbdf2 ) behist = .true.
        if ( obj_darcy%trbdf2 ) then
          if ( nval == 15 ) then
            read( line, *, iostat=ios ) b, ii, jj, kk, f, v, vh
            if ( ios /= 0 ) call Fail( 'expected "b i j k f s_total Tw_prev sdot beta Bpg_lag nwh pw_1 pw_2 t_1 t_2"' )
            do q = 1, 5
              if ( Not_Finite( vh(q) ) ) call Fail( 'the tr-bdf2 exchange history holds a value that is not finite '// &
                '(NaN or infinity): '//trim(hname(q)) )
            enddo
            if ( vh(1) /= 0.0d0 .and. vh(1) /= 1.0d0 .and. vh(1) /= 2.0d0 ) &
              call Fail( 'nwh, the count of the tr-bdf2 exchange history, is not 0, 1 or 2' )
            domain%bca(ia)%nwh = nint( vh(1) )
            domain%bca(ia)%pwh = vh(2:3) ; domain%bca(ia)%twh = vh(4:5)
          else
            domain%bca(ia)%nwh = 0
            nohist = .true.
          endif
        endif
      endif
    enddo
    close( u )
    if ( nohist .and. mpi_is_root ) write(*,'(A)') ' [NOTICE] '//trim(file)// &
      ' carries no tr-bdf2 exchange history of the 307 faces: their first step takes the step-end value'
    if ( behist .and. mpi_is_root ) write(*,'(A)') ' [NOTICE] '//trim(file)// &
      ' carries the tr-bdf2 exchange history of the 307 faces: time-scheme = backward-euler does not read it'
    do i = 1, domain%nbound
      if ( ( domain%bc(i)%type == 306 .or. domain%bc(i)%type == 307 ) .and. .not. seen(i) ) then
        write(*,'(A,I0,A)') ' [ERROR] '//trim(file)//': no row for the 306 face of bc.txt record ', domain%bc(i)%rec, &
          ' (written by a run with another bc.txt?)'
        call mpi_stop_all ( 'ablating wall set-up error (see above)' )
      endif
    enddo

  contains

    subroutine Fail ( reason )
      character(len=*), intent(in) :: reason
      write(*,'(A,I0,A)') ' [ERROR] '//trim(file)//' line ', ln, ': '//reason
      call mpi_stop_all ( 'ablating wall set-up error (see above)' )
    end subroutine Fail

    !> The number of list-directed values on a line: blank-, tab- or comma-separated tokens (as IO_BC's Count_Tokens).
    pure integer function Row_Values ( text ) result ( n )
      character(len=*), intent(in) :: text
      integer :: c
      logical :: intok
      n = 0 ; intok = .false.
      do c = 1, len_trim(text)
        if ( text(c:c) == ' ' .or. text(c:c) == ',' .or. text(c:c) == char(9) ) then
          intok = .false.
        elseif ( .not. intok ) then
          n = n + 1 ; intok = .true.
        endif
      enddo
    end function Row_Values

  end subroutine Setup_Ablation


  !> The `// face b i j k f` blocks of a coupled-env-file (hydra's
  !> env-dump replayed in a standalone run). Such a line opens the block of
  !> one 307 face (its bc indices, as in bc306-state.dat and hydra's
  !> wall-file); the rows below it, `t p_w rhoeUeCH h_r q_rad`, are that
  !> face's table (linear in t, clamped, as the one-table file). Every 307 face
  !> has exactly one block. A block's first row may carry p_w = 0: no exchange
  !> values yet, hydra's state at FUSS's setup (Ablation_Update_Env). Other
  !> `//` lines are comments. A file without a `// face` line is the one-table
  !> file: found = .false., and nothing is checked here.
  subroutine Load_Face_Blocks ( domain, file, found )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in)  :: domain
    character(len=*),       intent(in)  :: file
    logical,                intent(out) :: found
    ! Local
    character(len=1024) :: line, t, s
    integer  :: u, ios, ln, nb, nr, k, i, ib, r, orphan
    integer,  allocatable :: key(:,:), hline(:), owner(:), rline(:)
    real(R8), allocatable :: rows(:,:)
    real(R8) :: v(5)

    found = .false.
    open( newunit=u, file=trim(file), status='old', action='read', iostat=ios )
    if ( ios /= 0 ) return                   ! the one-table loader names the file
    allocate( key(5,16), hline(16), rows(5,64), owner(64), rline(64) )
    nb = 0 ; nr = 0 ; ln = 0 ; orphan = 0
    do
      read( u, '(A)', iostat=ios ) line
      if ( ios /= 0 ) exit
      ln = ln + 1
      t = adjustl(line)
      if ( len_trim(t) == 0 ) cycle
      if ( t(1:2) == '//' ) then
        s = adjustl(t(3:))
        if ( s(1:4) /= 'face' .or. s(5:5) /= ' ' ) cycle      ! a comment
        if ( nb == size(key,2) ) call Grow_Blocks ()
        nb = nb + 1
        hline(nb) = ln
        read( s(5:), *, iostat=ios ) key(:,nb)
        if ( ios /= 0 ) call Fail( 'a block header is "// face b i j k f": five integers, the bc indices of a 307 face' )
        cycle
      endif
      if ( nb == 0 ) then
        if ( orphan == 0 ) orphan = ln
        cycle
      endif
      read( t, *, iostat=ios ) v
      if ( ios /= 0 ) call Fail( 'expected 5 numbers (t p_w rhoeUeCH h_r q_rad)' )
      if ( any( v /= v ) .or. any( abs(v) > huge(1.0d0) ) ) call Fail( 'value is not finite' )
      if ( nr > 0 ) then
        if ( owner(nr) == nb .and. v(1) <= rows(1,nr) ) call Fail( 't must increase strictly from row to row' )
      endif
      if ( nr == size(rows,2) ) call Grow_Rows ()
      nr = nr + 1
      rows(:,nr) = v
      owner(nr) = nb
      rline(nr) = ln
    enddo
    close( u )
    if ( nb == 0 ) return
    found = .true.
    if ( orphan > 0 ) then
      ln = orphan
      call Fail( 'a row before the first "// face" line: with face blocks, every row belongs to the block above it' )
    endif

    allocate( env_face(domain%nbound) )
    do k = 1, nb
      ln = hline(k)
      write(s,'(A,5(1X,I0),A)') '"// face', key(:,k), '"'
      if ( count( owner(1:nr) == k ) < 2 ) call Fail( 'the block '//trim(s)//' has fewer than two rows' )
      ib = 0
      do i = 1, domain%nbound
        if ( domain%bc(i)%type /= 307 ) cycle
        if ( domain%bc(i)%b == key(1,k) .and. domain%bc(i)%i == key(2,k) .and. domain%bc(i)%j == key(3,k) .and. &
             domain%bc(i)%k == key(4,k) .and. domain%bc(i)%f == key(5,k) ) then
          ib = i
          exit
        endif
      enddo
      if ( ib == 0 ) call Fail( 'the block '//trim(s)//' names no coupled ablating wall (307) of bc.txt' )
      if ( env_face(ib)%nrow > 0 ) call Fail( 'a second block for the 307 face '//trim(s) )
      env_face(ib)%n    = 4
      env_face(ib)%nrow = count( owner(1:nr) == k )
      allocate( env_face(ib)%time(env_face(ib)%nrow), env_face(ib)%var(4, env_face(ib)%nrow) )
      r = 0
      do i = 1, nr
        if ( owner(i) /= k ) cycle
        r = r + 1
        env_face(ib)%time(r)  = rows(1,i)
        env_face(ib)%var(:,r) = rows(2:5,i)
        if ( ( .not. ( rows(2,i) > 0.0d0 ) .and. .not. ( r == 1 .and. rows(2,i) == 0.0d0 ) ) .or. &
             rows(3,i) < 0.0d0 .or. rows(5,i) < 0.0d0 ) then
          ln = rline(i)
          call Fail( 'needs p_w > 0 (p_w = 0 only on the first row of a block: no exchange values yet), '// &
                     'rhoeUeCH >= 0 and q_rad >= 0' )
        endif
      enddo
    enddo
    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 307 .or. env_face(i)%nrow > 0 ) cycle
      write(*,'(A,I0,A,5(1X,I0),A)') ' [ERROR] coupled-env-file '//trim(file)//': no "// face" block for the 307 face '// &
        'of bc.txt record ', domain%bc(i)%rec, ' ("// face', domain%bc(i)%b, domain%bc(i)%i, domain%bc(i)%j, domain%bc(i)%k, &
        domain%bc(i)%f, '"); with face blocks every 307 face needs exactly one'
      call mpi_stop_all ( 'ablating wall set-up error (see above)' )
    enddo

  contains

    subroutine Fail ( reason )
      character(len=*), intent(in) :: reason
      write(*,'(A,I0,A)') ' [ERROR] coupled-env-file '//trim(file)//' line ', ln, ': '//reason
      call mpi_stop_all ( 'ablating wall set-up error (see above)' )
    end subroutine Fail

    subroutine Grow_Blocks ()
      integer, allocatable :: ki(:,:), hi(:)
      allocate( ki(5, 2*size(key,2)), hi(2*size(key,2)) )
      ki(:,1:size(key,2)) = key
      hi(1:size(key,2))   = hline
      call move_alloc( ki, key )
      call move_alloc( hi, hline )
    end subroutine Grow_Blocks

    subroutine Grow_Rows ()
      real(R8), allocatable :: tr(:,:)
      integer,  allocatable :: to(:), tl(:)
      allocate( tr(5, 2*size(rows,2)), to(2*size(rows,2)), tl(2*size(rows,2)) )
      tr(:,1:size(rows,2)) = rows
      to(1:size(rows,2))   = owner
      tl(1:size(rows,2))   = rline
      call move_alloc( tr, rows )
      call move_alloc( to, owner )
      call move_alloc( tl, rline )
    end subroutine Grow_Rows

  end subroutine Load_Face_Blocks


  !> At every solution output, on every rank (the faces' state of the other ranks'
  !> blocks travels to root first; root writes): the seb.txt rows and
  !> the restart state.
  subroutine Write_Ablation_Outputs ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation, obj_sim_param, obj_darcy, obj_io
    use FUSS_Global_m,       only: FUSS_phase_prefix
    use FUSS_Mod_MPI,        only: mpi_is_root, is_local_block
#ifdef USE_MPI
    use FUSS_Mod_MPI,        only: mpi_size_
#endif
    use Lib_AtomicFile,      only: atomic_part_name, atomic_commit, atomic_abort
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    character(len=512) :: file
    character(len=:), allocatable :: part   ! the name the restart state is written under (Lib_AtomicFile of ORION)
    integer :: u, ios, i, n
    real(R8), allocatable :: tc(:)   ! T of each 306 / 307 face's cell, in bc order (seb.txt's T_c)

    if ( .not. obj_ablation%enabled ) return
    n = 0
    do i = 1, domain%nbound
      if ( domain%bc(i)%type == 306 .or. domain%bc(i)%type == 307 ) n = n + 1
    enddo
    allocate ( tc(n) )
#ifdef USE_MPI
    if ( mpi_size_ > 1 ) call Gather_Face_Outputs ( domain, 1, tc )
#endif
    if ( .not. mpi_is_root ) return

    ! seb.txt: appended, header on a new run's first write
    file = 'OUTPUT/'//trim(FUSS_phase_prefix)//'seb.txt'
    if ( .not. seb_file_started ) then
      if ( obj_sim_param%newrun ) then
        open( newunit=u, file=trim(file), status='replace', action='write', iostat=ios )
        if ( ios == 0 ) write(u,'(A)') '# time b i j k f T_w T_c beta Bpg Bch h_w rhoeUeCH0 h_r mdot_pg mdot_ch iter '// &
          'nclamp_p nclamp_Bg nclamp_T nclamp_rc  cond conv adv_pg adv_ch alpha_qrad eps_Tinf4 m_eps_Tw4 F   (SI)'
      else
        open( newunit=u, file=trim(file), status='unknown', position='append', action='write', iostat=ios )
      endif
      seb_file_started = .true.
    else
      open( newunit=u, file=trim(file), status='old', position='append', action='write', iostat=ios )
    endif
    if ( ios /= 0 ) then
      write(*,'(A)') ' [ERROR] ablating wall: cannot open '//trim(file)
      call fuss_abort ( 1 )
    endif
    n = 0
    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 306 .and. domain%bc(i)%type /= 307 ) cycle
      n = n + 1
      associate ( bc => domain%bc(i), ab => domain%bca(domain%bc(i)%aux) )
        if ( is_local_block(bc%b) ) tc(n) = domain%blk(bc%b)%T(bc%i,bc%j,bc%k)
        write(u,'(ES24.16,5I8,10ES24.16,5I8,8ES24.16)') domain%time, bc%b, bc%i, bc%j, bc%k, bc%f, &
          ab%Tw_prev, tc(n), ab%beta, ab%Bpg, ab%Bch, ab%hw, ab%rhoeUeCH0, ab%hr, &
          bc%mdot_pg, ab%mdot_ch, ab%seb_iter, ab%nclamp, ab%seb
      end associate
    enddo
    close(u)

    ! bc306-state.dat: the restart state, rewritten at every output. As the field, wall and diagnostic files
    ! (atomic-output): written under a temporary name (bc306-state.part.dat) and renamed over the previous file, forced
    ! to the disk first with true; written in place with false
    file = 'OUTPUT/'//trim(FUSS_phase_prefix)//'bc306-state.dat'
    part = atomic_part_name( trim(file), trim(obj_io%atomic_output) )
    open( newunit=u, file=part, status='replace', action='write', iostat=ios )
    if ( ios /= 0 ) then
      write(*,'(A)') ' [ERROR] ablating wall: cannot open '//part
      call fuss_abort ( 1 )
    endif
    if ( obj_darcy%trbdf2 ) then
      write(u,'(A)') '# b i j k f s_total Tw_prev sdot beta Bpg_lag   (307 faces, time-scheme = tr-bdf2: + nwh pw_1 pw_2 t_1 t_2)'
    else
      write(u,'(A)') '# b i j k f s_total Tw_prev sdot beta Bpg_lag'
    endif
    write(u,'(A,ES24.16)') '# min-thickness ', min_thick
    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 306 .and. domain%bc(i)%type /= 307 ) cycle
      associate ( bc => domain%bc(i), ab => domain%bca(domain%bc(i)%aux) )
        if ( obj_darcy%trbdf2 .and. bc%type == 307 ) then
          ! the exchange history of the face (nwh pw_1 pw_2 t_1 t_2) for a continuous restart
          write(u,'(5I8,10ES24.16)') bc%b, bc%i, bc%j, bc%k, bc%f, ab%s_total, ab%Tw_prev, ab%sdot, ab%beta, ab%Bpg_lag, &
            real(ab%nwh, R8), ab%pwh, ab%twh
        else
          write(u,'(5I8,5ES24.16)') bc%b, bc%i, bc%j, bc%k, bc%f, ab%s_total, ab%Tw_prev, ab%sdot, ab%beta, ab%Bpg_lag
        endif
      end associate
    enddo
    ! The complete file takes the place of the previous one; a close or a rename that fails leaves the previous file
    ! (atomic_commit and atomic_abort remove the temporary one) and stops the run, as a file that cannot be opened
    close( u, iostat=ios )
    if ( ios == 0 ) then
      ios = atomic_commit( part, trim(file), trim(obj_io%atomic_output) )
    else
      call atomic_abort( part, trim(file) )
    endif
    if ( ios /= 0 ) then
      write(*,'(A,I0,A)') ' [ERROR] ablating wall: '//trim(file)//' was not replaced (status ', ios, ')'
      call fuss_abort ( 1 )
    endif

  end subroutine Write_Ablation_Outputs


  !> Once at setup, after Setup_BC and the bc-level checks, law = nodeshift
  !> only, on every rank and on the full mesh (before the remote blocks are freed). The receding face of every block,
  !> the surface-node map, its rules -- (a) the 306 patch
  !> is closed across 101 interfaces, (b) blocks sharing a receding line give
  !> it the same length -- and the resolved min-thickness.
  subroutine Setup_Recession ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_mesh_motion, obj_ablation
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer :: i, b, f, n, nb, nbn, nsf, q, r, lo, ii, jj, kk, nd(3,4), cnt
    integer, allocatable :: bid(:,:), perm(:), sfi(:), sperm(:), pnode(:)
    real(R8), allocatable :: bx(:,:), sx(:,:)
    real(R8) :: L1, L2, hmin
    logical :: bad, found

    if ( trim(obj_mesh_motion%law) /= 'nodeshift' ) return
    nb = domain%nb
    if ( allocated(recede_dir) ) deallocate( recede_dir, recede_side )
    allocate( recede_dir(nb), recede_side(nb) )
    recede_dir = 0 ; recede_side = 0
    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 306 ) cycle
      b = domain%bc(i)%b ; f = domain%bc(i)%f
      recede_dir(b)  = ( f + 1 ) / 2
      recede_side(b) = 2 - mod( f, 2 )
    enddo

    ! every block-boundary node, sorted by its coordinates
    nbn = 0
    do b = 1, nb
      nbn = nbn + n_boundary_nodes( domain%blk(b)%dim )
    enddo
    allocate( bx(3,nbn), bid(4,nbn), perm(nbn) )
    n = 0
    do b = 1, nb
      do kk = 0, domain%blk(b)%dim(3) ; do jj = 0, domain%blk(b)%dim(2) ; do ii = 0, domain%blk(b)%dim(1)
        if ( ii == 0 .or. ii == domain%blk(b)%dim(1) .or. jj == 0 .or. jj == domain%blk(b)%dim(2) .or. &
             kk == 0 .or. kk == domain%blk(b)%dim(3) ) then
          n = n + 1
          bx(:,n)  = domain%blk(b)%node(ii,jj,kk)%c
          bid(:,n) = [ b, ii, jj, kk ]
        endif
      enddo ; enddo ; enddo
    enddo
    call sort_coords( bx, perm )

    ! the (306 face, node) pairs, sorted by the node's coordinates: equal
    ! coordinates are one surface node
    nsf = 4 * obj_ablation%n_faces
    allocate( sx(3,nsf), sfi(nsf), sperm(nsf) )
    n = 0
    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 306 ) cycle
      call face_nodes( domain%bc(i)%f, domain%bc(i)%i, domain%bc(i)%j, domain%bc(i)%k, nd )
      do q = 1, 4
        n = n + 1
        sx(:,n) = domain%blk(domain%bc(i)%b)%node(nd(1,q),nd(2,q),nd(3,q))%c
        sfi(n) = i
      enddo
    enddo
    nsf = n
    call sort_coords( sx(:,1:nsf), sperm(1:nsf) )
    cnt = 0
    do n = 1, nsf
      if ( n == 1 ) then
        cnt = 1
      elseif ( any( sx(:,sperm(n)) /= sx(:,sperm(n-1)) ) ) then
        cnt = cnt + 1
      endif
    enddo
    if ( allocated(smap) ) deallocate( smap )
    allocate( smap(cnt), pnode(nsf) )
    cnt = 0
    do n = 1, nsf
      if ( n == 1 ) then
        cnt = 1
      elseif ( any( sx(:,sperm(n)) /= sx(:,sperm(n-1)) ) ) then
        cnt = cnt + 1
      endif
      smap(cnt)%x = sx(:,sperm(n))
      call push_face( smap(cnt), sfi(sperm(n)) )
      pnode(sperm(n)) = cnt
    enddo

    ! incarnations: the boundary nodes with the same coordinates
    do n = 1, size(smap)
      lo = first_not_below( bx, perm, smap(n)%x )
      smap(n)%ninc = 0
      do r = lo, nbn
        if ( any( bx(:,perm(r)) /= smap(n)%x ) ) exit
        call push_inc( smap(n), bid(:,perm(r)) )
      enddo
    enddo

    ! rule (a): every incarnation sits on a 306 face of its own block
    bad = .false.
    do n = 1, size(smap)
      do r = 1, smap(n)%ninc
        found = .false.
        do q = 1, smap(n)%nface
          if ( domain%bc(smap(n)%face(q))%b == smap(n)%inc(1,r) ) found = .true.
        enddo
        if ( .not. found ) then
          write(*,'(A,I0,A,3ES14.6,A)') ' [ERROR] law = nodeshift: block ', smap(n)%inc(1,r), &
            ' shares the node (', smap(n)%x, ') of a 306 face but has no 306 face containing it:'
          write(*,'(A)') '         the 306 patch must be closed across 101 interfaces.'
          bad = .true.
        endif
      enddo
      if ( bad ) exit
    enddo
    ! rule (b): a node shared by receding blocks ends lines of the same length
    if ( .not. bad ) then
      do n = 1, size(smap)
        if ( smap(n)%ninc < 2 ) cycle
        L1 = line_length( domain, smap(n)%inc(:,1) )
        do r = 2, smap(n)%ninc
          L2 = line_length( domain, smap(n)%inc(:,r) )
          if ( L2 /= L1 ) then
            write(*,'(A,I0,A,I0,A,3ES14.6,A)') ' [ERROR] law = nodeshift: blocks ', smap(n)%inc(1,1), ' and ', &
              smap(n)%inc(1,r), ' share the receding node (', smap(n)%x, ') on lines of different length'
            write(*,'(A,2ES24.16,A)') '         (', L1, L2, ' m): the interface nodes would move apart.'
            bad = .true.
            exit
          endif
        enddo
        if ( bad ) exit
      enddo
    endif
    if ( bad ) call mpi_stop_all ( 'ablating wall set-up error (see above)' )

    ! min-thickness: the key, else the value a restart carried, else 10 x the
    ! smallest cell on the receding lines of this (new) run's mesh, capped at
    ! half the shortest receding line (10 cells of a coarse line can be longer
    ! than the line: 4 cells of 5 mm would give 50 mm on a 20 mm line)
    if ( obj_ablation%min_thickness > 0.0d0 ) then
      min_thick = obj_ablation%min_thickness
    elseif ( min_thick_restart >= 0.0d0 ) then
      min_thick = min_thick_restart
    else
      hmin = huge(1.0d0) ; L1 = huge(1.0d0)
      do n = 1, size(smap)
        do r = 1, smap(n)%ninc
          hmin = min( hmin, line_min_cell( domain, smap(n)%inc(:,r) ) )
          L1   = min( L1, line_length( domain, smap(n)%inc(:,r) ) )
        enddo
      enddo
      min_thick = min( 10.0d0 * hmin, 0.5d0 * L1 )
    endif
    write(*,'(A,I0,A,I0,A,ES12.4,A)') '   Receding blocks (nodeshift)   ', count( recede_dir > 0 ), &
      ', surface nodes ', size(smap), ', min-thickness ', min_thick, ' m'

    ! the corner map (pair 4 (o - 1) + q is corner q of the o-th 306 face): Setup_Recession_Seams builds the
    ! smoothing windows on it, after Setup_Metrics, once the periodic seams have joined the images
    if ( allocated(fc_set) ) deallocate( fc_set )
    allocate( fc_set(4, nsf/4) )
    fc_set = reshape( pnode(1:nsf), [4, nsf/4] )

  end subroutine Setup_Recession


  !> Once per step, from Update_Mesh, before the per-block law: the recession
  !> so far, then every surface node's displacement into blk%node_disp of
  !> every incarnation, and the consumed-block stop. Serial (Update_Mesh runs
  !> outside the parallel region).
  subroutine Compute_Node_Recession ( domain, dt )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation
    use FUSS_Lib_BC_Fluxes,  only: Face_Index
#ifdef USE_MPI
    use FUSS_Mod_MPI,        only: mpi_size_, is_local_block
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    real(R8),               intent(in)    :: dt
    ! Local
    integer  :: i, b, n, q, r, dr, fi, fj, fk, inc(4), nb_idx(3), ia
    real(R8) :: A, sum_a, sum_as, sdn, nrm(3), e(3), xs(3), cosang, disp(3), L
    real(R8), allocatable :: sdn_n(:)
#ifdef USE_MPI
    integer  :: rloc

    ! every 306 face's rate, area and normal, from the rank of its block: the
    ! recession and the nodal rates below run over every face on every rank
    if ( mpi_size_ > 1 ) call Allgather_306_State ( domain )
    ! the line direction of every surface node with periodic images, from the rank of its representative's block
    ! every rank moves a node and its images by the same displacement
    if ( mpi_size_ > 1 .and. npcls > 0 ) call Allgather_Seam_Lines ( domain )
#endif

    ! the recession rates (TEST ONLY override) and the recession so far
    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 306 ) cycle
      ia = domain%bc(i)%aux
      if ( obj_ablation%sdot_override >= 0.0d0 ) domain%bca(ia)%sdot = obj_ablation%sdot_override
      domain%bca(ia)%s_total = domain%bca(ia)%s_total + domain%bca(ia)%sdot * dt
    enddo

    do b = 1, domain%nb
      if ( recede_dir(b) == 0 ) cycle
      do r = 0, domain%blk(b)%dim(3) ; do q = 0, domain%blk(b)%dim(2) ; do n = 0, domain%blk(b)%dim(1)
        domain%blk(b)%node_disp(n,q,r)%c = 0.0d0
      enddo ; enddo ; enddo
    enddo

    ! the nodal rates: the area-weighted mean of the adjacent 306 faces, then
    ! the smoothing along the surface lines
    allocate( sdn_n(size(smap)) )
    do n = 1, size(smap)
      sum_a = 0.0d0 ; sum_as = 0.0d0
      do q = 1, smap(n)%nface
        associate ( bc => domain%bc(smap(n)%face(q)) )
          call Face_Index ( bc%f, dr, bc%i, bc%j, bc%k, fi, fj, fk )
          A = domain%blk(bc%b)%dir(dr)%f(fi,fj,fk)%A
          sum_a  = sum_a  + A
          sum_as = sum_as + A * domain%bca(bc%aux)%sdot
        end associate
      enddo
      sdn_n(n) = sum_as / sum_a
    enddo
    if ( hwin > 0 ) then
      call Smooth_Pass ( sdn_n, 1 )
      call Smooth_Pass ( sdn_n, 2 )
    endif

    do n = 1, size(smap)
      sdn = sdn_n(n)
      if ( sdn == 0.0d0 ) cycle               ! no motion: the nodes stay bitwise
      if ( smap(n)%ngrp > 1 ) then             ! a node with periodic images (201)
        call Move_Seam_Node ( domain, n, sdn, dt )
        cycle
      endif
      nrm = 0.0d0
      do q = 1, smap(n)%nface
        associate ( bc => domain%bc(smap(n)%face(q)) )
          call Face_Index ( bc%f, dr, bc%i, bc%j, bc%k, fi, fj, fk )
          A = domain%blk(bc%b)%dir(dr)%f(fi,fj,fk)%A
          nrm = nrm + A * domain%blk(bc%b)%dir(dr)%f(fi,fj,fk)%N * real( 1 - 2 * mod(bc%f,2), R8 )
        end associate
      enddo
      nrm = nrm / norm2( nrm )
      ! the line direction, from the node toward its neighbour on the line
      inc = smap(n)%inc(:,1)
#ifdef USE_MPI
      ! with more than one rank, from the first incarnation in a block of this rank
      ! (the shared nodes, and with them a shared node's line neighbour, agree bitwise in
      ! every block: Assert_Interface_Nodes); a node no block of this rank holds is skipped
      if ( mpi_size_ > 1 ) then
        rloc = 0
        do r = 1, smap(n)%ninc
          if ( is_local_block( smap(n)%inc(1,r) ) ) then
            rloc = r
            exit
          endif
        enddo
        if ( rloc == 0 ) cycle
        inc = smap(n)%inc(:,rloc)
      endif
#endif
      b = inc(1)
      xs = domain%blk(b)%node(inc(2),inc(3),inc(4))%c
      nb_idx = inc(2:4)
      if ( recede_side(b) == 2 ) then
        nb_idx(recede_dir(b)) = nb_idx(recede_dir(b)) - 1
      else
        nb_idx(recede_dir(b)) = nb_idx(recede_dir(b)) + 1
      endif
      e = domain%blk(b)%node(nb_idx(1),nb_idx(2),nb_idx(3))%c - xs
      e = e / norm2( e )
      cosang = abs( dot_product( nrm, e ) )
      disp = ( sdn * dt / cosang ) * e
      do r = 1, smap(n)%ninc
        inc = smap(n)%inc(:,r)
#ifdef USE_MPI
        if ( mpi_size_ > 1 .and. .not. is_local_block(inc(1)) ) cycle   ! moved and checked by its own rank
#endif
        domain%blk(inc(1))%node_disp(inc(2),inc(3),inc(4))%c = disp
        L = line_length( domain, inc )
        if ( L - norm2( disp ) <= min_thick ) then
          write(*,'(A,I0,A,3(I0,A))') ' [ERROR] ablating block consumed: block ', inc(1), ', surface node (', &
            inc(2), ',', inc(3), ',', inc(4), ')'
          write(*,'(A,ES12.4,A,ES12.4,A)') '         the receding line would keep ', L - norm2( disp ), &
            ' m, at or below min-thickness ', min_thick, ' m'
          call fuss_abort ( 1 )
        endif
      enddo
    enddo

  end subroutine Compute_Node_Recession


#ifdef USE_MPI
  !> Every 306 face's recession rate, area and outward normal from the rank that owns
  !> its block, on every rank: the rates for the recession so far,
  !> the area and normal into this rank's copy of the block's face metrics (kept for
  !> a block that owns 306 faces, deallocate_remote_computation_data), where the nodal
  !> averages read them. Exact copies; collective; once a step, before the averages.
  !> The buffer holds the 306 records only, in bc order, five values each.
  subroutine Allgather_306_State ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Lib_BC_Fluxes, only: Face_Index
    use FUSS_Mod_MPI,       only: is_local_block, mpi_allgather_block_segments
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer  :: b, i, lower, upper, dr, fi, fj, fk, o, n
    integer  :: off(domain%nb + 1)
    real(R8), allocatable :: v(:)

    n = 0
    upper = 0
    do b = 1, domain%nb
      off(b) = 5 * n
      lower = upper + 1
      upper = upper + sum( domain%n_bf(b,:) )
      do i = lower, upper
        if ( domain%bc(i)%type == 306 ) n = n + 1
      enddo
    enddo
    off(domain%nb + 1) = 5 * n
    allocate( v(5 * max(n, 1)) )
    v = 0.0d0
    n = 0
    upper = 0
    do b = 1, domain%nb
      lower = upper + 1
      upper = upper + sum( domain%n_bf(b,:) )
      do i = lower, upper
        if ( domain%bc(i)%type /= 306 ) cycle
        o = 5 * n
        n = n + 1
        if ( .not. is_local_block(b) ) cycle
        call Face_Index ( domain%bc(i)%f, dr, domain%bc(i)%i, domain%bc(i)%j, domain%bc(i)%k, fi, fj, fk )
        v(o+1)   = domain%bca(domain%bc(i)%aux)%sdot
        v(o+2)   = domain%blk(b)%dir(dr)%f(fi,fj,fk)%A
        v(o+3:o+5) = domain%blk(b)%dir(dr)%f(fi,fj,fk)%N
      enddo
    enddo
    call mpi_allgather_block_segments ( v, off )
    n = 0
    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 306 ) cycle
      o = 5 * n
      n = n + 1
      b = domain%bc(i)%b
      if ( is_local_block(b) ) cycle
      call Face_Index ( domain%bc(i)%f, dr, domain%bc(i)%i, domain%bc(i)%j, domain%bc(i)%k, fi, fj, fk )
      domain%bca(domain%bc(i)%aux)%sdot = v(o+1)
      domain%blk(b)%dir(dr)%f(fi,fj,fk)%A = v(o+2)
      domain%blk(b)%dir(dr)%f(fi,fj,fk)%N = v(o+3:o+5)
    enddo
    deallocate( v )
  end subroutine Allgather_306_State


  !> The state of every 306 / 307 face (nv = 25 values) and the TEST ONLY 101 interface
  !> fluxes (3 values) from the rank that owns the face's block to root, for root's
  !> seb.txt, bc306-state.dat and interface-flux.txt. Exact copies. The ablating faces' state is
  !> unpacked into root's records and table rows of the other ranks' blocks; the interface fluxes are handed to the
  !> caller as gathered (vq on root: three values per 101 record, in bc order), root having no row of a connection
  !> it does not work on (keep_own_rows). Collective. The buffer
  !> holds the records of the output only (306 and 307, or 101), in bc order.
  !> With the faces' state, the temperature of each face's cell too: into tc on root, one entry per 306 / 307
  !> record in bc order (root holds no temperature of the other ranks' blocks).
  subroutine Gather_Face_Outputs ( domain, which, tc, vq )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    use FUSS_Mod_MPI, only: is_local_block, mpi_is_root, mpi_gather_block_segments
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer, intent(in) :: which      ! 1: the ablating faces' state, 2: the interface fluxes
    real(R8), intent(inout), optional :: tc(:)   ! which = 1, root: T of the face's cell, per 306 / 307 record
    real(R8), allocatable, intent(out), optional :: vq(:)   ! which = 2, root: q_if, qm_if, qh_if per 101 record
    integer  :: b, i, lower, upper, o, nv, n
    integer  :: off(domain%nb + 1)
    real(R8), allocatable :: v(:)

    nv = 25
    if ( which == 1 .and. obj_darcy%trbdf2 ) nv = 30   ! tr-bdf2: a 307 face's nwh, pwh, twh
    if ( which == 1 ) nv = nv + 1                      ! last, T of the face's cell
    if ( which == 2 ) nv = 3
    n = 0
    upper = 0
    do b = 1, domain%nb
      off(b) = nv * n
      lower = upper + 1
      upper = upper + sum( domain%n_bf(b,:) )
      do i = lower, upper
        if ( Listed( domain%bc(i)%type ) ) n = n + 1
      enddo
    enddo
    off(domain%nb + 1) = nv * n
    allocate( v(nv * max(n, 1)) )
    v = 0.0d0
    n = 0
    upper = 0
    do b = 1, domain%nb
      lower = upper + 1
      upper = upper + sum( domain%n_bf(b,:) )
      do i = lower, upper
        if ( .not. Listed( domain%bc(i)%type ) ) cycle
        o = nv * n
        n = n + 1
        if ( .not. is_local_block(b) ) cycle
        associate ( bc => domain%bc(i) )
          if ( which == 1 ) then
            associate ( ab => domain%bca(bc%aux) )
              v(o+1:o+25) = [ ab%Tw_prev, ab%beta, ab%Bpg, ab%Bch, ab%hw, bc%mdot_pg, ab%mdot_ch, real(ab%seb_iter, R8), &
                              real(ab%nclamp, R8), ab%seb, ab%Bpg_lag, ab%sdot, ab%s_total, ab%rhoeUeCH0, ab%hr ]
              if ( obj_darcy%trbdf2 ) v(o+26:o+30) = [ real(ab%nwh, R8), ab%pwh, ab%twh ]
            end associate
            v(o+nv) = domain%blk(b)%T(bc%i,bc%j,bc%k)
          else
            v(o+1:o+3) = [ domain%bcc(bc%aux)%q_if, domain%bcc(bc%aux)%qm_if, domain%bcc(bc%aux)%qh_if ]
          endif
        end associate
      enddo
    enddo
    call mpi_gather_block_segments ( v, off )
    if ( which == 2 ) then
      if ( mpi_is_root .and. present(vq) ) call move_alloc ( v, vq )
    elseif ( mpi_is_root ) then
      n = 0
      do i = 1, domain%nbound
        if ( .not. Listed( domain%bc(i)%type ) ) cycle
        o = nv * n
        n = n + 1
        if ( which == 1 .and. present(tc) ) tc(n) = v(o+nv)
        if ( is_local_block( domain%bc(i)%b ) ) cycle
        associate ( bc => domain%bc(i) )
          associate ( ab => domain%bca(bc%aux) )
            ab%Tw_prev = v(o+1) ; ab%beta = v(o+2) ; ab%Bpg = v(o+3) ; ab%Bch = v(o+4) ; ab%hw = v(o+5)
            bc%mdot_pg = v(o+6) ; ab%mdot_ch = v(o+7) ; ab%seb_iter = nint(v(o+8)) ; ab%nclamp = nint(v(o+9:o+12))
            ab%seb = v(o+13:o+20) ; ab%Bpg_lag = v(o+21) ; ab%sdot = v(o+22) ; ab%s_total = v(o+23)
            ab%rhoeUeCH0 = v(o+24) ; ab%hr = v(o+25)        ! the env values seb.txt prints (Ablation_Update_Env)
            if ( obj_darcy%trbdf2 ) then
              ab%nwh = nint(v(o+26)) ; ab%pwh = v(o+27:o+28) ; ab%twh = v(o+29:o+30)
            endif
          end associate
        end associate
      enddo
    endif
    if ( allocated(v) ) deallocate( v )

  contains

    !> A record of the output: 306 and 307 for the ablating faces' state, 101 for the interface fluxes
    logical function Listed ( t )
      integer, intent(in) :: t
      if ( which == 1 ) then
        Listed = t == 306 .or. t == 307
      else
        Listed = t == 101
      endif
    end function Listed
  end subroutine Gather_Face_Outputs
#endif


  !> The smoothing windows of every surface node (setup, law = nodeshift):
  !> fc(q, o) = the surface node of corner q of the o-th 306 face, corners in
  !> face_nodes' order (0,0) (1,0) (0,1) (1,1) of the face's two transverse
  !> directions, so the face's edges along direction 1 are corners 1-2 and
  !> 3-4, along direction 2 corners 1-3 and 2-4. A node's window along its
  !> direction f starts from its edge neighbour along f in its first face and
  !> walks both ways: the next node after (prev, cur) is the neighbour of cur
  !> that shares no 306 face with prev (on a quad surface, the node straight
  !> ahead), until the line ends or h nodes are taken.
  subroutine Setup_Smoothing ( fc )
    use FUSS_Config_Types_m, only: obj_ablation
    implicit none
    integer, intent(in) :: fc(:,:)
    ! Local
    integer :: nn, o, n, f, m, q, a, prev, cur, nxt, side, first
    integer, allocatable :: nbr(:,:), nnb(:), firstf(:)
    integer, parameter :: MAXNB = 16
    integer, parameter :: EDGES(2,4) = reshape( [1,2, 3,4, 1,3, 2,4], [2,4] )   ! dir 1: 1-2, 3-4; dir 2: 1-3, 2-4

    hwin = ( obj_ablation%smoothing_width - 1 ) / 2
    if ( allocated(win) ) deallocate( win )
    if ( hwin <= 0 ) return
    nn = size(smap)
    allocate( nbr(MAXNB, nn), nnb(nn), win(2*hwin, 2, nn), firstf(nn) )
    nbr = 0 ; nnb = 0 ; win = 0 ; firstf = 0
    do o = 1, size(fc, 2)
      do q = 1, 4
        call add_nbr( fc(EDGES(1,q),o), fc(EDGES(2,q),o) )
        call add_nbr( fc(EDGES(2,q),o), fc(EDGES(1,q),o) )
        if ( firstf(fc(q,o)) == 0 ) firstf(fc(q,o)) = o
      enddo
    enddo
    do n = 1, nn
      first = firstf(n)
      do f = 1, 2
        ! the edge neighbour of n along direction f in the first face containing n
        a = 0
        do q = 1, 2
          if ( fc(EDGES(1,2*(f-1)+q),first) == n ) a = fc(EDGES(2,2*(f-1)+q),first)
          if ( fc(EDGES(2,2*(f-1)+q),first) == n ) a = fc(EDGES(1,2*(f-1)+q),first)
        enddo
        do side = 1, 2
          prev = n
          cur  = a
          if ( side == 2 ) cur = straight( a, n )          ! the other side: ahead of n, coming from a
          if ( side == 2 ) prev = n
          do m = 1, hwin
            if ( cur == 0 ) exit
            win( (side-1)*hwin + m, f, n ) = cur
            nxt  = straight( prev, cur )
            prev = cur
            cur  = nxt
          enddo
        enddo
      enddo
    enddo

  contains

    subroutine add_nbr ( u, v )
      integer, intent(in) :: u, v
      if ( any( nbr(1:nnb(u), u) == v ) ) return
      if ( nnb(u) == MAXNB ) then
        write(*,'(A,I0,A)') ' [ERROR] smoothing: surface node ', u, ' has too many neighbours (not a quad surface)'
        call mpi_stop_all ( 'ablating wall set-up error (see above)' )
      endif
      nnb(u) = nnb(u) + 1
      nbr(nnb(u), u) = v
    end subroutine add_nbr

    !> the neighbour of cur that shares no 306 face with prev (0 = none)
    integer function straight ( prev, cur ) result ( nx )
      integer, intent(in) :: prev, cur
      integer :: k
      nx = 0
      if ( prev == 0 .or. cur == 0 ) return
      do k = 1, nnb(cur)
        if ( nbr(k,cur) == prev ) cycle
        if ( share_face( nbr(k,cur), prev ) ) cycle
        nx = nbr(k,cur)
        return
      enddo
    end function straight

    logical function share_face ( u, v )
      integer, intent(in) :: u, v
      integer :: k
      share_face = .false.
      do k = 1, smap(u)%nface
        if ( any( smap(v)%face(1:smap(v)%nface) == smap(u)%face(k) ) ) then
          share_face = .true.
          return
        endif
      enddo
    end function share_face

  end subroutine Setup_Smoothing


  !> One smoothing pass along surface direction f: nu_n + mean over the
  !> window (n itself and its existing window nodes) of nu_j - nu_n.
  subroutine Smooth_Pass ( v, f )
    real(R8), intent(inout) :: v(:)
    integer,  intent(in)    :: f
    real(R8) :: w(size(v)), dsum
    integer  :: n, m, cnt
    do n = 1, size(v)
      dsum = 0.0d0 ; cnt = 1
      do m = 1, 2*hwin
        if ( win(m,f,n) == 0 ) cycle
        dsum = dsum + ( v(win(m,f,n)) - v(n) )
        cnt  = cnt + 1
      enddo
      w(n) = v(n) + dsum / real( cnt, R8 )
    enddo
    v = w
  end subroutine Smooth_Pass


  !> After the move and the exchange of the node planes between the ranks, before
  !> the ghost metrics are rebuilt: the four nodes of every 101 face of this rank's
  !> blocks agree bitwise with its partner's (as sorted coordinate triples), else
  !> the run stops (exit code 1) -- across ranks too: the partner block's planes
  !> 0..gc of the face, its own face nodes among them, came in exchange_node_planes.
  !> TEST ONLY: perturb-interface-node moves one shared node of the lowest
  !> receding block by 1e-12 m in x at step 2 (on that block's rank).
  subroutine Assert_Interface_Nodes ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation
#ifdef USE_MPI
    use FUSS_Mod_MPI,        only: mpi_size_, is_local_block
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    integer  :: i, q, br, nd(3,4), ns(3,4)
    real(R8) :: xa(3,4), xb(3,4)
    integer  :: pa(4), pb(4)

    nstep_mesh = nstep_mesh + 1
    if ( obj_ablation%perturb_interface_node .and. nstep_mesh == 2 ) then
      br = 0
      do i = 1, domain%nb
        if ( recede_dir(i) > 0 ) then
          br = i
          exit
        endif
      enddo
#ifdef USE_MPI
      if ( mpi_size_ > 1 .and. br > 0 ) then
        if ( .not. is_local_block(br) ) br = 0
      endif
#endif
      do i = 1, domain%nbound
        if ( domain%bc(i)%type /= 101 .or. domain%bc(i)%per /= 0 .or. domain%bc(i)%b /= br ) cycle
        call face_nodes( domain%bc(i)%f, domain%bc(i)%i, domain%bc(i)%j, domain%bc(i)%k, nd )
        domain%blk(br)%node(nd(1,1),nd(2,1),nd(3,1))%c(1) = domain%blk(br)%node(nd(1,1),nd(2,1),nd(3,1))%c(1) + 1.0d-12
        write(*,'(A,I0,A,3(I0,A))') '   TEST ONLY perturb-interface-node: block ', br, ', node (', &
          nd(1,1), ',', nd(2,1), ',', nd(3,1), ') moved by 1e-12 m in x'
        exit
      enddo
    endif

    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 101 ) cycle
      if ( domain%bc(i)%per /= 0 ) cycle      ! a periodic face (201): images, not shared nodes (Check_Periodic_Faces)
#ifdef USE_MPI
      if ( mpi_size_ > 1 .and. .not. is_local_block( domain%bc(i)%b ) ) cycle   ! the block's own rank checks it
#endif
      associate ( bc => domain%bc(i) )
        call face_nodes( bc%f,  bc%i,  bc%j,  bc%k,  nd )
        call face_nodes( bc%fs, bc%is, bc%js, bc%ks, ns )
        do q = 1, 4
          xa(:,q) = domain%blk(bc%b )%node(nd(1,q),nd(2,q),nd(3,q))%c
          xb(:,q) = domain%blk(bc%bs)%node(ns(1,q),ns(2,q),ns(3,q))%c
        enddo
        call sort_coords( xa, pa )
        call sort_coords( xb, pb )
        do q = 1, 4
          if ( any( xa(:,pa(q)) /= xb(:,pb(q)) ) ) then
            write(*,'(A,I0,A,I0,A)') ' [ERROR] the mesh tore at a block interface: blocks ', bc%b, ' and ', bc%bs, &
              ' no longer share a node of their 101 face'
            write(*,'(A,3ES24.16)') '         block side: ', xa(:,pa(q))
            write(*,'(A,3ES24.16)') '         other side: ', xb(:,pb(q))
            write(*,'(A,4(I0,A))')  '         bc.txt record ', domain%bc(i)%rec, ', cell (', bc%i, ',', bc%j, ',', bc%k, ')'
            call fuss_abort ( 1 )
          endif
        enddo
      end associate
    enddo

  end subroutine Assert_Interface_Nodes


  !> TEST ONLY (dump-interface-flux): at every solution output, one row per
  !> 101 face with the flux BC_Connection put into the residual (and, type 2,
  !> the Darcy mass and enthalpy fluxes), for the pairing check of the
  !> receding conjugate case. On every rank: the other ranks' faces travel to
  !> root first; root writes.
  subroutine Write_Interface_Flux ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_ablation, obj_sim_param
    use FUSS_Global_m,       only: FUSS_phase_prefix
    use FUSS_Mod_MPI,        only: mpi_is_root
#ifdef USE_MPI
    use FUSS_Mod_MPI,        only: mpi_size_
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    character(len=512) :: file
    integer :: u, ios, i, n
    real(R8) :: q(3)
    real(R8), allocatable :: vq(:)   ! several ranks: the gathered fluxes, three per 101 record in bc order

    if ( .not. obj_ablation%dump_interface_flux ) return
#ifdef USE_MPI
    if ( mpi_size_ > 1 ) call Gather_Face_Outputs ( domain, 2, vq = vq )
#endif
    if ( .not. mpi_is_root ) return
    file = 'OUTPUT/'//trim(FUSS_phase_prefix)//'interface-flux.txt'
    if ( .not. if_file_started .and. obj_sim_param%newrun ) then
      open( newunit=u, file=trim(file), status='replace', action='write', iostat=ios )
      if ( ios == 0 ) write(u,'(A)') '# time b i j k f bs is js ks fs q_if qm_if qh_if   (W, kg/s, W through the face)'
    else
      open( newunit=u, file=trim(file), status='unknown', position='append', action='write', iostat=ios )
    endif
    if_file_started = .true.
    if ( ios /= 0 ) then
      write(*,'(A)') ' [ERROR] cannot open '//trim(file)
      call fuss_abort ( 1 )
    endif
    n = 0
    do i = 1, domain%nbound
      if ( domain%bc(i)%type /= 101 ) cycle
      n = n + 1
      associate ( bc => domain%bc(i) )
        if ( allocated(vq) ) then
          q = vq(3*n-2 : 3*n)
        else
          q = [ domain%bcc(bc%aux)%q_if, domain%bcc(bc%aux)%qm_if, domain%bcc(bc%aux)%qh_if ]
        endif
        write(u,'(ES24.16,10I8,3ES24.16)') domain%time, bc%b, bc%i, bc%j, bc%k, bc%f, bc%bs, bc%is, bc%js, bc%ks, &
          bc%fs, q
      end associate
    enddo
    close( u )

  end subroutine Write_Interface_Flux


  !> Once at setup, law = nodeshift, after Setup_Metrics of the finest level (its pairs of periodic faces, domain%per),
  !> on every rank and on the full mesh (deallocate_remote_computation_data keeps the nodes of every block): the
  !> periodic seams of the receding surface (201), then the smoothing windows.
  !>
  !> A receding surface that a periodic pair cuts is one surface in the ring of copies that the pair stands for: a node
  !> of face f and its image on face fs (x_f = R x_fs + t) are one surface node. Every 306 corner on face f of a periodic
  !> record is paired with the corner of face fs whose image by the pair's motion lies within the pair's tolerance
  !> (MISFIT_MAX half cells, Lib_Periodic), and the surface nodes so paired are joined. The groups of a joined node (its
  !> nodes of equal coordinates, as Setup_Recession found them) keep the rotation Q that turns the vectors of the first
  !> group into theirs (x_gr = Q x_1 + c; Q = R^T for the image on face fs of a node of face f). Compute_Node_Recession
  !> (Move_Seam_Node) then sums the faces of every group into the normal (Q^T N), takes the line direction of the
  !> representative incarnation (the first of group 1) on every rank, and moves the incarnations of group gr by Q d: the
  !> two faces stay images and the pair keeps its set-up motion (Mod_Periodic_Checks). The smoothing lines run on across
  !> the seam: the walk follows the faces of the joined node. Stops (every rank, from the same data):
  !>  - (a') a 306 corner on a periodic face whose image on the other face is no 306 corner: the receding patch must be
  !>    closed across the periodic seam, as across a block connection (rule (a));
  !>  - (b') the line of an image incarnation differs in length from the representative's by more than the tolerance
  !>    (absolute, MISFIT_MAX of the smallest half cell of the pairs: rule (b) is bitwise, (b') cannot be; lines that
  !>    differ within it make the images drift by about |d| s dL / L^2 a step, which the per-step check of the pairs,
  !>    Mod_Periodic_Checks, stops once it grows past the set-up bound);
  !>  - a node that is its own periodic image (equal coordinates by two paths that turn vectors differently: a receding
  !>    node on the axis of a rotational pair). Not built: an axisymmetric wedge takes symmetry faces (300). A defensive
  !>    stop without a test: a sector meshed to the axis (R0 = 0) stops earlier today, at
  !>    Check_Folded_Cells (Setup_Metrics) when the axis nodes of a cell differ, and at MORPH's corner-Jacobian check of
  !>    the first step when they coincide; only a non-degenerate block with the axis on an edge could reach it.
  !> Without a periodic record this only builds the smoothing windows, from the corner map of Setup_Recession.
  subroutine Setup_Recession_Seams ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_mesh_motion
    use FUSS_Lib_Periodic,   only: Periodic_Move, MISFIT_MAX
    use FUSS_Mod_MPI,        only: mpi_is_root
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer  :: i, g, q, p, a, c, k, n, r, s, b, ne, nn, nset, nchg, pmin, gi, ni, nf
    integer  :: nd(3,4), ns(3,4)
    integer, allocatable :: ea(:), ec(:), eg(:), root(:), newid(:), nslot(:)
    logical, allocatable :: has(:)
    real(R8), allocatable :: cQ(:,:,:)
    real(R8) :: xa(3,4), xb(3,4), d, dmin, tol, tolg, L1, L2, I3(3,3)
    type(surf_node_t), allocatable :: jm(:)

    if ( trim(obj_mesh_motion%law) /= 'nodeshift' ) return
    npcls = 0
    if ( .not. any( domain%bc(:)%per > 0 ) ) then
      call Setup_Smoothing ( fc_set )
      return
    endif
    nn  = size(smap)
    ! rule (b') (step 5): an absolute tolerance on the line lengths, that of the tightest pair (rule (b) is bitwise, (b')
    ! cannot be: the image's line is rotated); a step 1 edge takes its own pair's (tolg)
    tol = MISFIT_MAX * minval( domain%per(:)%hmin )
    I3  = 0.0d0
    I3(1,1) = 1.0d0 ; I3(2,2) = 1.0d0 ; I3(3,3) = 1.0d0

    ! 1. the seam edges (a, c, g): a surface node a at a corner of face f of a periodic record of pair g, and the surface
    !    node c at the corner of face fs that the pair's motion takes there, x_a = R_g x_c + t_g
    allocate( ea(4*domain%nbound), ec(4*domain%nbound), eg(4*domain%nbound) )
    ne = 0
    do i = 1, domain%nbound
      g = domain%bc(i)%per
      if ( g <= 0 ) cycle
      call face_nodes ( domain%bc(i)%f,  domain%bc(i)%i,  domain%bc(i)%j,  domain%bc(i)%k,  nd )
      call face_nodes ( domain%bc(i)%fs, domain%bc(i)%is, domain%bc(i)%js, domain%bc(i)%ks, ns )
      do q = 1, 4
        xa(:,q) = domain%blk(domain%bc(i)%b )%node(nd(1,q),nd(2,q),nd(3,q))%c
        xb(:,q) = domain%blk(domain%bc(i)%bs)%node(ns(1,q),ns(2,q),ns(3,q))%c
      enddo
      tolg = MISFIT_MAX * domain%per(g)%hmin                   ! the set-up tolerance of this record's pair
      do q = 1, 4
        a = Surface_Node_At ( xa(:,q) )
        if ( a == 0 ) cycle                                    ! not a node of the receding surface
        dmin = huge(1.0d0) ; pmin = 1
        do p = 1, 4
          d = norm2( xa(:,q) - Periodic_Move( domain%per(g), xb(:,p) ) )
          if ( d < dmin ) then
            dmin = d ; pmin = p
          endif
        enddo
        if ( dmin > tolg ) then                                ! the pair, not the 306 patch
          write(*,'(A,I0,A,3ES14.6,A)') ' [ERROR] law = nodeshift: bc.txt record ', domain%bc(i)%rec, &
            ': the receding surface node (', &
            xa(:,q), ') lies on a periodic face (201)'
          write(*,'(A,ES10.3,A,ES10.3,A)') '         and no corner of the other face of its record has its image there '// &
            '(nearest ', dmin, ' m, tolerance ', tolg, ' m = MISFIT_MAX of the pair''s half cell): the corner nodes of '// &
            'the two faces are not images, although their face centres were at set-up (Setup_Periodic).'
          call mpi_stop_all ( 'ablating wall set-up error (see above)' )
        endif
        c = Surface_Node_At ( xb(:,pmin) )
        if ( c == 0 ) then
          write(*,'(A,I0,A,3ES14.6,A)') ' [ERROR] law = nodeshift: bc.txt record ', domain%bc(i)%rec, &
            ': the receding surface node (', &
            xa(:,q), ') lies on a periodic face (201)'
          write(*,'(A,ES10.3,A,ES10.3,A)') '         and its image on the other face of the pair (', dmin, &
            ' m away, tolerance ', tolg, ' m) is no node of a 306 face: the 306 patch '// &
            'must be closed across periodic faces, as across 101 interfaces.'
          call mpi_stop_all ( 'ablating wall set-up error (see above)' )
        endif
        ne = ne + 1 ; ea(ne) = a ; ec(ne) = c ; eg(ne) = g
      enddo
    enddo

    ! 2. the joined nodes: every surface node takes the smallest surface node joined to it (its root)
    allocate( root(nn) )
    root = [( n, n = 1, nn )]
    nchg = 1
    do while ( nchg > 0 )
      nchg = 0
      do k = 1, ne
        s = min( root(ea(k)), root(ec(k)) )
        if ( root(ea(k)) /= s ) then
          root(ea(k)) = s ; nchg = nchg + 1
        endif
        if ( root(ec(k)) /= s ) then
          root(ec(k)) = s ; nchg = nchg + 1
        endif
      enddo
    enddo

    ! 3. the rotation of every surface node relative to its root: I at the root, Q_c = R_g^T Q_a along an edge; every
    !    edge must agree with it (else the node is its own image)
    allocate( cQ(3,3,nn), has(nn) )
    has = .false.
    do n = 1, nn
      if ( root(n) == n ) then
        cQ(:,:,n) = I3 ; has(n) = .true.
      endif
    enddo
    nchg = 1
    do while ( nchg > 0 )
      nchg = 0
      do k = 1, ne
        a = ea(k) ; c = ec(k)
        if ( has(a) .and. .not. has(c) ) then
          cQ(:,:,c) = matmul( transpose( domain%per(eg(k))%R ), cQ(:,:,a) ) ; has(c) = .true. ; nchg = nchg + 1
        elseif ( has(c) .and. .not. has(a) ) then
          cQ(:,:,a) = matmul( domain%per(eg(k))%R, cQ(:,:,c) ) ; has(a) = .true. ; nchg = nchg + 1
        endif
      enddo
    enddo
    do k = 1, ne
      if ( norm2( matmul( transpose( domain%per(eg(k))%R ), cQ(:,:,ea(k)) ) - cQ(:,:,ec(k)) ) > 2.0d0 * MISFIT_MAX ) then
        write(*,'(A,3ES14.6,A)') ' [ERROR] law = nodeshift: the receding surface node (', smap(ea(k))%x, &
          ') is its own periodic image (it lies on the axis of a periodic pair, 201).'
        write(*,'(A)') '         Its displacement would have to be its own image: not built. An axisymmetric wedge takes '// &
          'symmetry faces (300).'
        call mpi_stop_all ( 'ablating wall set-up error (see above)' )
      endif
    enddo

    ! 4. the joined map, one node per root in the order of the roots; group gr of a node = its gr-th surface node
    allocate( newid(nn) )
    nset = 0
    do n = 1, nn
      if ( root(n) == n ) then
        nset = nset + 1 ; newid(n) = nset
      endif
    enddo
    do n = 1, nn
      newid(n) = newid(root(n))
    enddo
    allocate( jm(nset) )
    jm(:)%ngrp = 0
    do n = 1, nn
      s = newid(n)
      jm(s)%ngrp  = jm(s)%ngrp  + 1
      jm(s)%ninc  = jm(s)%ninc  + smap(n)%ninc
      jm(s)%nface = jm(s)%nface + smap(n)%nface
    enddo
    do s = 1, nset
      allocate( jm(s)%inc(4,jm(s)%ninc), jm(s)%grp(jm(s)%ninc), jm(s)%face(jm(s)%nface), jm(s)%fgrp(jm(s)%nface), &
                jm(s)%Q(3,3,jm(s)%ngrp) )
      jm(s)%ngrp = 0 ; jm(s)%ninc = 0 ; jm(s)%nface = 0
    enddo
    do n = 1, nn                                     ! n ascending: the root of a set (its smallest node) comes first
      s = newid(n)
      if ( root(n) == n ) jm(s)%x = smap(n)%x
      jm(s)%ngrp = jm(s)%ngrp + 1
      gi = jm(s)%ngrp
      jm(s)%Q(:,:,gi) = cQ(:,:,n)
      ni = jm(s)%ninc ; nf = jm(s)%nface
      jm(s)%inc(:,ni+1:ni+smap(n)%ninc) = smap(n)%inc(:,1:smap(n)%ninc)
      jm(s)%grp(ni+1:ni+smap(n)%ninc)   = gi
      jm(s)%face(nf+1:nf+smap(n)%nface) = smap(n)%face(1:smap(n)%nface)
      jm(s)%fgrp(nf+1:nf+smap(n)%nface) = gi
      jm(s)%ninc  = ni + smap(n)%ninc
      jm(s)%nface = nf + smap(n)%nface
    enddo

    ! 5. rule (b'): the line of an image incarnation as long as the representative's within tol, absolute (rule (b)
    !    compared the equal ones bitwise)
    do s = 1, nset
      if ( jm(s)%ngrp == 1 ) cycle
      L1 = line_length( domain, jm(s)%inc(:,1) )
      do r = 2, jm(s)%ninc
        if ( jm(s)%grp(r) == 1 ) cycle
        L2 = line_length( domain, jm(s)%inc(:,r) )
        if ( abs( L2 - L1 ) > tol ) then
          write(*,'(A,I0,A,I0,A,3ES14.6,A)') ' [ERROR] law = nodeshift: blocks ', jm(s)%inc(1,1), ' and ', &
            jm(s)%inc(1,r), ' hold the receding node (', jm(s)%x, ') and its periodic image (201) on lines of '// &
            'different length'
          write(*,'(A,2ES24.16,A)') '         (', L1, L2, ' m): the two faces of the pair would stop being images.'
          call mpi_stop_all ( 'ablating wall set-up error (see above)' )
        endif
      enddo
    enddo

    ! 6. the joined map in place, the corner map in its numbering, and the slots of the joined nodes with images, block
    !    of the representative after block (the segments of Allgather_Seam_Lines)
    call move_alloc( jm, smap )
    do n = 1, size(fc_set,2)
      do q = 1, 4
        fc_set(q,n) = newid( fc_set(q,n) )
      enddo
    enddo
    if ( allocated(pc_off) ) deallocate( pc_off )
    if ( allocated(seam_e) ) deallocate( seam_e )
    allocate( pc_off(domain%nb + 1), nslot(domain%nb) )
    nslot = 0
    do s = 1, size(smap)
      if ( smap(s)%ngrp > 1 ) nslot( smap(s)%inc(1,1) ) = nslot( smap(s)%inc(1,1) ) + 1
    enddo
    pc_off(1) = 0
    do b = 1, domain%nb
      pc_off(b+1) = pc_off(b) + 3 * nslot(b)
    enddo
    npcls = pc_off(domain%nb + 1) / 3
    nslot = 0
    do s = 1, size(smap)
      if ( smap(s)%ngrp == 1 ) cycle
      b = smap(s)%inc(1,1)
      nslot(b) = nslot(b) + 1
      smap(s)%pslot = pc_off(b) / 3 + nslot(b)
    enddo
    allocate( seam_e(3, max(npcls, 1)) )
    seam_e = 0.0d0
    if ( mpi_is_root .and. npcls > 0 ) write(*,'(A,I0,A,I0,A)') '   Periodic seams (201)          ', npcls, &
      ' surface nodes joined with their images, ', size(smap), ' surface nodes'

    call Setup_Smoothing ( fc_set )

  contains

    !> The surface node at exactly x (smap is in lexicographic order of x, Setup_Recession), 0 = none
    integer function Surface_Node_At ( x ) result ( m )
      real(R8), intent(in) :: x(3)
      integer :: lo, hi, mid
      lo = 1 ; hi = size(smap) + 1
      do while ( lo < hi )
        mid = ( lo + hi ) / 2
        if ( lex_lt( smap(mid)%x, x ) ) then
          lo = mid + 1
        else
          hi = mid
        endif
      enddo
      m = 0
      if ( lo <= size(smap) ) then
        if ( all( smap(lo)%x == x ) ) m = lo
      endif
    end function Surface_Node_At

  end subroutine Setup_Recession_Seams


  !> One step of a surface node with periodic images (Setup_Recession_Seams), from Compute_Node_Recession:
  !> the normal from the faces of every group turned into the frame of the first group (Q^T N), the line direction of the
  !> representative incarnation (with more than one rank the copy of Allgather_Seam_Lines, from the rank of its block:
  !> every rank moves the node and its images by the same displacement, as one rank does), and the displacement Q d of
  !> the incarnations of group gr: a node and its image move by images. The consumed-block stop as for every node.
  subroutine Move_Seam_Node ( domain, n, sdn, dt )
    use FUSS_Advanced_Types_m
    use FUSS_Lib_BC_Fluxes, only: Face_Index
#ifdef USE_MPI
    use FUSS_Mod_MPI,       only: mpi_size_, is_local_block
#endif
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    integer,  intent(in) :: n
    real(R8), intent(in) :: sdn, dt
    ! Local
    integer  :: q, r, gq, dr, fi, fj, fk, inc(4)
    real(R8) :: A, nrm(3), e(3), cosang, disp(3), dg(3), L

    nrm = 0.0d0
    do q = 1, smap(n)%nface
      associate ( bc => domain%bc(smap(n)%face(q)) )
        call Face_Index ( bc%f, dr, bc%i, bc%j, bc%k, fi, fj, fk )
        A  = domain%blk(bc%b)%dir(dr)%f(fi,fj,fk)%A
        gq = smap(n)%fgrp(q)
        if ( gq > 1 ) then
          nrm = nrm + A * matmul( transpose( smap(n)%Q(:,:,gq) ), domain%blk(bc%b)%dir(dr)%f(fi,fj,fk)%N ) &
                    * real( 1 - 2 * mod(bc%f,2), R8 )
        else
          nrm = nrm + A * domain%blk(bc%b)%dir(dr)%f(fi,fj,fk)%N * real( 1 - 2 * mod(bc%f,2), R8 )
        endif
      end associate
    enddo
    nrm = nrm / norm2( nrm )
#ifdef USE_MPI
    if ( mpi_size_ > 1 ) then
      e = seam_e(:,smap(n)%pslot)
    else
      e = Line_Direction ( domain, smap(n)%inc(:,smap(n)%rep) )
    endif
#else
    e = Line_Direction ( domain, smap(n)%inc(:,smap(n)%rep) )
#endif
    cosang = abs( dot_product( nrm, e ) )
    disp = ( sdn * dt / cosang ) * e
    do r = 1, smap(n)%ninc
      inc = smap(n)%inc(:,r)
#ifdef USE_MPI
      if ( mpi_size_ > 1 .and. .not. is_local_block(inc(1)) ) cycle   ! moved and checked by its own rank
#endif
      if ( smap(n)%grp(r) > 1 ) then
        dg = matmul( smap(n)%Q(:,:,smap(n)%grp(r)), disp )
      else
        dg = disp
      endif
      domain%blk(inc(1))%node_disp(inc(2),inc(3),inc(4))%c = dg
      L = line_length( domain, inc )
      if ( L - norm2( dg ) <= min_thick ) then
        write(*,'(A,I0,A,3(I0,A))') ' [ERROR] ablating block consumed: block ', inc(1), ', surface node (', &
          inc(2), ',', inc(3), ',', inc(4), ')'
        write(*,'(A,ES12.4,A,ES12.4,A)') '         the receding line would keep ', L - norm2( dg ), &
          ' m, at or below min-thickness ', min_thick, ' m'
        call fuss_abort ( 1 )
      endif
    enddo

  end subroutine Move_Seam_Node


  !> The unit direction of the receding line at the surface node inc = (b, i, j, k), from the node toward its
  !> neighbour on the line (the expression of Compute_Node_Recession).
  function Line_Direction ( domain, inc ) result ( e )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    integer,                intent(in) :: inc(4)
    real(R8) :: e(3)
    ! Local
    integer :: b, nb_idx(3)

    b = inc(1)
    nb_idx = inc(2:4)
    if ( recede_side(b) == 2 ) then
      nb_idx(recede_dir(b)) = nb_idx(recede_dir(b)) - 1
    else
      nb_idx(recede_dir(b)) = nb_idx(recede_dir(b)) + 1
    endif
    e = domain%blk(b)%node(nb_idx(1),nb_idx(2),nb_idx(3))%c - domain%blk(b)%node(inc(2),inc(3),inc(4))%c
    e = e / norm2( e )

  end function Line_Direction


#ifdef USE_MPI
  !> The line direction of every surface node with periodic images from the rank of its representative's
  !> block, on every rank (seam_e): Move_Seam_Node moves the node and its images by the same displacement on every rank.
  !> Exact copies; collective; once a step, after Allgather_306_State.
  subroutine Allgather_Seam_Lines ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Mod_MPI, only: is_local_block, mpi_allgather_block_segments
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer  :: n, s
    real(R8), allocatable :: v(:)

    allocate( v(max(3*npcls, 1)) )
    v = 0.0d0
    do n = 1, size(smap)
      s = smap(n)%pslot
      if ( s == 0 ) cycle
      if ( .not. is_local_block( smap(n)%inc(1,smap(n)%rep) ) ) cycle
      v(3*s-2:3*s) = Line_Direction ( domain, smap(n)%inc(:,smap(n)%rep) )
    enddo
    call mpi_allgather_block_segments ( v, pc_off )
    seam_e(:,1:npcls) = reshape( v(1:3*npcls), [3, npcls] )
    deallocate( v )

  end subroutine Allgather_Seam_Lines
#endif


  ! ---------------------------------------------------------------------------

  !> The 4 nodes (i, j, k) of face f of cell (ci, cj, ck).
  pure subroutine face_nodes ( f, ci, cj, ck, nd )
    integer, intent(in)  :: f, ci, cj, ck
    integer, intent(out) :: nd(3,4)
    integer :: a, b, q
    q = 0
    do b = 0, 1
      do a = 0, 1
        q = q + 1
        select case ( f )
          case (1:2) ; nd(:,q) = [ ci - mod(f,2), cj - 1 + a, ck - 1 + b ]
          case (3:4) ; nd(:,q) = [ ci - 1 + a, cj - mod(f,2), ck - 1 + b ]
          case default ; nd(:,q) = [ ci - 1 + a, cj - 1 + b, ck - mod(f,2) ]
        end select
      enddo
    enddo
  end subroutine face_nodes


  pure integer function n_boundary_nodes ( d ) result ( n )
    integer, intent(in) :: d(3)
    n = ( d(1) + 1 ) * ( d(2) + 1 ) * ( d(3) + 1 ) - max( d(1) - 1, 0 ) * max( d(2) - 1, 0 ) * max( d(3) - 1, 0 )
  end function n_boundary_nodes


  !> Length of the receding line through the surface node inc = (b, i, j, k):
  !> the sum of its segments from the pinned face to that node.
  function line_length ( domain, inc ) result ( L )
    use FUSS_Advanced_Types_m
    type(FUSS_domain_type), intent(in) :: domain
    integer,                intent(in) :: inc(4)
    real(R8) :: L
    integer  :: b, d, m, n, a(3), c(3)
    b = inc(1) ; d = recede_dir(b) ; n = domain%blk(b)%dim(d)
    L = 0.0d0
    a = inc(2:4)
    do m = 1, n
      ! segment m from the pinned face (the face opposite the 306 face), toward the surface: the order of the
      ! library's line law, so that two blocks whose lines run the opposite way sum the same segments in one order
      if ( recede_side(b) == 2 ) then
        a(d) = m - 1 ; c = a ; c(d) = m
      else
        a(d) = n - m + 1 ; c = a ; c(d) = n - m
      endif
      L = L + norm2( domain%blk(b)%node(c(1),c(2),c(3))%c - domain%blk(b)%node(a(1),a(2),a(3))%c )
    enddo
  end function line_length


  !> The shortest cell along that line.
  function line_min_cell ( domain, inc ) result ( h )
    use FUSS_Advanced_Types_m
    type(FUSS_domain_type), intent(in) :: domain
    integer,                intent(in) :: inc(4)
    real(R8) :: h
    integer  :: b, d, m, a(3), c(3)
    b = inc(1) ; d = recede_dir(b)
    h = huge(1.0d0)
    a = inc(2:4)
    do m = 1, domain%blk(b)%dim(d)
      a(d) = m - 1 ; c = a ; c(d) = m
      h = min( h, norm2( domain%blk(b)%node(c(1),c(2),c(3))%c - domain%blk(b)%node(a(1),a(2),a(3))%c ) )
    enddo
  end function line_min_cell


  subroutine push_face ( sn, i )
    type(surf_node_t), intent(inout) :: sn
    integer,           intent(in)    :: i
    integer, allocatable :: tmp(:)
    if ( .not. allocated(sn%face) ) allocate( sn%face(4) )
    if ( sn%nface == size(sn%face) ) then
      allocate( tmp(2*size(sn%face)) ) ; tmp(1:sn%nface) = sn%face(1:sn%nface) ; call move_alloc( tmp, sn%face )
    endif
    sn%nface = sn%nface + 1
    sn%face(sn%nface) = i
  end subroutine push_face


  subroutine push_inc ( sn, id )
    type(surf_node_t), intent(inout) :: sn
    integer,           intent(in)    :: id(4)
    integer, allocatable :: tmp(:,:)
    if ( .not. allocated(sn%inc) ) allocate( sn%inc(4,4) )
    if ( sn%ninc == size(sn%inc,2) ) then
      allocate( tmp(4,2*size(sn%inc,2)) ) ; tmp(:,1:sn%ninc) = sn%inc(:,1:sn%ninc) ; call move_alloc( tmp, sn%inc )
    endif
    sn%ninc = sn%ninc + 1
    sn%inc(:,sn%ninc) = id
  end subroutine push_inc


  pure logical function lex_lt ( a, b )
    real(R8), intent(in) :: a(3), b(3)
    if ( a(1) /= b(1) ) then
      lex_lt = a(1) < b(1)
    elseif ( a(2) /= b(2) ) then
      lex_lt = a(2) < b(2)
    else
      lex_lt = a(3) < b(3)
    endif
  end function lex_lt


  !> perm = the columns of x in lexicographic order (a stable merge sort).
  subroutine sort_coords ( x, perm )
    real(R8), intent(in)  :: x(:,:)
    integer,  intent(out) :: perm(:)
    integer, allocatable :: tmp(:)
    integer :: n, w, lo, mid, hi, i, a, b
    n = size(x,2)
    perm = [( i, i = 1, n )]
    allocate( tmp(n) )
    w = 1
    do while ( w < n )
      lo = 1
      do while ( lo <= n )
        mid = min( lo + w - 1, n ) ; hi = min( lo + 2*w - 1, n )
        a = lo ; b = mid + 1 ; i = lo
        do while ( a <= mid .and. b <= hi )
          if ( lex_lt( x(:,perm(b)), x(:,perm(a)) ) ) then
            tmp(i) = perm(b) ; b = b + 1
          else
            tmp(i) = perm(a) ; a = a + 1
          endif
          i = i + 1
        enddo
        do while ( a <= mid ) ; tmp(i) = perm(a) ; a = a + 1 ; i = i + 1 ; enddo
        do while ( b <= hi )  ; tmp(i) = perm(b) ; b = b + 1 ; i = i + 1 ; enddo
        perm(lo:hi) = tmp(lo:hi)
        lo = lo + 2*w
      enddo
      w = 2*w
    enddo
  end subroutine sort_coords


  !> The first position r of the sorted perm with x(:,perm(r)) not below xq.
  integer function first_not_below ( x, perm, xq ) result ( lo )
    real(R8), intent(in) :: x(:,:), xq(3)
    integer,  intent(in) :: perm(:)
    integer :: hi, mid
    lo = 1 ; hi = size(perm) + 1
    do while ( lo < hi )
      mid = ( lo + hi ) / 2
      if ( lex_lt( x(:,perm(mid)), xq ) ) then
        lo = mid + 1
      else
        hi = mid
      endif
    enddo
  end function first_not_below

end module FUSS_Mod_Recession
