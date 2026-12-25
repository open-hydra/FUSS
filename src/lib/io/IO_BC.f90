module FUSS_IO_BC
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Setup_BC
  public :: Print_BC_Summary
  public :: Allocate_BC, Next_Row, Table_Of   ! for the unit check of the tables' rows (test TableRows)

  ! BC type counters — populated by Read_BCfile, consumed by Print_BC_Summary
  integer :: nconnect, nwall, nsym, nchimera, ncoupled, nablating, ncoupled_abl, nperiodic
  logical, public, protected :: has_tdep_bc = .false.   ! a 301/302 BC reads a time table
  character(len=64) :: bc_name = 'bc.txt'               ! the file being read, for the messages of its errors
  integer :: rec_other = 0, ti_other = 0                 ! the first record of that file with a code outside the documented
                                                         ! ones, and its code (Note_Code, Code_Hint)
  real(R8), parameter :: EMPTY  = -huge(1.0_R8)         ! a value of a property line that the read has not given
  integer,  parameter :: IEMPTY = -huge(1_I4)

contains

  subroutine Setup_BC ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_multigrid, obj_io_bc, obj_pyrolysis, obj_darcy
    use FUSS_Mod_Darcy,      only: Darcy_Is_Open
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    ! Local
    integer :: m, error, i, b, n, n0, nrow(4), r, nto
    integer, allocatable :: dims(:,:)

    do m = 1, obj_multigrid%MGL

      !! Phase 1: Check, then allocate: the records of bc.txt but its null faces (type 0, n0 of the n), which are kept
      !! apart in domain%nul (block, cell, face), and the rows of the tables beside the records (nrow)
      n = Count_Faces ( domain(m) )
      
      if (allocated(obj_io_bc%viscous_flag)) deallocate(obj_io_bc%viscous_flag)
      allocate ( obj_io_bc%viscous_flag( 6 * domain(m) % nb, 6 ) )
      obj_io_bc%viscous_flag = .false.

      if (allocated(obj_io_bc%coupling_flag)) deallocate(obj_io_bc%coupling_flag)
      allocate ( obj_io_bc%coupling_flag( 6 * domain(m) % nb, 6 ) )    
      obj_io_bc%coupling_flag = .false.
      
      error = Check_BC ( n, m, n0, nrow )
      if (error /= 0) then
        call Allocate_BC ( domain(m), n, 0, [ 0, 0, 0, 0 ] )
        cycle
      endif
      call Allocate_BC ( domain(m), n - n0, n0, nrow )

      !! Phase 2: Read; the cells of each block of this level are the admissible range of the block numbers and cell indices
      allocate ( dims(3, domain(m) % nb) )
      do b = 1, domain(m) % nb
        dims(:,b) = domain(m) % blk(b) % dim
      end do
      call Read_BCfile ( domain(m) % bc, domain(m) % nul, domain(m) % n_bf, m, dims, domain(m) % nrow, domain(m) % bcw, &
                         domain(m) % bch, domain(m) % bca )
      deallocate ( dims )

      ! Pyrolysis: the ghost chi stencil of every connection (101) record is allocated and zeroed here, in the record's
      ! row of the connections' table; Fill_Ghost_chi fills it and Connection_Fluxes reads it
      if ( obj_pyrolysis%enabled ) then
        do i = 1, domain(m) % nbound
          if ( domain(m) % bc(i) % type /= 101 ) cycle
          r = domain(m) % bc(i) % aux
          if ( allocated(domain(m) % bcc(r) % chig) ) deallocate( domain(m) % bcc(r) % chig )
          allocate( domain(m) % bcc(r) % chig( obj_pyrolysis%nsub ) )
          domain(m) % bcc(r) % chig = 0.0d0
        enddo
      endif

      ! The tr-bdf2 step (tr-bdf2 without quasi-steady): the row of every open face in the table of the step's wall
      ! values (bc%tro, domain%bctr), in the order of the records; not allocated otherwise
      if ( obj_darcy%trbdf2 ) then
        nto = 0
        do i = 1, domain(m) % nbound
          if ( .not. Darcy_Is_Open ( domain(m) % bc(i) % type ) ) cycle
          nto = nto + 1
          domain(m) % bc(i) % tro = nto
        enddo
        allocate ( domain(m) % bctr ( nto ) )
      endif
      
    end do

  end subroutine Setup_BC
  

  !> The number of boundary faces of the blocks: the records bc.txt holds.
  integer function Count_Faces ( domain ) result ( n )
    use FUSS_Advanced_Types_m
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    ! Local
    integer :: b, ni, nj, nk

    n = 0
    do b = 1, domain % nb
      ni = domain % blk(b) % dim(1)
      nj = domain % blk(b) % dim(2)
      nk = domain % blk(b) % dim(3)
      n = n + 2*nj*nk + 2*ni*nk + 2*nj*ni
    enddo

  end function Count_Faces


  !> The table beside the records that holds the values of a record of this code (FUSS_domain_type): 1 the walls
  !> 301-305, 2 the connections (101, and 201, which is read as a 101), 3 the chimera faces 102 and 104, 4 the ablating
  !> walls 306 and 307; 0 a code without a table (300, 103, a null face, any other).
  pure integer function Table_Of ( code ) result ( t )
    implicit none
    integer, intent(in) :: code

    select case ( code )
      case (301:305)
        t = 1
      case (101, 201)
        t = 2
      case (102, 104)
        t = 3
      case (306, 307)
        t = 4
      case default
        t = 0
    end select

  end function Table_Of


  !> The records of bc.txt (nstored, domain%nbound), its null faces (nnull, domain%n_nul), kept apart, and the tables
  !> beside the records (nrow rows each, numbered in one sequence: FUSS_domain_type). Every wall and every connection
  !> has its row until the partition (the read fills the walls' rows); keep_own_rows then keeps the rank's own.
  subroutine Allocate_BC ( domain, nstored, nnull, nrow )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_darcy
    implicit none
    type(FUSS_domain_type) :: domain
    integer, intent(in)    :: nstored, nnull, nrow(4)
    ! Local
    integer :: lo(4), hi(4), t, i

    domain % nbound = nstored
    allocate ( domain % bc ( domain % nbound ) )
    ! the values of the records: a row for every record until the partition (keep_own_values keeps the rank's own)
    domain % n_val = nstored
    allocate ( domain % bcv ( domain % n_val ) )
    do i = 1, nstored
      domain % bc(i) % val = i
    enddo
    domain % nrow = nrow
    do t = 1, 4
      lo(t) = sum ( nrow(1:t-1) ) + 1
      hi(t) = sum ( nrow(1:t) )
    enddo
    allocate ( domain % bcw ( lo(1) : hi(1) ) )
    allocate ( domain % bcc ( lo(2) : hi(2) ) )
    allocate ( domain % bch ( lo(3) : hi(3) ) )
    allocate ( domain % bca ( lo(4) : hi(4) ) )
    if ( obj_darcy%enabled ) then
      allocate ( domain % bcpg ( 6, lo(2) : hi(2) ) )
      domain % bcpg = 0d0
    endif
    ! the tr-bdf2 step only (tr-bdf2 without quasi-steady): the two halves of the face flow of every connection, on
    ! the rows of bcc; the rows of the open faces (bctr) are allocated once the records are read (Setup_BC)
    if ( obj_darcy%trbdf2 ) then
      allocate ( domain % bcaif ( 2, lo(2) : hi(2) ) )
      domain % bcaif = 0d0
    endif
    domain % n_nul = nnull
    allocate ( domain % nul ( domain % n_nul ) )
    allocate ( domain % n_bf ( domain % nb, 6 ) )
    
  end subroutine Allocate_BC


  !> bc.txt holds n records (an error message otherwise), n0 of them null faces (type 0); nrow: the records of the
  !> codes of each table beside the records (Table_Of), the rows of the table, with the record that the file cuts short
  !> after its header (Read_BCfile gives it its row before the line where it stops). The lines are taken as
  !> Read_BCfile takes them, so that the two readings give the same lines to the same records: the next line that is not
  !> blank (Next_Line), a header read from its line as six integers, then the lines its code asks for (one; for a
  !> chimera face its two numbers of donors, then one line per donor). Where this reading cannot go on (a header that
  !> does not read so or leaves its code empty, numbers of donors that do not read, the end of the file inside a record)
  !> it stops counting: if that record is one of the n, Read_BCfile stops on the same line, with its number and the
  !> record's, and the message is left to it.
  function Check_BC (n, level, n0, nrow) result(ios)
    use FUSS_Config_Types_m, only: obj_io_bc
    use FUSS_Global_m,       only: FUSS_phase_prefix
    use IR_Precision,        only: str
    implicit none
    integer, intent(in)  :: n, level
    integer, intent(out) :: n0, nrow(4)
    integer              :: ios
    integer              :: di(5), ti, unitfile, nrec, nline
    integer              :: c, nd(2)
    logical              :: cut                      ! the reading stopped inside the record after the nrec counted
    character(len=:), allocatable :: pline           ! a line of the file, read whole

    ios = 0
    rec_other = 0
    n0 = 0
    nrow = 0

    ! Open file
    if (level == 1) then
      open(newunit=unitfile,file='INPUT/'//trim(FUSS_phase_prefix)//'bc.txt',status='old',iostat=ios,action='read')
    else
      open(newunit=unitfile,file='INPUT/'//trim(FUSS_phase_prefix)//'bc'//trim(str(.true.,level))//'.txt',status='old',iostat=ios,action='read')
    endif
    if (ios/=0) then
      obj_io_bc%error_message = '[ERROR] Boundary condition file not found for grid '//trim(str(.true.,level))
      return
    endif

    ! Count the records, the null faces and the rows of the tables
    nrec = 0 ; nline = 0 ; cut = .false.
    do
      call Next_Line ( unitfile, pline, ios, nline )
      if ( ios /= 0 ) exit                             ! the end of the file, after nrec records
      ti = IEMPTY
      read( pline,*,iostat=ios ) di(1), di(2), di(3), di(4), di(5), ti
      cut = ios /= 0 .or. ti == IEMPTY                 ! a code left empty would be read as a record without lines
      if ( cut ) exit
      select case(ti)
      case(101,201,301,302,303,304,305,306,307,103)
        call Next_Line ( unitfile, pline, ios, nline )
        cut = ios /= 0
      case(102,104)
        nd = 0
        call Next_Line ( unitfile, pline, ios, nline )
        if ( ios == 0 ) read( pline,*,iostat=ios ) nd(1), nd(2)
        cut = ios /= 0
        if ( .not. cut ) then
          do c = 1, nd(1) + nd(2)
            call Next_Line ( unitfile, pline, ios, nline )
            cut = ios /= 0
            if ( cut ) exit
          enddo
        endif
      end select
      if ( cut ) then
        ! cut short after its header, the record takes the row of its table at Read_BCfile, before the line where that
        ! reading stops: its row is counted
        if ( Table_Of ( ti ) > 0 ) nrow(Table_Of ( ti )) = nrow(Table_Of ( ti )) + 1
        exit
      endif
      nrec = nrec + 1
      call Note_Code ( nrec, ti )
      if ( ti == 0 ) n0 = n0 + 1
      if ( Table_Of ( ti ) > 0 ) nrow(Table_Of ( ti )) = nrow(Table_Of ( ti )) + 1
    enddo
    close(unitfile)

    ! n records (what follows them and is no record is not read): or fewer and the next one cut short, where
    ! Read_BCfile stops with the line
    ios = 0
    if ( nrec == n .or. ( cut .and. nrec < n ) ) return
    obj_io_bc%error_message = '[ERROR] Boundary conditions number ('//str(.true.,nrec)// &
      ') is different than the one of the initial conditions ('//str(.true.,n)//')'
    obj_io_bc%error_message = trim(obj_io_bc%error_message)//Code_Hint ( n + 1 )
    ios = 1

  end function Check_BC


  subroutine Read_BCfile ( bc, nul, n_bf, level, dims, nrow, bcw, bch, bca )
    use FUSS_Advanced_Types_m
    use FUSS_Config_Types_m, only: obj_io, obj_io_bc, obj_darcy, obj_ablation, obj_multigrid
    use FUSS_Global_m
    use FUSS_Lib_Bprime, only: Load_Bprime_Table
    use FUSS_Mod_MPI, only: mpi_stop_all
    use IR_Precision
    implicit none
    type(FUSS_bc_type), dimension(:), intent(inout) :: bc
    type(bc_null_type), dimension(:), intent(inout) :: nul       ! the null faces (type 0), kept apart from bc
    integer, intent(in)                             :: level
    integer, dimension(1:,1:), intent(inout)        :: n_bf
    integer, dimension(1:,1:), intent(in)           :: dims      ! cells of each block of this level: dims(1:3,b)
    integer, intent(in)                             :: nrow(4)   ! rows of the tables beside the records (Check_BC)
    type(bc_wall_type), intent(inout)               :: bcw(1:)   ! the table of the walls 301-305
    type(bc_chim_type), intent(inout)               :: bch(nrow(1)+nrow(2)+1:)   ! the table of the chimera faces
    type(bc_abl_type),  intent(inout)               :: bca(sum(nrow(1:3))+1:)    ! the table of the ablating walls
    ! Local
    integer :: cc, i, s, nzero_chim, ntok
    integer :: used(4), r                    ! rows given so far in each table; the row of the record (bc%aux)
    integer :: unitfile, ios, cios
    integer :: nline                         ! lines of the file read so far (Next_Line)
    character(len=256) :: BCfile
    character(len=256) :: bfile, efile
    character(len=:), allocatable :: pline   ! a line of the file, read whole
    integer :: lc
    integer :: ist, inl                      ! records stored in bc, null faces stored in nul so far
    integer :: rb, ri, rj, rk, rf, rt        ! the first line of a record: block, cell, face, code

    cios = 0

    ! Open file
    if (level == 1) then
      open(newunit=unitfile,file='INPUT/'//trim(FUSS_phase_prefix)//'bc.txt',status='old',iostat=ios,action='read')
    else
      open(newunit=unitfile,file='INPUT/'//trim(FUSS_phase_prefix)//'bc'//trim(str(.true.,level))//'.txt',status='old',iostat=ios,action='read')
    endif
    if (ios/=0) then
      obj_io_bc%error_message = '[ERROR] Boundary condition file not found for grid '//trim(str(.true.,level))
      return
    endif
    if (level == 1) then
      bc_name = trim(FUSS_phase_prefix)//'bc.txt'
    else
      bc_name = trim(FUSS_phase_prefix)//'bc'//trim(str(.true.,level))//'.txt'
    endif

    ! Counters for specific BC types
    if (level == 1) then
      nconnect = 0
      nwall = 0
      nsym = 0
      nchimera = 0
      ncoupled = 0
      nablating = 0
      ncoupled_abl = 0
      nperiodic = 0
      has_tdep_bc = .false.
    endif

    ! Counter for number of cells per face in each block
    n_bf = 0
    nzero_chim = 0
    rec_other = 0

    ! Read file: every line is read whole (Next_Line, which counts the lines of the file and skips the blank ones as a
    ! list-directed read does), then as its values; a line that is short or holds a value that is not a number stops
    ! every rank (BC_Line_Error: every rank reads the same file)
    ! i is the number of the record in the file (the messages); a record is stored at bc(ist), a null face at nul(inl),
    ! whose sizes the first reading counted (Check_BC), taking the same lines for the same records: a record, a null
    ! face or a row of a table (Next_Row) beyond its count (the file changed between the two readings) stops the run
    ! before it is stored (BC_Count_Error)
    nline = 0
    ist = 0
    inl = 0
    used = 0
    do i = 1, size(bc) + size(nul)

      ! First line is equal for every BC type
      call Next_Line ( unitfile, pline, ios, nline )
      rb = IEMPTY ; ri = IEMPTY ; rj = IEMPTY ; rk = IEMPTY ; rf = IEMPTY ; rt = IEMPTY
      if ( ios == 0 ) read( pline,*,iostat=ios ) rb, ri, rj, rk, rf, rt
      ! a value left empty (two commas, a slash) would keep what the record before held: not a header
      if ( ios == 0 .and. any( [ rb, ri, rj, rk, rf, rt ] == IEMPTY ) ) ios = 1
      if ( ios /= 0 ) call BC_Line_Error ( i, -1, nline, pline )
      call Note_Code ( i, rt )

      ! The block, the cell and the face index the tables that follow (n_bf, the flags of the faces, and later the owner
      ! rank of the block, Pair_Connections, Check_Thin_Blocks): in range before any use
      call Check_Range ( i, rt, nline, 'block b', rb, 1, size(dims,2) )
      call Check_Range ( i, rt, nline, 'cell index i of block '//trim(str(.true.,rb)), ri, 1, dims(1,rb) )
      call Check_Range ( i, rt, nline, 'cell index j of block '//trim(str(.true.,rb)), rj, 1, dims(2,rb) )
      call Check_Range ( i, rt, nline, 'cell index k of block '//trim(str(.true.,rb)), rk, 1, dims(3,rb) )
      call Check_Range ( i, rt, nline, 'face f of block '//trim(str(.true.,rb)), rf, 1, 6 )

      ! A null face (type 0): its block, cell and face, apart from the records (it has no second line)
      if ( rt == 0 ) then
        if ( inl == size(nul) ) call BC_Count_Error ( i, nline, .true., size(nul) )
        inl = inl + 1
        nul(inl) = bc_null_type ( rb, ri, rj, rk, rf )
        cycle
      endif
      if ( ist == size(bc) ) call BC_Count_Error ( i, nline, .false., size(bc) )
      ! The records of a block one after the other, the blocks in increasing order, and within a block those of each
      ! face, the faces 1 to 6 in order (the null faces, kept apart, in any place): the loops over the records of a block
      ! or of a face of a block take them as the segments of the counts n_bf
      if ( ist > 0 ) call Check_Order ( i, rt, nline, rb, rf, bc(ist)%b, bc(ist)%f, bc(ist)%rec )
      ist = ist + 1
      bc(ist)%b = rb ; bc(ist)%i = ri ; bc(ist)%j = rj ; bc(ist)%k = rk ; bc(ist)%f = rf ; bc(ist)%type = rt
      bc(ist)%rec = i
      ! The row of the record in the table of its code (0: a code without a table)
      call Next_Row ( rt, used, nrow, i, nline, r )
      bc(ist)%aux = r

      ! n_bf update
      n_bf( bc(ist) % b, bc(ist) % f ) = n_bf( bc(ist) % b, bc(ist) % f ) + 1

      ! Open-face gas pressure (read only under type 2): p-wall
      ! unless a 303/305 value line carries its own fourth real below.
      bc(ist)%pw = obj_darcy%p_wall

      ! Second line is BC type-dependent
      select case( bc(ist)%type )
        case(101, 201)
          ! 201 (periodic) has the record of a 101, whose cell of the other face is the image of the ghost cell by the
          ! rigid motion of the pair of faces (Setup_Periodic): from here on it is a 101 with per /= 0
          if (bc(ist)%type == 201) then
            if (level == 1) nperiodic = nperiodic + 1
          else
            if (level == 1) nconnect = nconnect + 1
          end if
          bc(ist)%bs = IEMPTY ; bc(ist)%is = IEMPTY ; bc(ist)%js = IEMPTY ; bc(ist)%ks = IEMPTY ; bc(ist)%fs = IEMPTY
          bc(ist)%d11 = IEMPTY ; bc(ist)%d12 = IEMPTY ; bc(ist)%d21 = IEMPTY ; bc(ist)%d22 = IEMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(ist)%bs, bc(ist)%is, bc(ist)%js, bc(ist)%ks, bc(ist)%fs, bc(ist)%d11, bc(ist)%d12, bc(ist)%d21, bc(ist)%d22
          if ( ios /= 0 ) call BC_Line_Error ( i, bc(ist)%type, nline, pline )
          call Need_I ( i, bc(ist)%type, nline, [ bc(ist)%bs, bc(ist)%is, bc(ist)%js, bc(ist)%ks, bc(ist)%fs, &
                                                bc(ist)%d11, bc(ist)%d12, bc(ist)%d21, bc(ist)%d22 ], 'bs is js ks fs d11 d12 d21 d22' )
          ! The partner is a cell of a block of this file (a 103 names a block of the other solver: not tested)
          call Check_Range ( i, bc(ist)%type, nline, 'partner block bs', bc(ist)%bs, 1, size(dims,2) )
          call Check_Range ( i, bc(ist)%type, nline, 'partner cell index is of block '//trim(str(.true.,bc(ist)%bs)), &
                             bc(ist)%is, 1, dims(1,bc(ist)%bs) )
          call Check_Range ( i, bc(ist)%type, nline, 'partner cell index js of block '//trim(str(.true.,bc(ist)%bs)), &
                             bc(ist)%js, 1, dims(2,bc(ist)%bs) )
          call Check_Range ( i, bc(ist)%type, nline, 'partner cell index ks of block '//trim(str(.true.,bc(ist)%bs)), &
                             bc(ist)%ks, 1, dims(3,bc(ist)%bs) )
          call Check_Range ( i, bc(ist)%type, nline, 'partner face fs of block '//trim(str(.true.,bc(ist)%bs)), bc(ist)%fs, 1, 6 )
          if (bc(ist)%type == 201) then
            ! The orientation of a periodic face: (d11, d12) and (d21, d22) are unit index steps along the face (one of
            ! them 0 0 on a 2-D mesh), not parallel. BCB before the fix of its periodic BC rounded the products of the
            ! bases of two faces turned by the angle of the sector, and wrote steps up to 6 on faces of cells longer
            ! along one direction than along the other: the ghost nodes and the neighbours would be other cells
            if ( .not. Unit_Orientation ( bc(ist)%d11, bc(ist)%d12, bc(ist)%d21, bc(ist)%d22 ) ) &
              call BC_Value_Error ( i, bc(ist)%type, nline, pline, 'the orientation d11 d12 d21 d22 of a periodic face is '// &
                                    'not two unit index steps along the face (BC file of a BCB without the fix of the '// &
                                    'periodic orientation: rebuild BCB and the BC file)' )
            bc(ist)%type = 101
            bc(ist)%per  = -1
          else
            bc(ist)%per  = 0
          end if

        case(300)
          if (level == 1) nsym = nsym + 1
        
        case(301)
          if (level == 1) nwall = nwall + 1
          obj_io_bc%viscous_flag( bc(ist)%b , bc(ist)%f ) = .true.
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios /= 0 ) call BC_Line_Error ( i, bc(ist)%type, nline, pline )
          BCfile = adjustl(pline)
          lc = len_trim(BCfile)
          if (lc > 0) then
            if (BCfile(lc:lc) == ',') BCfile(lc:lc) = ' '   ! the data lines end with a comma
          endif
          ! Time-varying properties: if the read string is not convertible to a real, the BC is time-dependent
          read(BCfile,*,iostat=cios) bcw(r)%qw
          if (cios==0) call Need_Finite ( i, bc(ist)%type, nline, [ bcw(r)%qw ], 'q_wall' )
          if (cios/=0) then
            call bcw(r)%BCtime%initialize(file=BCfile)
            has_tdep_bc = .true.
          endif
        
        case(302)
          if (level == 1) nwall = nwall + 1
          obj_io_bc%viscous_flag( bc(ist)%b , bc(ist)%f ) = .true.
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios /= 0 ) call BC_Line_Error ( i, bc(ist)%type, nline, pline )
          BCfile = adjustl(pline)
          lc = len_trim(BCfile)
          if (lc > 0) then
            if (BCfile(lc:lc) == ',') BCfile(lc:lc) = ' '   ! the data lines end with a comma
          endif
          ! Time-varying properties: if the read string is not convertible to a real, the BC is time-dependent
          read(BCfile,*,iostat=cios) bcw(r)%Tw
          if (cios==0) call Need_Finite ( i, bc(ist)%type, nline, [ bcw(r)%Tw ], 'T_wall' )
          if (cios/=0) then
            call bcw(r)%BCtime%initialize(file=BCfile)
            has_tdep_bc = .true.
          endif

        case(303)
          if (level == 1) nwall = nwall + 1
          obj_io_bc%viscous_flag( bc(ist)%b , bc(ist)%f ) = .true.
          bcw(r)%hconv = EMPTY ; bcw(r)%qrad = EMPTY ; bcw(r)%Tref = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          ! `hconv, qrad, Tref[, p_w]`: four values first; a three-value line fails that read (end of
          ! the internal record) and is read again for three, as upstream reads it, so no existing case moves and its
          ! errors are upstream's. A null fourth item (a trailing comma) leaves the -huge sentinel (a sentinel a user could
          ! type, such as -1, would be read as "not given").
          bc(ist)%pw = -huge(1.0d0)
          cios = 1
          if ( ios == 0 ) read( pline,*,iostat=cios ) bcw(r)%hconv, bcw(r)%qrad, bcw(r)%Tref, bc(ist)%pw
          if ( ios == 0 .and. ( cios /= 0 .or. bc(ist)%pw == -huge(1.0d0) ) ) then
            bcw(r)%hconv = EMPTY ; bcw(r)%qrad = EMPTY ; bcw(r)%Tref = EMPTY
            read( pline,*,iostat=ios ) bcw(r)%hconv, bcw(r)%qrad, bcw(r)%Tref
            bc(ist)%pw = obj_darcy%p_wall
          endif
          if ( ios /= 0 ) call BC_Line_Error ( i, bc(ist)%type, nline, pline )
          call Need_Finite ( i, bc(ist)%type, nline, [ bcw(r)%hconv, bcw(r)%qrad, bcw(r)%Tref ], 'hconv qrad Tref' )
          call Need_R ( i, bc(ist)%type, nline, [ bcw(r)%hconv, bcw(r)%qrad, bcw(r)%Tref ], 'hconv qrad Tref' )
          if ( .not. ( bc(ist)%pw > 0.0d0 ) ) then   ! a fourth value <= 0, or not a number
            write(*,'(A,I0,A)') ' [ERROR] bc.txt record ', i, ': the fourth value of a 303 line (p_w) must be > 0'
            call mpi_stop_all ( 'bc.txt error (see above)' )
          endif

        case(304)
          if (level == 1) nwall = nwall + 1
          obj_io_bc%viscous_flag( bc(ist)%b , bc(ist)%f ) = .true.
          bcw(r)%eps = EMPTY ; bcw(r)%Tref = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios )  bcw(r)%eps, bcw(r)%Tref
          if ( ios /= 0 ) call BC_Line_Error ( i, bc(ist)%type, nline, pline )
          call Need_Finite ( i, bc(ist)%type, nline, [ bcw(r)%eps, bcw(r)%Tref ], 'eps Tref' )
          call Need_R ( i, bc(ist)%type, nline, [ bcw(r)%eps, bcw(r)%Tref ], 'eps Tref' )

        case(305)
          if (level == 1) nwall = nwall + 1
          obj_io_bc%viscous_flag( bc(ist)%b , bc(ist)%f ) = .true.
          bcw(r)%hconv = EMPTY ; bcw(r)%eps = EMPTY ; bcw(r)%Tref = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          bc(ist)%pw = -huge(1.0d0)
          cios = 1
          if ( ios == 0 ) read( pline,*,iostat=cios ) bcw(r)%hconv, bcw(r)%eps, bcw(r)%Tref, bc(ist)%pw
          if ( ios == 0 .and. ( cios /= 0 .or. bc(ist)%pw == -huge(1.0d0) ) ) then
            bcw(r)%hconv = EMPTY ; bcw(r)%eps = EMPTY ; bcw(r)%Tref = EMPTY
            read( pline,*,iostat=ios ) bcw(r)%hconv, bcw(r)%eps, bcw(r)%Tref
            bc(ist)%pw = obj_darcy%p_wall
          endif
          if ( ios /= 0 ) call BC_Line_Error ( i, bc(ist)%type, nline, pline )
          call Need_Finite ( i, bc(ist)%type, nline, [ bcw(r)%hconv, bcw(r)%eps, bcw(r)%Tref ], 'hconv eps Tref' )
          call Need_R ( i, bc(ist)%type, nline, [ bcw(r)%hconv, bcw(r)%eps, bcw(r)%Tref ], 'hconv eps Tref' )
          if ( .not. ( bc(ist)%pw > 0.0d0 ) ) then   ! a fourth value <= 0, or not a number
            write(*,'(A,I0,A)') ' [ERROR] bc.txt record ', i, ': the fourth value of a 305 line (p_w) must be > 0'
            call mpi_stop_all ( 'bc.txt error (see above)' )
          endif

        case(306)
          ! Ablating wall: `lambda  T_inf  <bprime-file>
          ! <env-file>`, the files bare names under INPUT/, read whole
          ! (Next_Line), the file names included; `none` = no B' table, legal
          ! only when every env row has chem = 0 (checked at setup, Check_Ablation).
          if (level == 1) nwall = nwall + 1
          if (level == 1) nablating = nablating + 1
          obj_io_bc%viscous_flag( bc(ist)%b , bc(ist)%f ) = .true.
          ! refused here, at the first 306 record of the fine grid: a coarse
          ! grid would need its own bc file before any setup check could run
          if ( obj_multigrid%MGL > 1 ) then
            write(*,'(A)') ' [ERROR] the ablating wall (306) is not compatible with multigrid.'
            call mpi_stop_all ( 'bc.txt error (see above)' )
          endif
          bfile = '' ; efile = ''
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) bca(r)%lambda, bca(r)%Tinf, bfile, efile
          if ( ios /= 0 .or. len_trim(efile) == 0 ) then
            write(*,'(A,I0,A)') ' [ERROR] bc.txt record ', i, &
              ': a 306 line is "lambda  T_inf  <bprime-file>  <env-file>" (bare names under INPUT/, or none for the table)'
            call mpi_stop_all ( 'bc.txt error (see above)' )
          endif
          call Need_Finite ( i, bc(ist)%type, nline, [ bca(r)%lambda, bca(r)%Tinf ], 'lambda T_inf' )
          if ( bca(r)%lambda < 0.0d0 .or. bca(r)%Tinf <= 0.0d0 ) then
            write(*,'(A,I0,A)') ' [ERROR] bc.txt record ', i, ': a 306 line needs lambda >= 0 and T_inf > 0'
            call mpi_stop_all ( 'bc.txt error (see above)' )
          endif
          call bca(r)%env%load( 'INPUT/'//trim(efile), 7 )
          bca(r)%ibprime = 0
          if ( trim(bfile) /= 'none' ) bca(r)%ibprime = Load_Bprime_Table( 'INPUT/'//trim(bfile) )
          if ( level == 1 ) then
            obj_ablation%enabled = .true.
            obj_ablation%n_faces = obj_ablation%n_faces + 1
          endif

        case(307)
          ! Coupled ablating wall: the 103
          ! connectivity record `bs is js ks fs d11 d12 d21 d22`, then `T_inf
          ! <bprime-file>` -- exactly 11 tokens; no lambda, a coupled face runs
          ! at lambda = 0 (the CFD's coefficient is already blown). The face is
          ! 306's balance with the env taken from the exchange (env_now).
          if (level == 1) nwall = nwall + 1
          if (level == 1) nablating = nablating + 1
          if (level == 1) ncoupled_abl = ncoupled_abl + 1
          obj_io_bc%viscous_flag( bc(ist)%b , bc(ist)%f ) = .true.
          obj_io_bc%coupling_flag( bc(ist)%b , bc(ist)%f ) = .true.
          if ( obj_multigrid%MGL > 1 ) then
            write(*,'(A)') ' [ERROR] the ablating wall (306, 307) is not compatible with multigrid.'
            call mpi_stop_all ( 'bc.txt error (see above)' )
          endif
          bfile = ''
          call Next_Line ( unitfile, pline, ios, nline )
          ntok = 0
          if ( ios == 0 ) ntok = Count_Tokens( pline )
          if ( ios == 0 .and. ntok == 11 ) read(pline,*,iostat=ios) &
            bc(ist)%bs, bc(ist)%is, bc(ist)%js, bc(ist)%ks, bc(ist)%fs, bc(ist)%d11, bc(ist)%d12, bc(ist)%d21, bc(ist)%d22, bca(r)%Tinf, bfile
          if ( ios /= 0 .or. ntok /= 11 ) then
            write(*,'(A,I0,A,I0,A)') ' [ERROR] bc.txt record ', i, ': a 307 line is "bs is js ks fs d11 d12 d21 d22  T_inf  '// &
              '<bprime-file>" (11 values, ', ntok, ' read): a coupled face takes no lambda, it runs at lambda = 0'
            call mpi_stop_all ( 'bc.txt error (see above)' )
          endif
          call Need_Finite ( i, bc(ist)%type, nline, [ bca(r)%Tinf ], 'T_inf' )
          if ( bca(r)%Tinf <= 0.0d0 .or. trim(bfile) == 'none' ) then
            write(*,'(A,I0,A)') ' [ERROR] bc.txt record ', i, ': a 307 line needs T_inf > 0 and a B'' table '// &
              '(the chemistry of a coupled face is always on)'
            call mpi_stop_all ( 'bc.txt error (see above)' )
          endif
          bca(r)%lambda = 0.0d0
          bca(r)%ibprime = Load_Bprime_Table( 'INPUT/'//trim(bfile) )
          if ( level == 1 ) then
            obj_ablation%enabled = .true.
            obj_ablation%n_faces = obj_ablation%n_faces + 1
            obj_ablation%n_coupled = obj_ablation%n_coupled + 1
          endif

        case(102,104)
          if (level == 1 .and. bc(ist)%type == 102) nchimera = nchimera + 1
          bch(r)%ni = IEMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) (bch(r)%ni(cc),cc=1,2)
          if ( ios /= 0 ) call BC_Line_Error ( i, bc(ist)%type, nline, pline )
          call Need_I ( i, bc(ist)%type, nline, bch(r)%ni, 'n1 n2' )
          if ( any(bch(r)%ni < 0) ) call BC_Value_Error ( i, bc(ist)%type, nline, pline, 'the numbers of donors are negative' )
          allocate(bch(r)%donorID(1:sum(bch(r)%ni),1:4))
          allocate(bch(r)%volume_fraction(1:sum(bch(r)%ni)))
          bch(r)%donorID = IEMPTY
          bch(r)%volume_fraction = EMPTY
          do s = 1, bch(r)%ni(1)+bch(r)%ni(2)
            call Next_Line ( unitfile, pline, ios, nline )
            if ( ios == 0 ) read( pline,*,iostat=ios ) bch(r)%donorID(s,1:4), bch(r)%volume_fraction(s)
            if ( ios /= 0 ) call BC_Line_Error ( i, bc(ist)%type, nline, pline )
            call Need_I ( i, bc(ist)%type, nline, bch(r)%donorID(s,1:4), 'bD iD jD kD' )
            call Need_Finite ( i, bc(ist)%type, nline, bch(r)%volume_fraction(s:s), 'vol_frac' )
            call Need_R ( i, bc(ist)%type, nline, bch(r)%volume_fraction(s:s), 'vol_frac' )
            ! The donors of a 102 are cells of the blocks of this file (those of a 104 are cells of the other solver: not tested)
            if (bc(ist)%type == 102) then
              call Check_Range ( i, bc(ist)%type, nline, 'donor '//trim(str(.true.,s))//', block bD', bch(r)%donorID(s,1), 1, size(dims,2) )
              call Check_Range ( i, bc(ist)%type, nline, 'donor '//trim(str(.true.,s))//', cell index iD of block '// &
                                 trim(str(.true.,bch(r)%donorID(s,1))), bch(r)%donorID(s,2), 1, dims(1,bch(r)%donorID(s,1)) )
              call Check_Range ( i, bc(ist)%type, nline, 'donor '//trim(str(.true.,s))//', cell index jD of block '// &
                                 trim(str(.true.,bch(r)%donorID(s,1))), bch(r)%donorID(s,3), 1, dims(2,bch(r)%donorID(s,1)) )
              call Check_Range ( i, bc(ist)%type, nline, 'donor '//trim(str(.true.,s))//', cell index kD of block '// &
                                 trim(str(.true.,bch(r)%donorID(s,1))), bch(r)%donorID(s,4), 1, dims(3,bch(r)%donorID(s,1)) )
            end if
          enddo
          if (bc(ist)%type == 104) then
            ! Coupled wall as 103 (coupling flux, wall output); the donors are cells of the other solver
            if (level == 1) ncoupled = ncoupled + 1
            obj_io_bc%coupling_flag( bc(ist)%b , bc(ist)%f ) = .true.
          endif
          ! Both ghost rows need donors (104: MOSE donors, as checked on the MOSE side):
          ! without them the blended ghost state is 0 (104: cons2prim divides by rho = 0)
          if (sum(bch(r)%volume_fraction(1:bch(r)%ni(1))) < 0.5d0 .or. &
              sum(bch(r)%volume_fraction(bch(r)%ni(1)+1:sum(bch(r)%ni))) < 0.5d0) then
            nzero_chim = nzero_chim + 1
          endif

        case(103)
          if (level == 1) ncoupled = ncoupled + 1
          obj_io_bc%coupling_flag( bc(ist)%b , bc(ist)%f ) = .true.
          bc(ist)%bs = IEMPTY ; bc(ist)%is = IEMPTY ; bc(ist)%js = IEMPTY ; bc(ist)%ks = IEMPTY ; bc(ist)%fs = IEMPTY
          bc(ist)%d11 = IEMPTY ; bc(ist)%d12 = IEMPTY ; bc(ist)%d21 = IEMPTY ; bc(ist)%d22 = IEMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(ist)%bs, bc(ist)%is, bc(ist)%js, bc(ist)%ks, bc(ist)%fs, bc(ist)%d11, bc(ist)%d12, bc(ist)%d21, bc(ist)%d22
          if ( ios /= 0 ) call BC_Line_Error ( i, bc(ist)%type, nline, pline )
          call Need_I ( i, bc(ist)%type, nline, [ bc(ist)%bs, bc(ist)%is, bc(ist)%js, bc(ist)%ks, bc(ist)%fs, &
                                                bc(ist)%d11, bc(ist)%d12, bc(ist)%d21, bc(ist)%d22 ], 'bs is js ks fs d11 d12 d21 d22' )
      
      end select
      
    enddo

    if (nwall > 0) obj_io % write_wall = .true.

    close( unitfile )

    if (nzero_chim > 0) then
      block
        use FUSS_Mod_MPI, only: mpi_stop_all
        character(len=256) :: msg
        write(msg,'(I0,A,I0,A)') nzero_chim, ' chimera (102/104) entries in the level-', level, &
          ' BC file have donor volume fractions summing below 0.5 (no donors found by the BC '// &
          'builder). Their ghost states would be garbage; fix the BC file before running.'
        call mpi_stop_all(trim(msg))
      end block
    endif

  end subroutine Read_BCfile


  !> The row of record rec, of code `code`, in the table of its code (bc%aux; 0 when the code has no table): the next
  !> row of that table, whose rows the first reading of the file counted (Check_BC, nrow; used: the rows given so far).
  !> One more record of the table's codes than that reading counted (the file changed between the two readings) stops
  !> the run before the table is overrun (BC_Count_Error; nline: the line of the record's header).
  subroutine Next_Row ( code, used, nrow, rec, nline, row )
    implicit none
    integer, intent(in)    :: code, nrow(4), rec, nline
    integer, intent(inout) :: used(4)
    integer, intent(out)   :: row
    ! Local
    integer :: t
    character(len=11), parameter :: types(4) = [ '301 to 305 ', '101 and 201', '102 and 104', '306 and 307' ]

    row = 0
    t = Table_Of ( code )
    if ( t == 0 ) return
    if ( used(t) == nrow(t) ) call BC_Count_Error ( rec, nline, .false., nrow(t), trim(types(t)) )
    used(t) = used(t) + 1
    row = sum ( nrow(1:t-1) ) + used(t)

  end subroutine Next_Row


  subroutine Print_BC_Summary ()
    use FUSS_Config_Types_m, only: obj_ablation, obj_time_scheme, obj_sim_param
    use FUSS_Lib_Bprime,     only: Bprime_Count, Bprime_Describe
    implicit none
    integer :: it

    write(*,*)
    write(*,'(A)') ' Boundary conditions'
    if (nconnect > 0) write(*,'(A,T35,I0)') '   Connection', nconnect
    if (nwall > 0)    write(*,'(A,T35,I0)') '   Viscous wall', nwall
    if (nsym > 0)     write(*,'(A,T35,I0)') '   Symmetry', nsym
    if (nchimera > 0) write(*,'(A,T35,I0)') '   Chimera', nchimera
    if (ncoupled > 0) write(*,'(A,T35,I0)') '   Coupled wall', ncoupled
    if (nablating > 0) then
      if (nablating > ncoupled_abl) write(*,'(A,T35,I0)') '   Ablating wall (306)', nablating - ncoupled_abl
      if (ncoupled_abl > 0) write(*,'(A,T35,I0)') '   Coupled ablating wall (307)', ncoupled_abl
      do it = 1, Bprime_Count()
        write(*,'(A)') '     B'' table '//trim(Bprime_Describe(it))
      enddo
    endif
    if (nperiodic > 0) write(*,'(A,T35,I0)') '   Periodic', nperiodic
    if (has_tdep_bc) write(*,'(A)') '   Time-dependent BC detected'
    ! A steady run stays at time -1 (Wrap_Setup): each 301/302 time table gives one value for the whole run,
    ! its first (a periodic table: its value at -1 within the period; Series_Data_m).
    if ( has_tdep_bc .and. .not. ( obj_time_scheme%time_accurate .or. obj_sim_param%HYDRA_time_accurate ) ) &
      write(*,'(A)') ' [WARNING] steady run: every 301/302 time table is held at its value at time -1 for the whole run'// &
                     ' (its first value; a periodic table: its value at -1 within the period)'

  end subroutine Print_BC_Summary


  !> The number of list-directed values on a line: blank-, tab- or comma-
  !> separated tokens (bare names hold none of these).
  pure function Count_Tokens ( line ) result ( n )
    implicit none
    character(len=*), intent(in) :: line
    integer :: n, k
    logical :: intok
    n = 0 ; intok = .false.
    do k = 1, len_trim(line)
      if ( line(k:k) == ' ' .or. line(k:k) == ',' .or. line(k:k) == char(9) ) then
        intok = .false.
      elseif ( .not. intok ) then
        n = n + 1 ; intok = .true.
      endif
    enddo
  end function Count_Tokens


  !─────────────────────────────────────────────────────────────────────────────
  ! Next_Line: the next line of the boundary file that is not blank (Read_Line), as a list-directed read skips
  !   blank lines; nline counts every line read, blank ones included, so it is the line number in the file.
  subroutine Next_Line ( unit, line, ios, nline )
    implicit none
    integer, intent(in)                        :: unit
    character(len=:), allocatable, intent(out) :: line
    integer, intent(out)                       :: ios
    integer, intent(inout)                     :: nline

    do
      call Read_Line ( unit, line, ios )
      if ( ios /= 0 ) exit
      nline = nline + 1
      if ( len_trim(line) > 0 ) exit
    end do

  end subroutine Next_Line


  !─────────────────────────────────────────────────────────────────────────────
  ! Read_Line: the next line of a formatted file, whole, whatever its length (read in pieces without advancing).
  !   ios < 0 at the end of the file; a last line without its end-of-line mark is still a line.
  subroutine Read_Line ( unit, line, ios )
    implicit none
    integer, intent(in)                        :: unit
    character(len=:), allocatable, intent(out) :: line
    integer, intent(out)                       :: ios
    ! Local
    character(len=256) :: piece
    integer :: nread

    line = ''
    do
      read ( unit, '(A)', advance='no', iostat=ios, size=nread ) piece
      line = line // piece(1:nread)
      if ( ios /= 0 ) exit
    end do
    if ( is_iostat_eor(ios) ) ios = 0
    if ( is_iostat_end(ios) .and. len(line) > 0 ) ios = 0

  end subroutine Read_Line


  !─────────────────────────────────────────────────────────────────────────────
  ! BC_Line_Error: stop every rank on line nline of the boundary file, of record n, that cannot be read as the values it
  !   must hold (short, or a value that is not a number): its record line (btype < 0) or a property line of type btype;
  !   an empty line is the end of the file. Every rank reads the file, so every rank reaches this stop.
  subroutine BC_Line_Error ( n, btype, nline, line )
    use FUSS_Mod_MPI, only: mpi_stop_all
    implicit none
    integer, intent(in)          :: n, btype, nline
    character(len=*), intent(in) :: line
    ! Local
    character(len=160) :: head

    if ( len_trim(line) == 0 ) then
      write(head,'(3A,I0,A,I0)') '[ERROR] ', trim(bc_name), ' ends at line ', nline, ', before the end of record ', n
      call mpi_stop_all ( trim(head) )
    end if
    if ( btype < 0 ) then
      write(head,'(3A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, &
        '): the line is not block, i, j, k, face and type'
    else
      write(head,'(3A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', btype, &
        '): the line is short or holds a value that is not a number'
    end if
    call mpi_stop_all ( trim(head)//': "'//trim(line(1:min(len(line),200)))//'"'//Code_Hint ( n ) )

  end subroutine BC_Line_Error


  !─────────────────────────────────────────────────────────────────────────────
  ! BC_Count_Error: stop the run on record n, line nline of the boundary file, which is one more of its kind (a null
  !   face, a record of a type other than 0, or a record of the types of one table beside the records, `types`) than
  !   the nmax that the first reading of the file counted (Check_BC) and that its array holds: stored, it would be
  !   written past the end of that array. The two readings take the same lines for the same records, so the file
  !   changed between them. A rank finds this alone (the file can then differ between the ranks): the stop of one
  !   rank, not the collective stop of the other errors of the file.
  subroutine BC_Count_Error ( n, nline, null, nmax, types )
    use IR_Precision, only: str
    use FUSS_Mod_MPI, only: mpi_abort_all
    implicit none
    integer, intent(in) :: n, nline, nmax
    logical, intent(in) :: null
    character(len=*), intent(in), optional :: types
    ! Local
    character(len=:), allocatable :: what

    if ( null ) then
      what = 'one null face (type 0) more than the '//trim(str(.true.,nmax))
    else if ( present(types) ) then
      what = 'one record more than the '//trim(str(.true.,nmax))//' of the types '//types
    else
      what = 'one record more than the '//trim(str(.true.,nmax))//' of a type other than 0'
    end if
    call mpi_abort_all ( '[ERROR] '//trim(bc_name)//' line '//trim(str(.true.,nline))//' (record '//trim(str(.true.,n))// &
      '): '//what//' counted at the first reading of the file: the file changed between its two readings' )

  end subroutine BC_Count_Error


  !─────────────────────────────────────────────────────────────────────────────
  ! Note_Code: remember record n when its code ti is the first of the file outside the codes of the documentation. Such a
  ! code is read without a data line and acts as 0 (FUSS does not reject it), so a data line written after it is read as
  ! the next record: Code_Hint adds that to the message of the error it causes.
  subroutine Note_Code ( n, ti )
    implicit none
    integer, intent(in) :: n, ti

    if ( rec_other > 0 ) return
    select case ( ti )
    case ( 0, 101, 102, 103, 104, 200, 201, 300, 301, 302, 303, 304, 305, 306, 307 )
    case default
      rec_other = n
      ti_other  = ti
    end select

  end subroutine Note_Code


  !─────────────────────────────────────────────────────────────────────────────
  ! Code_Hint: for an error at record n, the record before it with a code outside the documented ones (Note_Code), or ''.
  function Code_Hint ( n ) result(hint)
    use IR_Precision, only: str
    implicit none
    integer, intent(in) :: n
    character(len=:), allocatable :: hint

    hint = ''
    if ( rec_other > 0 .and. rec_other < n ) hint = '; record '//trim(str(.true.,rec_other))//' has code '// &
      trim(str(.true.,ti_other))//', not one of 0, 101-104, 200, 201, 300-307: FUSS reads it without a data line'

  end function Code_Hint


  !─────────────────────────────────────────────────────────────────────────────
  ! BC_Value_Error: stop every rank on a value of line nline of record n that reads but is not valid (why).
  subroutine BC_Value_Error ( n, btype, nline, line, why )
    use FUSS_Mod_MPI, only: mpi_stop_all
    implicit none
    integer, intent(in)          :: n, btype, nline
    character(len=*), intent(in) :: line, why
    ! Local
    character(len=160) :: head

    write(head,'(3A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', btype, '): '
    call mpi_stop_all ( trim(head)//trim(why)//': "'//trim(line(1:min(len(line),200)))//'"' )

  end subroutine BC_Value_Error


  !─────────────────────────────────────────────────────────────────────────────
  ! Unit_Orientation: whether (d11, d12) and (d21, d22) are two unit index steps along a face, not parallel, the second
  !   one also 0 0 (the k direction of a 2-D mesh).
  pure logical function Unit_Orientation ( d11, d12, d21, d22 )
    implicit none
    integer, intent(in) :: d11, d12, d21, d22

    Unit_Orientation = .false.
    if ( abs(d11) + abs(d12) /= 1 ) return
    if ( abs(d21) + abs(d22) > 1 ) return
    if ( abs(d21) + abs(d22) == 1 .and. abs(d11*d21) + abs(d12*d22) /= 0 ) return
    Unit_Orientation = .true.

  end function Unit_Orientation


  !─────────────────────────────────────────────────────────────────────────────
  ! Check_Range: stop every rank if the value v of line nline of record n (type btype), a block number or a cell index
  !   or a face, is outside lo..hi. what names the value. Every rank reads the file, so every rank reaches this stop.
  subroutine Check_Range ( n, btype, nline, what, v, lo, hi )
    use IR_Precision, only: str
    use FUSS_Mod_MPI, only: mpi_stop_all
    implicit none
    integer, intent(in)          :: n, btype, nline, v, lo, hi
    character(len=*), intent(in) :: what

    if ( v >= lo .and. v <= hi ) return
    call mpi_stop_all ( '[ERROR] '//trim(bc_name)//' line '//trim(str(.true.,nline))//' (record '//trim(str(.true.,n))// &
      ', type '//trim(str(.true.,btype))//'): '//what//' = '//trim(str(.true.,v))//' is outside the admissible range '// &
      trim(str(.true.,lo))//' to '//trim(str(.true.,hi))//Code_Hint ( n ) )

  end subroutine Check_Range


  !─────────────────────────────────────────────────────────────────────────────
  ! Check_Order: stop every rank if record n (type btype, line nline), of block b and face f, comes after record np of
  !   block bp and face fp, the record stored before it, in an order other than that of the blocks, then of the faces:
  !   (b, f) before (bp, fp). The loops over the records of a block (sum(n_bf(b,:)) records from the first of the block;
  !   the gathers of the ablating walls and of the interface fluxes, the energy budget) or of a face of a block (n_bf(b,f)
  !   records; the Darcy face loops, the wall output) walk the records as these segments, blocks 1, 2, ... and faces 1
  !   to 6, and take the segment's block or face for the record's: a record out of that order is taken as one of another
  !   block or face. Every rank reads the file, so every rank reaches this stop.
  subroutine Check_Order ( n, btype, nline, b, f, bp, fp, np )
    use IR_Precision, only: str
    use FUSS_Mod_MPI, only: mpi_stop_all
    implicit none
    integer, intent(in) :: n, btype, nline, b, f, bp, fp, np

    if ( b > bp .or. ( b == bp .and. f >= fp ) ) return
    call mpi_stop_all ( '[ERROR] '//trim(bc_name)//' line '//trim(str(.true.,nline))//' (record '//trim(str(.true.,n))// &
      ', type '//trim(str(.true.,btype))//'): block '//trim(str(.true.,b))//', face '//trim(str(.true.,f))// &
      ' comes after block '//trim(str(.true.,bp))//', face '//trim(str(.true.,fp))//' (record '//trim(str(.true.,np))// &
      '): the records of a block must come together, the blocks in increasing order, and within a block those of '// &
      'each face, the faces 1 to 6 in order' )

  end subroutine Check_Order


  !─────────────────────────────────────────────────────────────────────────────
  ! Need_R, Need_I: stop every rank on the first of the values v of record n, type btype, line nline of the file, still
  !   EMPTY after the read of its property line (a null value, ",,"). names: their names, blank-separated, in the order
  !   of the line; the last name stands for the values after it.
  subroutine Need_R ( n, btype, nline, v, names )
    implicit none
    integer, intent(in)          :: n, btype, nline
    real(R8), intent(in)         :: v(:)
    character(len=*), intent(in) :: names
    ! Local
    integer :: k

    do k = 1, size(v)
      if ( v(k) == EMPTY ) call Empty_Field ( n, btype, nline, Name_Of ( names, k ) )
    end do

  end subroutine Need_R


  subroutine Need_I ( n, btype, nline, v, names )
    implicit none
    integer, intent(in)          :: n, btype, nline
    integer, intent(in)          :: v(:)
    character(len=*), intent(in) :: names
    ! Local
    integer :: k

    do k = 1, size(v)
      if ( v(k) == IEMPTY ) call Empty_Field ( n, btype, nline, Name_Of ( names, k ) )
    end do

  end subroutine Need_I


  !─────────────────────────────────────────────────────────────────────────────
  ! Need_Finite: stop every rank on the first of the values v of record n, type btype, line nline of the file that is not
  !   finite (NaN or infinity): the numbers of a property line. names as for Need_R. The test reads the bits of each value
  !   (Not_Finite), and comes before the test of EMPTY (Need_R): every comparison with a NaN is false, so that test lets a
  !   NaN through, and with -ffast-math, an option of the RELEASE build, the compiler can take a NaN for EMPTY.
  subroutine Need_Finite ( n, btype, nline, v, names )
    use FUSS_Finite_m, only: Not_Finite
    use FUSS_Mod_MPI,  only: mpi_stop_all
    implicit none
    integer, intent(in)          :: n, btype, nline
    real(R8), intent(in)         :: v(:)
    character(len=*), intent(in) :: names
    ! Local
    integer :: k
    character(len=240) :: msg

    do k = 1, size(v)
      if ( Not_Finite ( v(k) ) ) then
        write(msg,'(3A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', btype, &
          '): the value of '//trim(Name_Of ( names, k ))//' is not finite (NaN or infinity)'
        call mpi_stop_all ( trim(msg) )
      end if
    end do

  end subroutine Need_Finite


  !─────────────────────────────────────────────────────────────────────────────
  ! Empty_Field: stop every rank on the field what of the property line of record n, type btype, line nline of the
  !   file, left empty.
  subroutine Empty_Field ( n, btype, nline, what )
    use FUSS_Mod_MPI, only: mpi_stop_all
    implicit none
    integer, intent(in)          :: n, btype, nline
    character(len=*), intent(in) :: what
    ! Local
    character(len=240) :: msg

    write(msg,'(3A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', btype, &
      '): the value of '//trim(what)//' is empty'
    call mpi_stop_all ( trim(msg) )

  end subroutine Empty_Field


  !─────────────────────────────────────────────────────────────────────────────
  ! Name_Of: the k-th blank-separated word of names, or the last one when there are fewer.
  pure function Name_Of ( names, k ) result ( w )
    implicit none
    character(len=*), intent(in) :: names
    integer, intent(in)          :: k
    character(len=len(names))    :: w
    ! Local
    integer :: p, q, m

    w = ' '
    p = 1
    m = 0
    do
      do while ( p <= len_trim(names) )
        if ( names(p:p) /= ' ' ) exit
        p = p + 1
      end do
      if ( p > len_trim(names) ) exit
      q = index ( names(p:), ' ' )
      if ( q == 0 ) then
        q = len(names) + 1
      else
        q = p + q - 1
      end if
      m = m + 1
      w = names(p:q-1)
      if ( m == k ) exit
      p = q
    end do

  end function Name_Of


end module FUSS_IO_BC
