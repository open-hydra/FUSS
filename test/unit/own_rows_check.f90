!> Unit check of the rows a rank keeps after the partition (FUSS_domain_type): the values of the boundary records (bcv,
!> the row bc%val; keep_own_values) and the rows of the walls and of the connections (bcw, bcc and, on the rows of bcc,
!> bcpg and bcaif; the row bc%aux; keep_own_rows). Allocate_BC gives every record a row of values and every wall and
!> connection a row of its table. After the partition a rank holds the rows of the records it works on — those of its
!> own blocks, and the connections (101) whose source block is its own — in the order of the records, each table
!> from the first row it had, and every other record has row 0, outside the tables: a build with bounds checking then
!> stops on a value asked of a record of another rank. The rows of the chimera faces and of the ablating walls stay
!> whole and where they are. Checked on one list of twelve records over three blocks, the blocks 1 and 3 given to
!> rank 0 and block 2 to rank 1, as the ranks 0, 1 and 2 (which has no block) of a run, the rows written by hand; the
!> values each row held come with it; a second call moves nothing and leaves the tables where they are in memory, as
!> do the calls with one rank, where every record keeps its rows. With the argument "lost" the blocks are given to
!> the ranks a second time after the first call: the record of a block the rank did not have has no row of values
!> any more, and the run stops (test OwnRowsLost reads the stop's line); with "lostrow" the same for the row of a
!> wall (test OwnTableRowsLost). With "lostone" and "lostrowone", on three ranks (tests OwnRowsLostMPI and
!> OwnTableRowsLostMPI, own_rows_mpi.sh), the blocks are given a second time so that rank 1 alone gains a block and
!> finds a record without its row, while ranks 0 and 2 find nothing: every rank must stop (the stop is collective); a
!> rank that returned would go on to the next collective call, as the set-up does. The routines make a collective call
!> on every rank, so the program starts MPI in a build with MPI (one process: the other modes).
program own_rows_check
  use, intrinsic :: iso_c_binding, only: c_ptr, c_loc, c_associated
  use FUSS_Advanced_Types_m,  only: FUSS_domain_type
  use FUSS_Config_Types_m,    only: obj_darcy
  use FUSS_IO_BC,             only: Allocate_BC
  use FUSS_Mod_MPI,           only: block_owner, mpi_rank_, mpi_size_, mpi_init_env, mpi_finalize_env, &
                                    mpi_allreduce_max_r8
  use FUSS_Mod_GhostExchange, only: keep_own_values, keep_own_rows
  implicit none
  integer, parameter :: NR = 12, NB = 3
  ! the records: code, block, source block (0: none)
  integer, parameter :: code(NR) = [ 301, 101, 101, 102, 306, 101, 101, 300, 103, 101, 303, 101 ]
  integer, parameter :: blk(NR)  = [   1,   1,   2,   2,   3,   3,   2,   2,   1,   3,   2,   2 ]
  integer, parameter :: src(NR)  = [   0,   2,   1,   1,   0,   2,   3,   0,   2,   1,   0,   2 ]
  integer, parameter :: owner(NB) = [ 0, 1, 0 ]
  ! the rows of the four tables at the read (walls, connections, chimera faces, ablating walls: one sequence) and the
  ! row of each record there, as the reader's Next_Row gives them
  integer, parameter :: nrow(4) = [ 2, 6, 1, 1 ]
  integer, parameter :: aux0(NR) = [ 1, 3, 4, 9, 10, 5, 6, 0, 0, 7, 2, 8 ]
  ! the row of values of each record on the ranks 0, 1 and 2 (0: not a record the rank works on), and their count
  integer, parameter :: rows(NR,0:2) = reshape( [ &
    1, 2, 3, 0, 4, 5, 6, 0, 7, 8, 0, 0, &
    0, 1, 2, 3, 0, 4, 5, 6, 0, 0, 7, 8, &
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 ], [ NR, 3 ] )
  integer, parameter :: nown(0:2) = [ 8, 8, 0 ]
  ! the row of each record in the table of its code on the ranks 0, 1 and 2, and the walls and connections each keeps
  integer, parameter :: auxr(NR,0:2) = reshape( [ &
    1, 3, 4, 9, 10, 5, 6, 0, 0, 7, 0, 0, &
    0, 3, 4, 9, 10, 5, 6, 0, 0, 0, 1, 7, &
    0, 0, 0, 9, 10, 0, 0, 0, 0, 0, 0, 0 ], [ NR, 3 ] )
  integer, parameter :: nwall(0:2) = [ 1, 1, 0 ], nconn(0:2) = [ 5, 5, 0 ]
  type(FUSS_domain_type), target :: d
  type(c_ptr) :: at, atw, atc
  character(len=16) :: arg
  integer :: r, i, pass, nfail, a
  real(kind(1d0)) :: x

  nfail = 0
  call mpi_init_env ()
  call get_command_argument ( 1, arg )
  ! the ghost pressure stencil and the halves of the face flow of the connections are allocated under these two
  obj_darcy%enabled = .true. ; obj_darcy%trbdf2 = .true.

  if ( trim(arg) == 'lostone' .or. trim(arg) == 'lostrowone' ) then
    if ( mpi_size_ /= 3 ) then
      print '(A,I0,A)', 'OwnRows: FAIL (', mpi_size_, ' ranks: this mode runs on 3)'
      error stop 1
    endif
    call fresh ( d )
    allocate ( block_owner(NB) ) ; block_owner = owner
    if ( trim(arg) == 'lostone' ) call keep_own_values ( d )
    if ( trim(arg) == 'lostrowone' ) call keep_own_rows ( d )
    ! block 3 now rank 1's too: its records 5 and 10 have no row of values there, record 10 no row of its table;
    ! rank 0 only lost block 3 and rank 2 has none: they find nothing
    block_owner = [ 0, 1, 1 ]
    if ( trim(arg) == 'lostone' ) call keep_own_values ( d )
    if ( trim(arg) == 'lostrowone' ) call keep_own_rows ( d )
    call mpi_allreduce_max_r8 ( 1d0, x )      ! the next collective call of the set-up (its reductions)
    print '(A,I0,A)', 'OwnRows: FAIL (rank ', mpi_rank_, ' went on after a record of rank 1 lost its row)'
    error stop 1
  endif

  if ( trim(arg) == 'lost' ) then
    call fresh ( d )
    allocate ( block_owner(NB) ) ; block_owner = owner ; mpi_rank_ = 1
    call keep_own_values ( d )
    block_owner = [ 1, 0, 0 ]        ! block 1 now this rank's: its wall record (1) has no row
    call keep_own_values ( d )
    print '(A)', 'OwnRows: FAIL (no stop for a record that lost its row)'
    error stop 1
  endif
  if ( trim(arg) == 'lostrow' ) then
    call fresh ( d )
    allocate ( block_owner(NB) ) ; block_owner = owner ; mpi_rank_ = 1
    call keep_own_rows ( d )
    block_owner = [ 1, 0, 0 ]        ! block 1 now this rank's: its wall record (1) has no row in the walls' table
    call keep_own_rows ( d )
    print '(A)', 'OwnRows: FAIL (no stop for a wall that lost its row)'
    error stop 1
  endif

  do r = 0, 2
    call fresh ( d )
    if ( allocated(block_owner) ) deallocate ( block_owner )
    allocate ( block_owner(NB) ) ; block_owner = owner ; mpi_rank_ = r
    do pass = 1, 2                   ! the second call moves nothing
      if ( pass == 2 .and. size(d%bcv) > 0 ) at = c_loc ( d%bcv(1) )
      if ( pass == 2 .and. size(d%bcw) > 0 ) atw = c_loc ( d%bcw(lbound(d%bcw,1)) )
      if ( pass == 2 .and. size(d%bcc) > 0 ) atc = c_loc ( d%bcc(lbound(d%bcc,1)) )
      call keep_own_values ( d )
      call keep_own_rows ( d )
      if ( pass == 2 .and. size(d%bcv) > 0 ) &
        call check ( c_associated ( at, c_loc ( d%bcv(1) ) ), 'a second call leaves the table in place', r, pass, 0, 1 )
      if ( pass == 2 .and. size(d%bcw) > 0 ) &
        call check ( c_associated ( atw, c_loc ( d%bcw(lbound(d%bcw,1)) ) ), &
                     'a second call leaves the walls in place', r, pass, 0, 1 )
      if ( pass == 2 .and. size(d%bcc) > 0 ) &
        call check ( c_associated ( atc, c_loc ( d%bcc(lbound(d%bcc,1)) ) ), &
                     'a second call leaves the connections in place', r, pass, 0, 1 )
      call check ( d%n_val == nown(r), 'the rows of a rank', r, pass, d%n_val, nown(r) )
      call check ( size(d%bcv) == nown(r), 'the size of the table', r, pass, size(d%bcv), nown(r) )
      do i = 1, NR
        call check ( d%bc(i)%val == rows(i,r), 'the row of a record', r, i, d%bc(i)%val, rows(i,r) )
        if ( d%bc(i)%val < 1 .or. d%bc(i)%val > size(d%bcv) ) cycle
        call check ( nint(d%bcv(d%bc(i)%val)%ext_flux) == i .and. nint(d%bcv(d%bc(i)%val)%Tw_face) == 100 + i .and. &
                     nint(d%bcv(d%bc(i)%val)%Tg(6)) == 200 + i .and. nint(d%bcv(d%bc(i)%val)%Mg1%c(3,3)) == 300 + i, &
                     'the values of a record in its row', r, i, nint(d%bcv(d%bc(i)%val)%ext_flux), i )
      enddo
      ! the walls and the connections: the rank's own, each table from the first row it had; the others whole
      ! (the lower bound of a table without rows reads 1: checked where the rank keeps a row)
      call check ( size(d%bcw) == nwall(r), 'the walls of a rank', r, pass, size(d%bcw), nwall(r) )
      call check ( size(d%bcc) == nconn(r), 'the connections of a rank', r, pass, size(d%bcc), nconn(r) )
      call check ( size(d%bcpg,2) == nconn(r) .and. size(d%bcpg,1) == 6, &
                   'the ghost pressure stencils of a rank', r, pass, size(d%bcpg,2), nconn(r) )
      call check ( size(d%bcaif,2) == nconn(r) .and. size(d%bcaif,1) == 2, &
                   'the halves of the face flow of a rank', r, pass, size(d%bcaif,2), nconn(r) )
      if ( nwall(r) > 0 ) call check ( lbound(d%bcw,1) == 1, 'the first row of the walls', r, pass, lbound(d%bcw,1), 1 )
      if ( nconn(r) > 0 ) then
        call check ( lbound(d%bcc,1) == nrow(1) + 1, 'the first row of the connections', r, pass, lbound(d%bcc,1), &
                     nrow(1) + 1 )
        call check ( lbound(d%bcpg,2) == nrow(1) + 1 .and. lbound(d%bcaif,2) == nrow(1) + 1, &
                     'the first row of the stencils and of the halves', r, pass, lbound(d%bcpg,2), nrow(1) + 1 )
      endif
      call check ( lbound(d%bch,1) == 9 .and. ubound(d%bch,1) == 9 .and. d%bch(9)%ni(1) == 904, &
                   'the chimera faces stay whole', r, pass, size(d%bch), 1 )
      call check ( lbound(d%bca,1) == 10 .and. ubound(d%bca,1) == 10 .and. nint(d%bca(10)%sdot) == 1005, &
                   'the ablating walls stay whole', r, pass, size(d%bca), 1 )
      do i = 1, NR
        a = d%bc(i)%aux
        call check ( a == auxr(i,r), 'the table row of a record', r, i, a, auxr(i,r) )
        if ( a == 0 ) cycle
        select case ( code(i) )
          case (301:305)
            if ( a < lbound(d%bcw,1) .or. a > ubound(d%bcw,1) ) cycle
            call check ( nint(d%bcw(a)%Tw) == 400 + i .and. nint(d%bcw(a)%eps) == 450 + i, &
                         'the values of a wall in its row', r, i, nint(d%bcw(a)%Tw), 400 + i )
            call check ( allocated(d%bcw(a)%BCtime%var), 'the time table of a wall in its row', r, i, 0, 1 )
            if ( allocated(d%bcw(a)%BCtime%var) ) &
              call check ( d%bcw(a)%BCtime%exists .and. size(d%bcw(a)%BCtime%var) == 3 .and. &
                           nint(d%bcw(a)%BCtime%var(3)) == 470 + i, &
                           'the time table of a wall in its row', r, i, nint(d%bcw(a)%BCtime%var(3)), 470 + i )
          case (101)
            if ( a < lbound(d%bcc,1) .or. a > ubound(d%bcc,1) ) cycle
            call check ( nint(d%bcc(a)%q_if) == 500 + i .and. nint(d%bcc(a)%qh_if) == 550 + i, &
                         'the values of a connection in its row', r, i, nint(d%bcc(a)%q_if), 500 + i )
            call check ( allocated(d%bcc(a)%chig), 'the ghost chi stencil of a connection in its row', r, i, 0, 1 )
            if ( allocated(d%bcc(a)%chig) ) &
              call check ( size(d%bcc(a)%chig) == 2 .and. nint(d%bcc(a)%chig(2)) == 600 + i, &
                           'the ghost chi stencil of a connection in its row', r, i, nint(d%bcc(a)%chig(2)), 600 + i )
            call check ( nint(d%bcpg(1,a)) == 700 + i .and. nint(d%bcpg(6,a)) == 750 + i, &
                         'the ghost pressure stencil of a connection in its row', r, i, nint(d%bcpg(6,a)), 750 + i )
            call check ( nint(d%bcaif(1,a)) == 800 + i .and. nint(d%bcaif(2,a)) == 850 + i, &
                         'the halves of the face flow of a connection in its row', r, i, nint(d%bcaif(2,a)), 850 + i )
        end select
      enddo
    enddo
  enddo

  ! one rank: every record its own, the rows as Allocate_BC and the read gave them
  call fresh ( d )
  deallocate ( block_owner ) ; mpi_rank_ = 0
  at = c_loc ( d%bcv(1) ) ; atw = c_loc ( d%bcw(1) ) ; atc = c_loc ( d%bcc(nrow(1) + 1) )
  call keep_own_values ( d )
  call keep_own_rows ( d )
  call check ( c_associated ( at, c_loc ( d%bcv(1) ) ), 'one rank: the table stays in place', 0, 0, 0, 1 )
  call check ( c_associated ( atw, c_loc ( d%bcw(1) ) ), 'one rank: the walls stay in place', 0, 0, 0, 1 )
  call check ( c_associated ( atc, c_loc ( d%bcc(nrow(1) + 1) ) ), 'one rank: the connections stay in place', 0, 0, 0, 1 )
  call check ( d%n_val == NR .and. size(d%bcv) == NR, 'one rank: a row for every record', 0, 0, d%n_val, NR )
  call check ( size(d%bcw) == nrow(1) .and. size(d%bcc) == nrow(2), 'one rank: every wall and connection', 0, 0, &
               size(d%bcw) + size(d%bcc), nrow(1) + nrow(2) )
  do i = 1, NR
    call check ( d%bc(i)%val == i, 'one rank: the row of a record', 0, i, d%bc(i)%val, i )
    call check ( nint(d%bcv(i)%ext_flux) == i, 'one rank: the values of a record', 0, i, nint(d%bcv(i)%ext_flux), i )
    call check ( d%bc(i)%aux == aux0(i), 'one rank: the table row of a record', 0, i, d%bc(i)%aux, aux0(i) )
  enddo

  if ( nfail > 0 ) then
    print '(A,I0,A)', 'OwnRows: FAIL (', nfail, ' checks)'
    error stop 1
  endif
  print '(A)', 'OwnRows: PASS (twelve records, three blocks: the rows of the ranks 0, 1 and 2 in the values and in the '// &
               'walls'' and connections'' tables, the values with their rows, a second call, one rank)'
  call mpi_finalize_env ()

contains

  !> The twelve records with a row of values each and the rows of their tables (Allocate_BC; the table rows as the
  !> reader gives them), every row marked with its record's number
  subroutine fresh ( dom )
    type(FUSS_domain_type), intent(out) :: dom
    integer :: k, row
    dom%nb = NB
    call Allocate_BC ( dom, NR, 0, nrow )
    do k = 1, NR
      dom%bc(k)%type = code(k) ; dom%bc(k)%b = blk(k) ; dom%bc(k)%bs = src(k) ; dom%bc(k)%rec = k
      call check ( dom%bc(k)%val == k, 'a row for every record at the read', 0, k, dom%bc(k)%val, k )
      dom%bcv(k)%ext_flux = real(k, kind(1d0)) ; dom%bcv(k)%Tw_face = real(100 + k, kind(1d0))
      dom%bcv(k)%Tg(6) = real(200 + k, kind(1d0)) ; dom%bcv(k)%Mg1%c(3,3) = real(300 + k, kind(1d0))
      row = aux0(k)
      dom%bc(k)%aux = row
      select case ( code(k) )
        case (301:305)
          dom%bcw(row)%Tw = real(400 + k, kind(1d0)) ; dom%bcw(row)%eps = real(450 + k, kind(1d0))
          dom%bcw(row)%BCtime%exists = .true. ; dom%bcw(row)%BCtime%n = 3
          allocate ( dom%bcw(row)%BCtime%time(3), dom%bcw(row)%BCtime%var(3) )
          dom%bcw(row)%BCtime%time = 0d0 ; dom%bcw(row)%BCtime%var = real(470 + k, kind(1d0))
        case (101)
          dom%bcc(row)%q_if = real(500 + k, kind(1d0)) ; dom%bcc(row)%qh_if = real(550 + k, kind(1d0))
          allocate ( dom%bcc(row)%chig(2) ) ; dom%bcc(row)%chig = real(600 + k, kind(1d0))
          dom%bcpg(1,row) = real(700 + k, kind(1d0)) ; dom%bcpg(6,row) = real(750 + k, kind(1d0))
          dom%bcaif(1,row) = real(800 + k, kind(1d0)) ; dom%bcaif(2,row) = real(850 + k, kind(1d0))
        case (102)
          dom%bch(row)%ni(1) = 900 + k
        case (306)
          dom%bca(row)%sdot = real(1000 + k, kind(1d0))
      end select
    enddo
  end subroutine fresh

  subroutine check ( ok, what, rank, item, got, want )
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    integer,          intent(in) :: rank, item, got, want
    if ( ok ) return
    nfail = nfail + 1
    print '(A,I0,A,I0,A,I0,A,I0)', 'FAIL  '//what//': rank ', rank, ', item ', item, ': ', got, ', expected ', want
  end subroutine check

end program own_rows_check
