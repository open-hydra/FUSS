!> Unit check of the rows of the values of the boundary records (FUSS_domain_type: bcv, the row bc%val). Allocate_BC
!> gives every record a row; keep_own_values, after the partition, leaves a rank the rows of the records it works on
!> — those of its own blocks, and the connections (101) whose source block is its own — in the order of the records,
!> and row 0, outside the table, to every other record: a build with bounds checking then stops on a value asked of
!> a record of another rank. Checked on one list of ten records over three blocks, the blocks 1 and 3 given to rank 0
!> and block 2 to rank 1, as the ranks 0, 1 and 2 (which has no block) of a run, the rows written by hand; the value
!> each row held comes with it; a second call moves nothing and leaves the table where it is in memory, as does the
!> call with one rank, where every record keeps its row. With the
!> argument "lost" the blocks are given to the ranks a second time after the first call: the record of a block the
!> rank did not have has no row any more, and the run stops (test OwnRowsLost reads the stop's line).
program own_rows_check
  use, intrinsic :: iso_c_binding, only: c_ptr, c_loc, c_associated
  use FUSS_Advanced_Types_m,  only: FUSS_domain_type
  use FUSS_IO_BC,             only: Allocate_BC
  use FUSS_Mod_MPI,           only: block_owner, mpi_rank_
  use FUSS_Mod_GhostExchange, only: keep_own_values
  implicit none
  integer, parameter :: NR = 10, NB = 3
  ! the records: code, block, source block (0: none)
  integer, parameter :: code(NR) = [ 301, 101, 101, 102, 306, 101, 101, 300, 103, 101 ]
  integer, parameter :: blk(NR)  = [   1,   1,   2,   2,   3,   3,   2,   2,   1,   3 ]
  integer, parameter :: src(NR)  = [   0,   2,   1,   1,   0,   2,   3,   0,   2,   1 ]
  integer, parameter :: owner(NB) = [ 0, 1, 0 ]
  ! the row of each record on the ranks 0, 1 and 2 (0: not a record the rank works on), and the rows of each rank
  integer, parameter :: rows(NR,0:2) = reshape( [ &
    1, 2, 3, 0, 4, 5, 6, 0, 7, 8, &
    0, 1, 2, 3, 0, 4, 5, 6, 0, 0, &
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0 ], [ NR, 3 ] )
  integer, parameter :: nown(0:2) = [ 8, 6, 0 ]
  type(FUSS_domain_type), target :: d
  type(c_ptr) :: at
  character(len=16) :: arg
  integer :: r, i, pass, nfail

  nfail = 0
  call get_command_argument ( 1, arg )

  if ( trim(arg) == 'lost' ) then
    call fresh ( d )
    allocate ( block_owner(NB) ) ; block_owner = owner ; mpi_rank_ = 1
    call keep_own_values ( d )
    block_owner = [ 1, 0, 0 ]        ! block 1 now this rank's: its wall record (1) has no row
    call keep_own_values ( d )
    print '(A)', 'OwnRows: FAIL (no stop for a record that lost its row)'
    error stop 1
  endif

  do r = 0, 2
    call fresh ( d )
    if ( allocated(block_owner) ) deallocate ( block_owner )
    allocate ( block_owner(NB) ) ; block_owner = owner ; mpi_rank_ = r
    do pass = 1, 2                   ! the second call moves nothing
      if ( pass == 2 .and. size(d%bcv) > 0 ) at = c_loc ( d%bcv(1) )
      call keep_own_values ( d )
      if ( pass == 2 .and. size(d%bcv) > 0 ) &
        call check ( c_associated ( at, c_loc ( d%bcv(1) ) ), 'a second call leaves the table in place', r, pass, 0, 1 )
      call check ( d%n_val == nown(r), 'the rows of a rank', r, pass, d%n_val, nown(r) )
      call check ( size(d%bcv) == nown(r), 'the size of the table', r, pass, size(d%bcv), nown(r) )
      do i = 1, NR
        call check ( d%bc(i)%val == rows(i,r), 'the row of a record', r, i, d%bc(i)%val, rows(i,r) )
        if ( d%bc(i)%val < 1 .or. d%bc(i)%val > size(d%bcv) ) cycle
        call check ( nint(d%bcv(d%bc(i)%val)%ext_flux) == i .and. nint(d%bcv(d%bc(i)%val)%Tw_face) == 100 + i .and. &
                     nint(d%bcv(d%bc(i)%val)%Tg(6)) == 200 + i .and. nint(d%bcv(d%bc(i)%val)%Mg1%c(3,3)) == 300 + i, &
                     'the values of a record in its row', r, i, nint(d%bcv(d%bc(i)%val)%ext_flux), i )
      enddo
    enddo
  enddo

  ! one rank: every record its own, the rows as Allocate_BC gave them
  call fresh ( d )
  deallocate ( block_owner ) ; mpi_rank_ = 0
  at = c_loc ( d%bcv(1) )
  call keep_own_values ( d )
  call check ( c_associated ( at, c_loc ( d%bcv(1) ) ), 'one rank: the table stays in place', 0, 0, 0, 1 )
  call check ( d%n_val == NR .and. size(d%bcv) == NR, 'one rank: a row for every record', 0, 0, d%n_val, NR )
  do i = 1, NR
    call check ( d%bc(i)%val == i, 'one rank: the row of a record', 0, i, d%bc(i)%val, i )
    call check ( nint(d%bcv(i)%ext_flux) == i, 'one rank: the values of a record', 0, i, nint(d%bcv(i)%ext_flux), i )
  enddo

  if ( nfail > 0 ) then
    print '(A,I0,A)', 'OwnRows: FAIL (', nfail, ' checks)'
    error stop 1
  endif
  print '(A)', 'OwnRows: PASS (ten records, three blocks: the rows of the ranks 0, 1 and 2, the values with their rows, '// &
               'a second call, one rank)'

contains

  !> The ten records with a row each (Allocate_BC), every row marked with its record's number
  subroutine fresh ( dom )
    type(FUSS_domain_type), intent(out) :: dom
    integer :: k
    dom%nb = NB
    call Allocate_BC ( dom, NR, 0, [ 1, 5, 1, 1 ] )
    do k = 1, NR
      dom%bc(k)%type = code(k) ; dom%bc(k)%b = blk(k) ; dom%bc(k)%bs = src(k)
      call check ( dom%bc(k)%val == k, 'a row for every record at the read', 0, k, dom%bc(k)%val, k )
      dom%bcv(k)%ext_flux = real(k, kind(1d0)) ; dom%bcv(k)%Tw_face = real(100 + k, kind(1d0))
      dom%bcv(k)%Tg(6) = real(200 + k, kind(1d0)) ; dom%bcv(k)%Mg1%c(3,3) = real(300 + k, kind(1d0))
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
