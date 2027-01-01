!> Unit check of the rows of the tables beside the boundary records (FUSS_domain_type: bcw, bcc, bch, bca). Allocate_BC
!> numbers the rows of the four tables in one sequence and Next_Row gives a record the next row of the table of its
!> code (bc%aux), so that the row of a record lies inside the bounds of its own table and outside those of every other
!> one: a build with bounds checking then stops on a row asked of another code's table. Checked on four lists of
!> records, the expected tables, rows and bounds written by hand: every table with rows; an empty table at the start
!> and one between two tables with rows; one table alone; no table at all. A record of a code without a table has row
!> 0, outside every table. The stencil arrays of the connections (bcpg
!> under the Darcy closure, bcaif under its tr-bdf2 step) are on the rows of bcc, and absent without them.
program table_rows_check
  use FUSS_Advanced_Types_m, only: FUSS_domain_type
  use FUSS_Config_Types_m,   only: obj_darcy
  use FUSS_IO_BC,            only: Allocate_BC, Next_Row, Table_Of
  implicit none
  integer, parameter :: NC = 4, NMAX = 12
  ! the codes of the records, in the order of the file (0: no record)
  integer, parameter :: codes(NMAX,NC) = reshape( [ &
    301, 101, 300, 306, 102, 305, 201, 103, 104, 307, 302, 101, &
    101, 306, 103, 101, 307, 300,   0,   0,   0,   0,   0,   0, &
    104, 102, 300,   0,   0,   0,   0,   0,   0,   0,   0,   0, &
    300, 103,   0,   0,   0,   0,   0,   0,   0,   0,   0,   0 ], [ NMAX, NC ] )
  ! the table of each record (1 walls, 2 connections, 3 chimera faces, 4 ablating walls, 0 none) and its row
  integer, parameter :: tabs(NMAX,NC) = reshape( [ &
    1, 2, 0, 4, 3, 1, 2, 0, 3, 4, 1, 2, &
    2, 4, 0, 2, 4, 0, 0, 0, 0, 0, 0, 0, &
    3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 ], [ NMAX, NC ] )
  integer, parameter :: rows(NMAX,NC) = reshape( [ &
    1, 4, 0, 9, 7, 2, 5, 0, 8, 10, 3, 6, &
    1, 3, 0, 2, 4, 0, 0, 0, 0,  0, 0, 0, &
    1, 2, 0, 0, 0, 0, 0, 0, 0,  0, 0, 0, &
    0, 0, 0, 0, 0, 0, 0, 0, 0,  0, 0, 0 ], [ NMAX, NC ] )
  integer, parameter :: nrec(NC) = [ 12, 6, 3, 2 ]
  ! the rows of each table and the bounds of the tables with rows (0, 0: an empty table)
  integer, parameter :: nrows(4,NC) = reshape( [ 3, 3, 2, 2,   0, 2, 0, 2,   0, 0, 2, 0,   0, 0, 0, 0 ], [ 4, NC ] )
  integer, parameter :: lows(4,NC)  = reshape( [ 1, 4, 7, 9,   0, 1, 0, 3,   0, 0, 1, 0,   0, 0, 0, 0 ], [ 4, NC ] )
  integer, parameter :: highs(4,NC) = reshape( [ 3, 6, 8, 10,  0, 2, 0, 4,   0, 0, 2, 0,   0, 0, 0, 0 ], [ 4, NC ] )
  type(FUSS_domain_type) :: d(NC), dd
  integer :: c, i, t, u, r, used(4), lo(4), hi(4), sz(4), nfail

  nfail = 0
  do c = 1, NC
    d(c)%nb = 1
    call Allocate_BC ( d(c), nrec(c), 0, nrows(:,c) )
    sz = [ size(d(c)%bcw), size(d(c)%bcc), size(d(c)%bch), size(d(c)%bca) ]
    lo = [ lbound(d(c)%bcw,1), lbound(d(c)%bcc,1), lbound(d(c)%bch,1), lbound(d(c)%bca,1) ]
    hi = [ ubound(d(c)%bcw,1), ubound(d(c)%bcc,1), ubound(d(c)%bch,1), ubound(d(c)%bca,1) ]
    do t = 1, 4
      call check ( sz(t) == nrows(t,c), 'the size of a table', c, t, sz(t), nrows(t,c) )
      if ( nrows(t,c) == 0 ) cycle   ! an empty table has no row to ask: its bounds read 1 and 0 whatever it was given
      call check ( lo(t) == lows(t,c),  'the first row of a table', c, t, lo(t), lows(t,c) )
      call check ( hi(t) == highs(t,c), 'the last row of a table',  c, t, hi(t), highs(t,c) )
    enddo
    call check ( size(d(c)%bc) == nrec(c), 'the records', c, 0, size(d(c)%bc), nrec(c) )
    ! the values of the records (bcv): a row for every record, in the order of the records (test OwnRows: the rows
    ! a rank keeps after the partition)
    call check ( size(d(c)%bcv) == nrec(c) .and. d(c)%n_val == nrec(c), 'a row of values for every record', c, 0, &
                 size(d(c)%bcv), nrec(c) )
    do i = 1, nrec(c)
      call check ( d(c)%bc(i)%val == i, 'the row of the values of a record', c, i, d(c)%bc(i)%val, i )
    enddo
    call check ( .not. allocated(d(c)%bcpg),  'bcpg without the Darcy closure', c, 0, 1, 0 )
    call check ( .not. allocated(d(c)%bcaif), 'bcaif without the tr-bdf2 step', c, 0, 1, 0 )
    used = 0
    do i = 1, nrec(c)
      t = Table_Of ( codes(i,c) )
      call check ( t == tabs(i,c), 'the table of a code', c, codes(i,c), t, tabs(i,c) )
      call Next_Row ( codes(i,c), used, nrows(:,c), i, i, r )
      call check ( r == rows(i,c), 'the row of a record', c, i, r, rows(i,c) )
      do u = 1, 4   ! inside its own table, outside every other one (the bounds are the arrays' own); row 0, of a
                    ! record without a table, outside every table
        if ( u == tabs(i,c) ) then
          call check ( sz(u) > 0 .and. r >= lo(u) .and. r <= hi(u), 'a row inside its table', c, i, r, u )
        else
          call check ( sz(u) == 0 .or. r < lo(u) .or. r > hi(u), 'a row outside another table', c, i, r, u )
        endif
      enddo
    enddo
    call check ( all( used == nrows(:,c) ), 'every row given', c, 0, sum(used), sum(nrows(:,c)) )
  enddo

  ! the stencil arrays of the connections, on the rows of bcc (the first list: rows 4 to 6)
  obj_darcy%enabled = .true. ; obj_darcy%trbdf2 = .true.
  dd%nb = 1
  call Allocate_BC ( dd, nrec(1), 0, nrows(:,1) )
  if ( allocated(dd%bcpg) .and. allocated(dd%bcaif) ) then
    call check ( all( shape(dd%bcpg)  == [ 6, 3 ] ), 'the shape of bcpg',  1, 0, size(dd%bcpg),  18 )
    call check ( all( shape(dd%bcaif) == [ 2, 3 ] ), 'the shape of bcaif', 1, 0, size(dd%bcaif), 6 )
    call check ( lbound(dd%bcpg,2)  == 4 .and. ubound(dd%bcpg,2)  == 6, 'the rows of bcpg',  1, 0, lbound(dd%bcpg,2),  4 )
    call check ( lbound(dd%bcaif,2) == 4 .and. ubound(dd%bcaif,2) == 6, 'the rows of bcaif', 1, 0, lbound(dd%bcaif,2), 4 )
  else
    call check ( .false., 'bcpg and bcaif allocated under the Darcy closure and its tr-bdf2 step', 1, 0, 0, 1 )
  endif

  if ( nfail > 0 ) then
    print '(A,I0,A)', 'TableRows: FAIL (', nfail, ' checks)'
    error stop 1
  endif
  print '(A)', 'TableRows: PASS (4 lists of records: tables, rows and bounds; each row inside its table only; bcpg, bcaif)'

contains

  subroutine check ( ok, what, list, item, got, want )
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    integer,          intent(in) :: list, item, got, want
    if ( ok ) return
    nfail = nfail + 1
    print '(A,I0,A,I0,A,I0,A,I0)', 'FAIL  '//what//': list ', list, ', item ', item, ': ', got, ', expected ', want
  end subroutine check

end program table_rows_check
