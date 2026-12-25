!> Unit check of message_count (Mod_MPI.f90), the count of one MPI message from its factors, multiplied in 64 bits: it is
!> returned at the limit of the default integer (2**31 - 1) and just below it; just above it (2**31), with a negative
!> factor and with factors whose whole product passes 64 bits (2**64, which a 64-bit product wraps to 0) the run stops
!> with exit code 1 and the message. A zero factor gives 0, also after factors whose product alone would not fit. The
!> stops run in a child process: this program again, with the case as its argument.
program message_count_check
  use FUSS_Mod_MPI, only: message_count
  implicit none
  integer, parameter :: big = huge(0)                 ! 2147483647 = 2**31 - 1
  character(len=*), parameter :: text = 'the count of one MPI message is 2147483647 values at most'
  character(len=4096) :: self
  character(len=32)   :: arg
  integer :: nfail, n

  if ( command_argument_count() > 0 ) then
    call get_command_argument(1, arg)
    select case ( trim(arg) )
      case ('above')    ; n = message_count( [2, 2**30], 'the check', 1 )
      case ('negative') ; n = message_count( [3, -1], 'the check', 1 )
      case ('wide')     ; n = message_count( [65536, 65536, 65536, 65536], 'the check', 1 )
      case default      ; n = -1
    end select
    ! reached only when message_count returned (the call is not in the print: it writes to the same unit when it stops)
    print '(A,I0)', 'message_count returned ', n
    stop
  endif

  call get_command_argument(0, self)
  nfail = 0
  call expect( [big],              big,     'at the limit, 2**31 - 1' )
  call expect( [1, big, 1],        big,     'at the limit, with factors 1' )
  call expect( [2, 1073741823],    big - 1, 'just below the limit, 2 x 1073741823' )
  call expect( [0, 2**30, 2**30],  0,       'a zero factor first' )
  call expect( [2**30, 2**30, 0],  0,       'a zero factor after factors whose product does not fit' )
  call stops( 'above',    'just above the limit, 2 x 2**30 = 2**31' )
  call stops( 'negative', 'a negative factor' )
  call stops( 'wide',     '2**64, which a 64-bit product wraps to 0' )

  if ( nfail > 0 ) then
    print '(A,I0,A)', 'MessageCount: FAIL (', nfail, ' checks)'
    error stop 1
  endif
  print '(A)', 'MessageCount: PASS (returned at 2**31 - 1 and below; stops above it, on a negative factor, past 64 bits)'

contains

  subroutine expect ( factors, want, what )
    integer, intent(in) :: factors(:), want
    character(len=*), intent(in) :: what
    integer :: got
    got = message_count( factors, 'the check', 1 )
    if ( got /= want ) then
      print '(A,A,A,I0,A,I0)', '  FAIL ', what, ': ', got, ' instead of ', want
      nfail = nfail + 1
    else
      print '(A,A,A,I0)', '  ok   ', what, ': ', got
    endif
  end subroutine expect

  subroutine stops ( which, what )
    character(len=*), intent(in) :: which, what
    character(len=512) :: line, logf
    integer :: rc, cs, u, ios
    logical :: seen
    logf = 'message_count_check.'//which//'.log'
    call execute_command_line( trim(self)//' '//which//' > '//trim(logf)//' 2>&1', exitstat = rc, cmdstat = cs )
    seen = .false.
    open( newunit = u, file = trim(logf), status = 'old', action = 'read', iostat = ios )
    if ( ios == 0 ) then
      do
        read( u, '(A)', iostat = ios ) line
        if ( ios /= 0 ) exit
        if ( index( line, text ) > 0 ) seen = .true.
      enddo
      close( u )
    endif
    if ( cs /= 0 .or. rc /= 1 .or. .not. seen ) then
      print '(A,A,A,I0,A,L1)', '  FAIL ', what, ': exit code ', rc, ', message seen ', seen
      nfail = nfail + 1
    else
      print '(A,A,A)', '  ok   ', what, ': exit code 1 and the message'
    endif
  end subroutine stops

end program message_count_check
