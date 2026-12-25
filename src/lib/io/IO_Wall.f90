module FUSS_IO_Wall
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use FUSS_Config_Types_m, only: obj_io, obj_io_bc
  use FUSS_Global_m
  use FUSS_Parameters_m
  use Lib_ORION_data
  implicit none
  ! Wall output, one container per multigrid level (index = domain%mg_level): allocated on
  ! every rank, filled and written on root only
  type(ORION_data), allocatable :: IOwall(:)

contains

  subroutine Initialize_Wall_File ( domain, extension )
    use FUSS_Advanced_Types_m
    use IR_Precision
    implicit none
    type(FUSS_domain_type), intent(in) :: domain
    character(len=*), intent(in)       :: extension
    ! Local
    integer :: b, f, bb, i, j, k, lv

    lv = domain%mg_level
    IOwall(lv)%tec%extension = extension
    obj_io%Onwall = 2
    obj_io%Owallnames = '"Tw" "qw"'

    allocate(IOwall(lv)%block(1:count(obj_io_bc%viscous_flag)))

    bb = 0
    do b = 1, domain % nb; do f = 1, 6
      if (obj_io_bc%viscous_flag( b , f )) then
        bb = bb + 1
        IOwall(lv)%block(bb)%name = 'B'//trim(str(.true.,b))//'F'//trim(str(.true.,f))
        select case(f)
        case(1)
          allocate(IOwall(lv)%block(bb)%mesh(1:3,0:0,0:domain%blk(b)%dim(2),0:domain%blk(b)%dim(3)))
          allocate(IOwall(lv)%block(bb)%vars(1:obj_io%Onwall,1,1:domain%blk(b)%dim(2),1:domain%blk(b)%dim(3)))
          do k = 0, domain%blk(b)%dim(3); do j = 0, domain%blk(b)%dim(2)
              IOwall(lv) % block(bb) % mesh(1,0,j,k) = domain % blk(b) % node(0,j,k) % c(1)
              IOwall(lv) % block(bb) % mesh(2,0,j,k) = domain % blk(b) % node(0,j,k) % c(2)
              IOwall(lv) % block(bb) % mesh(3,0,j,k) = domain % blk(b) % node(0,j,k) % c(3)
              ! Section to fool compiler...
              if (IOwall(lv)%block(bb)%mesh(1,0,j,k)==0d0 .and. &
                  IOwall(lv)%block(bb)%mesh(2,0,j,k)==0d0 .and. &
                  IOwall(lv)%block(bb)%mesh(3,0,j,k)==0d0) &
              print*, IOwall(lv) % block(bb) % mesh(:,0,j,k)
          enddo; enddo
        case(2)
          allocate(IOwall(lv)%block(bb)%mesh(1:3,0:0,0:domain%blk(b)%dim(2),0:domain%blk(b)%dim(3)))
          allocate(IOwall(lv)%block(bb)%vars(1:obj_io%Onwall,1,1:domain%blk(b)%dim(2),1:domain%blk(b)%dim(3)))
          do k = 0, domain%blk(b)%dim(3); do j = 0, domain%blk(b)%dim(2)
              IOwall(lv) % block(bb) % mesh(:,0,j,k) = domain % blk(b) % node(domain%blk(b)%dim(1),j,k) % c
          enddo; enddo
        case(3)
          allocate(IOwall(lv)%block(bb)%mesh(1:3,0:domain%blk(b)%dim(1),0:0,0:domain%blk(b)%dim(3)))
          allocate(IOwall(lv)%block(bb)%vars(1:obj_io%Onwall,1:domain%blk(b)%dim(1),1,1:domain%blk(b)%dim(3)))
          do k = 0, domain%blk(b)%dim(3); do i = 0, domain%blk(b)%dim(1)
              IOwall(lv) % block(bb) % mesh(:,i,0,k) = domain % blk(b) % node(i,0,k) % c
          enddo; enddo
        case(4)
          allocate(IOwall(lv)%block(bb)%mesh(1:3,0:domain%blk(b)%dim(1),0:0,0:domain%blk(b)%dim(3)))
          allocate(IOwall(lv)%block(bb)%vars(1:obj_io%Onwall,1:domain%blk(b)%dim(1),1,1:domain%blk(b)%dim(3)))
          do k = 0, domain%blk(b)%dim(3); do i = 0, domain%blk(b)%dim(1)
              IOwall(lv) % block(bb) % mesh(:,i,0,k) = domain % blk(b) % node(i,domain%blk(b)%dim(2),k) % c
          enddo; enddo
        case(5)
          allocate(IOwall(lv)%block(bb)%mesh(1:3,0:domain%blk(b)%dim(1),0:domain%blk(b)%dim(2),0:0))
          allocate(IOwall(lv)%block(bb)%vars(1:obj_io%Onwall,1:domain%blk(b)%dim(1),1:domain%blk(b)%dim(2),1))
          do j = 0, domain%blk(b)%dim(2); do i = 0, domain%blk(b)%dim(1)
              IOwall(lv) % block(bb) % mesh(:,i,j,0) = domain % blk(b) % node(i,j,0) % c
          enddo; enddo
        case(6)
          allocate(IOwall(lv)%block(bb)%mesh(1:3,0:domain%blk(b)%dim(1),0:domain%blk(b)%dim(2),0:0))
          allocate(IOwall(lv)%block(bb)%vars(1:obj_io%Onwall,1:domain%blk(b)%dim(1),1:domain%blk(b)%dim(2),1))
          do j = 0, domain%blk(b)%dim(2); do i = 0, domain%blk(b)%dim(1)
              IOwall(lv) % block(bb) % mesh(:,i,j,0) = domain % blk(b) % node(i,j,domain%blk(b)%dim(3)) % c
          enddo; enddo
        end select
        ! Cells of the face in each direction, 0 across it: the vtk writer of ORION (a978930) sizes the block
        ! file with them (the Tecplot writer takes the sizes from the mesh array); as in MOSE (IO_Wall.f90:100-104)
        IOwall(lv)%block(bb)%Ni = size(IOwall(lv)%block(bb)%mesh, 2) - 1
        IOwall(lv)%block(bb)%Nj = size(IOwall(lv)%block(bb)%mesh, 3) - 1
        IOwall(lv)%block(bb)%Nk = size(IOwall(lv)%block(bb)%mesh, 4) - 1
      endif
    enddo; enddo

  end subroutine Initialize_Wall_File


  !> Update the orion-field data and write them accordingly to the chosen format (vtk,tecplot)
  subroutine Write_Wall_Solution( domain, file )
    use Lib_VTK
    use Lib_Tecplot
    use FUSS_Advanced_Types_m
    use FUSS_Parameters_m
    use FUSS_Mod_MPI, only: mpi_is_root
    use FUSS_Mod_GhostExchange, only: mpi_io_barrier
    use strings, only: parse
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    character(len=llen), intent(in)       :: file
    ! Local
    character(len=llen) :: path
    character(len=llen) :: localpath_vtk
    character(len=llen) :: written   ! The file the output writes, named by its warning
    character(len=llen) :: vtknames
    character(len=llen) :: name
    integer             :: E_IO, lv
    character(len=clen) :: format(2)

    lv = domain%mg_level

    ! Each rank computes wall properties for its local blocks and reduces to root.
    ! (collective — all ranks must call)
    call Extract_Properties_From_BC( domain )

    if (mpi_is_root) then
      path = 'OUTPUT/'
      call parse(obj_io%sol_format,' ', format)

      ! The file of the output, for its write and its warning: OUTPUT/, file without its leading '/' and .vtm,
      ! .tec or .szplt (OUTPUT/field.tec)
      name = file
      if ( name(1:1) == '/' ) name = name(2:)
      ! Write the IOwall accordingly to the solution format
      E_IO = 0
      select case(trim(format(1)))
      case('vtk')
        IOwall(lv)%vtk%format = trim(format(2))
        ! The .vtm lists the block files relative to its own folder: the leading '/' of file is dropped, as for the field
        ! files (IO_Solution); the time is the solution time of the Tecplot outputs, minus the global iteration count in a
        ! steady run (it was the -1 of domain%time)
        localpath_vtk = trim(path)//'vtk/'
        call execute_command_line('mkdir -p '//trim(localpath_vtk))
        vtknames = unquoted(obj_io%Owallnames)
        written = trim(path)//trim(name)//'.vtm'
        E_IO = vtk_write_structured_multiblock(orion=IOwall(lv),vtspath=trim(localpath_vtk)//trim(name), &
                                               vtmpath=trim(path)//trim(name),varnames=vtknames,time=IOwall(lv)%solutiontime, &
                                               mode=trim(obj_io%atomic_output))
      case('tecplot')
        IOwall(lv)%tec%format = trim(format(2))
        written = trim(path)//trim(name)//trim(IOwall(lv)%tec%extension)
        E_IO = tec_write_structured_multiblock(orion=IOwall(lv),varnames=obj_io%Owallnames, &
                                               filename=trim(written), &
                                               mode=trim(obj_io%atomic_output))
      end select
      ! A write that fails (disk full, quota, permission) leaves the previous file, or with atomic-output = false a cut
      ! one: say so, and go on (the next output may succeed)
      if ( E_IO /= 0 ) write(*,'(A,I0,A)') ' [WARNING] '//trim(written)//' was not written (status ', E_IO, &
                                           '): disk full, quota or permission?'
    end if

    ! Synchronize all ranks after I/O
    call mpi_io_barrier()

  end subroutine Write_Wall_Solution


  !> Compute wall BC properties on all ranks (local blocks only), reduce to root,
  !> and fill IOwall on root. Collective — all ranks must call.
  !> The wall temperature and heat flux are those of the residual (BC_Wall: Wall_Temperature with ghosts = .true.) at
  !> the field written. The ghost cells hold the input of the last stage of the step (Fill_Ghost_Cell runs before the
  !> fluxes of every stage), not that field: they are filled from it here, and what the fill overwrote (the ghost cells
  !> of every block this rank holds, chimera donor copies included, and the Tg, matIDg of the records) is put back
  !> after, so that the run does not depend on the output: Compute_dt of the next step reads the ghost cells of the
  !> connections before its first fill (boundary_k in Mod_dt).
  subroutine Extract_Properties_From_BC ( domain )
    use FUSS_Advanced_Types_m
    use FUSS_Global_m
    use FUSS_Mod_MPI, only: mpi_is_root, is_local_block, mpi_reduce_sum_r8_array
    use FUSS_Lib_BC_Fluxes_Wall, only: Wall_Temperature
    use FUSS_Lib_Ghost, only: Fill_Ghost_Cell
    implicit none
    type(FUSS_domain_type), intent(inout) :: domain
    ! Local
    real(R8), dimension(2) :: Ovar
    integer :: f, lower, upper, i, b, bb, Bm, Im, Jm, Km, Fm, Is, Js, Ks
    integer :: n_wall_total, wall_i, lv
    real(R8), allocatable :: wall_buf(:)
    type :: kept_block_t
      real(R8), allocatable :: T(:,:,:), matID(:,:,:)
    end type kept_block_t
    type(kept_block_t), allocatable :: kept(:)
    real(R8), allocatable :: kept_Tg(:,:), kept_matIDg(:)

    lv = domain%mg_level

    ! The state that the ghost fill overwrites, then the fill from the field written (collective: exchanges between the
    ! ranks)
    allocate ( kept(domain%nb) )
    do b = 1, domain%nb
      if (allocated(domain%blk(b)%T))     kept(b)%T     = domain%blk(b)%T
      if (allocated(domain%blk(b)%matID)) kept(b)%matID = domain%blk(b)%matID
    end do
    allocate ( kept_Tg(6, domain%nbound), kept_matIDg(domain%nbound) )
    do i = 1, domain%nbound
      kept_Tg(:,i)   = domain%bc(i)%Tg
      kept_matIDg(i) = domain%bc(i)%matIDg
    end do
    !$omp parallel
    call Fill_Ghost_Cell ( domain )
    !$omp end parallel

    ! Count total BC cells across all viscous faces
    n_wall_total = 0
    do b = 1, domain%nb
      do f = 1, 6
        if (obj_io_bc%viscous_flag(b,f)) n_wall_total = n_wall_total + domain%n_bf(b,f)
      end do
    end do

    allocate(wall_buf(2 * n_wall_total))
    wall_buf = 0d0

    ! Each rank computes Ovar only for its local blocks
    upper = 0; wall_i = 0
    do b = 1, domain%nb
      do f = 1, 6
        lower = upper + 1
        upper = upper + domain%n_bf(b,f)
        if (.not. obj_io_bc%viscous_flag(b,f)) cycle

        do i = lower, upper
          wall_i = wall_i + 1
          Bm = domain%bc(i)%b
          if (.not. is_local_block(Bm)) cycle

          Im = domain % bc(i) % i
          Jm = domain % bc(i) % j
          Km = domain % bc(i) % k
          Fm = domain % bc(i) % f
          Ovar = 0d0
          if (domain % bc(i) % type >= 301 .and. domain % bc(i) % type <= 305) then
            ! As the residual: ghosts = .true., the ghost cells just filled from this field (above); the fill also set
            ! the values of the time tables at the output time (Ghost_Wall)
            call Wall_Temperature ( Im, Jm, Km, Fm, domain % blk(Bm), domain % bc(i), .true., Ovar(1), Ovar(2) )
          endif
          wall_buf(2*(wall_i-1)+1 : 2*wall_i) = Ovar
        enddo

      enddo ! face
    enddo ! block

    ! The state of the run back, as it was before the fill above
    do b = 1, domain%nb
      if (allocated(kept(b)%T))     domain%blk(b)%T     = kept(b)%T
      if (allocated(kept(b)%matID)) domain%blk(b)%matID = kept(b)%matID
    end do
    do i = 1, domain%nbound
      domain%bc(i)%Tg     = kept_Tg(:,i)
      domain%bc(i)%matIDg = kept_matIDg(i)
    end do
    deallocate ( kept, kept_Tg, kept_matIDg )

    ! Reduce wall_buf to root. Each cell is owned by exactly one rank, so SUM gives
    ! correct values.
    call mpi_reduce_sum_r8_array(wall_buf, 2*n_wall_total)

    ! Root fills IOwall from the gathered buffer
    if (mpi_is_root) then
      upper = 0; wall_i = 0; bb = 0
      do b = 1, domain%nb
        do f = 1, 6
          lower = upper + 1
          upper = upper + domain%n_bf(b,f)
          if (.not. obj_io_bc%viscous_flag(b,f)) cycle
          bb = bb + 1

          do i = lower, upper
            wall_i = wall_i + 1
            Ovar = wall_buf(2*(wall_i-1)+1 : 2*wall_i)

            select case(f)
              case(1,2); Is = 1               ; Js = domain%bc(i)%j ; Ks = domain%bc(i)%k
              case(3,4); Is = domain%bc(i)% i ; Js = 1              ; Ks = domain%bc(i)%k
              case(5,6); Is = domain%bc(i)% i ; Js = domain%bc(i)%j ; Ks = 1
            end select
            IOwall(lv)%block(bb)%vars(1, Is, Js, Ks) = Ovar(1)
            IOwall(lv)%block(bb)%vars(2, Is, Js, Ks) = Ovar(2)
          enddo

        enddo ! face
      enddo ! block
    end if

    deallocate(wall_buf)

  end subroutine Extract_Properties_From_BC
  
end module FUSS_IO_Wall