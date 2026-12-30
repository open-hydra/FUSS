!> @brief The value of atomic-output that a run takes, from input.ini or from FUSS_atomic_default: the driver of the
!>        AtomicOutput test (input-io/atomic-output.sh).
!>
!> Sets FUSS_atomic_default to its first argument, as a program that runs FUSS (hydra) does before the set-up, reads
!> the input.ini of the working directory as the set-up does (Read_Inifile) and writes the value that the run takes:
!>     atomic-output <value>
!> With a second argument, a file that then takes the place of input.ini, it reads input.ini again as a reading during
!> the run does (Read_Inifile_Runtime) and writes the value then in force:
!>     atomic-output-reread <value>
program FUSS_atomic_default_check
  use FUSS_Config_Types_m, only: obj_io, FUSS_atomic_default
  use FUSS_Read_Ini,       only: Read_Inifile, Read_Inifile_Runtime
  use FUSS_Mod_MPI,        only: mpi_init_env, mpi_finalize_env
  implicit none
  character(len=64)  :: value
  character(len=512) :: second

  call mpi_init_env()
  call get_command_argument(1, value)
  FUSS_atomic_default = trim(value)
  call Read_Inifile()
  write(*,'(A)') ' atomic-output '//trim(obj_io%atomic_output)
  if (command_argument_count() > 1) then
    call get_command_argument(2, second)
    call execute_command_line('cp '//trim(second)//' input.ini')
    call Read_Inifile_Runtime(1)
    write(*,'(A)') ' atomic-output-reread '//trim(obj_io%atomic_output)
  end if
  call mpi_finalize_env()

end program FUSS_atomic_default_check
