!> The storage size, in bytes, of every derived type whose size the memory model (test/tools/memmodel.py) takes from
!> the parser of the type definitions (test/tools/types_layout.py), as this compiler lays the types out: one line
!> "<type> <bytes>" each, names in lower case. test/tools/check_type_sizes.py compares the lines with the parser's
!> sizes of the same sources (test TypeSizes).
program type_sizes
  use FUSS_Base_Types_m,     only: FUSS_tensor_3D_type, FUSS_vector_3D_type, FUSS_f_metrics_type
  use FUSS_Advanced_Types_m, only: bc_type, FUSS_bc_type, FUSS_bc_tr_type, bc_null_type
  use Morph_Types_m,         only: morph_vec3_t, morph_tens3_t, morph_face_t
  implicit none
  type(FUSS_tensor_3D_type) :: tens
  type(FUSS_vector_3D_type) :: vec
  type(FUSS_f_metrics_type) :: fmet
  type(bc_type)             :: bc0
  type(FUSS_bc_type)        :: bc
  type(FUSS_bc_tr_type)     :: tr
  type(bc_null_type)        :: nul
  type(morph_vec3_t)        :: mvec
  type(morph_tens3_t)       :: mtens
  type(morph_face_t)        :: mface

  call line ( 'fuss_tensor_3d_type', storage_size(tens) )
  call line ( 'fuss_vector_3d_type', storage_size(vec) )
  call line ( 'fuss_f_metrics_type', storage_size(fmet) )
  call line ( 'bc_type',             storage_size(bc0) )
  call line ( 'fuss_bc_type',        storage_size(bc) )
  call line ( 'fuss_bc_tr_type',     storage_size(tr) )
  call line ( 'bc_null_type',        storage_size(nul) )
  call line ( 'morph_vec3_t',        storage_size(mvec) )
  call line ( 'morph_tens3_t',       storage_size(mtens) )
  call line ( 'morph_face_t',        storage_size(mface) )

contains

  subroutine line ( name, bits )
    character(len=*), intent(in) :: name
    integer, intent(in) :: bits
    print '(A,1X,I0)', name, bits / 8
  end subroutine line

end program type_sizes
