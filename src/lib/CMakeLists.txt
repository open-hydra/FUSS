file(GLOB_RECURSE FUSS_SRC
    CONFIGURE_DEPENDS
    ${CMAKE_CURRENT_SOURCE_DIR}/*.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/*.c
)

add_library(FUSSL ${FUSS_SRC})
add_library(FUSSL::FUSSL ALIAS FUSSL)
# MORPHL: the mesh-motion component (lib/MORPH), called through numerics/space/Adapter_Morph.f90 only
target_link_libraries(FUSSL PRIVATE FiNeR::FiNeR ORION MORPHL)

target_include_directories(FUSSL INTERFACE $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>)

IF(USE_OPENMP)
    SET_TARGET_PROPERTIES(FUSSL PROPERTIES
                          COMPILE_FLAGS "${OpenMP_Fortran_FLAGS}"
                          LINK_FLAGS "${OpenMP_Fortran_FLAGS}")
ENDIF(USE_OPENMP)

IF(USE_MPI)
    target_compile_definitions(FUSSL PUBLIC USE_MPI)
    target_link_libraries(FUSSL PUBLIC MPI::MPI_Fortran)
    # An mpi module paired with a compiler that cannot ignore the types of choice buffers declares no
    # interfaces for the routines with choice buffers (MPI 4.1, Section 19.1.3), as the gfortran modules of
    # Intel MPI do: gfortran >= 10 then stops on calls of one such routine with buffers of different types
    # or ranks. -fallow-argument-mismatch turns those errors into warnings; it is set in MPI builds only,
    # and on Mod_MPI.f90 only, the one file that makes such calls: the builds without MPI, and the other
    # files of FUSS in the MPI builds, keep the full check.
    IF(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 10)
        set_source_files_properties(parallel/Mod_MPI.f90 PROPERTIES COMPILE_OPTIONS -fallow-argument-mismatch)
    ENDIF()
ENDIF(USE_MPI)

# Lib_Stencil_Metrics computes the face metrics of the diffusive fluxes (at set-up, and after every step of a moving
# mesh). Through link-time optimisation gfortran inlined and contracted its routine Face_Inverse differently in the
# default and in the MPI build (29 and 32 fused multiply-adds in the linked binaries), so the MPI binary on one rank
# did not give the serial binary's bytes on skewed meshes. Compiled without link-time optimisation the file gives the
# same machine code in both builds (gfortran 12: the two objects hold the same code and data bytes and the same
# relocations, 23 fused multiply-adds in Face_Inverse), and contraction is left as in every other file. On the cases
# where it was compared, the MPI binary on one rank then gives the serial binary's bytes, and the serial binary the
# bytes of a build with no option for this file. These are identities measured on those cases, not an equivalence of
# the code: a change of this file or of the compiler is measured again.
IF(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set_source_files_properties(numerics/space/Lib_Stencil_Metrics.f90 PROPERTIES COMPILE_OPTIONS -fno-lto)
ENDIF()

# The TecIO switch is ORION's (USE_TECIO). Without TecIO ORION stops with exit
# status 0 at the first binary Tecplot read or write, so FUSS refuses the input.
IF(DEFINED USE_TECIO AND NOT USE_TECIO)
    target_compile_definitions(FUSSL PUBLIC FUSS_NO_TECIO)
ENDIF()


# # Install library
# install(TARGETS FUSSL
#     EXPORT FUSSLTargets
#     ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
#     LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
#     RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
# )

# # Install Fortran modules
# install(DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}/
#         DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

# # Install export set
# install(EXPORT FUSSLTargets
#     FILE FUSSLTargets.cmake
#     NAMESPACE FUSS::
#     DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/FUSS
# )

# write_basic_package_version_file(
#     "${CMAKE_CURRENT_BINARY_DIR}/FUSSConfigVersion.cmake"
#     VERSION 1.0.0
#     COMPATIBILITY AnyNewerVersion
# )

# configure_package_config_file(
#     "${CMAKE_CURRENT_SOURCE_DIR}/cmake/FUSSConfig.cmake.in"
#     "${CMAKE_CURRENT_BINARY_DIR}/FUSSConfig.cmake"
#     INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/FUSS
# )

# install(FILES
#     "${CMAKE_CURRENT_BINARY_DIR}/FUSSConfig.cmake"
#     "${CMAKE_CURRENT_BINARY_DIR}/FUSSConfigVersion.cmake"
#     DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/FUSS
# )