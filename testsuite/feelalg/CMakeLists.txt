set_directory_properties(PROPERTIES LABELS "testsuite;testsuite-feelpp;testalg")
foreach(TEST petsc umfpack ublas graph sub_matrix eigen3_tensor)
  feelpp_add_test( ${TEST}  NO_MPI_TEST )
endforeach()

feelpp_get_compile_definition(Feelpp::feelpp FEELPP_HAS_PETSC)
feelpp_get_compile_definition(Feelpp::feelpp FEELPP_HAS_SLEPC)
if(FEELPP_HAS_PETSC)
  feelpp_add_test( topetsc  NO_MPI_TEST )
  feelpp_add_test( hpddm NO_MPI_TEST )
  feelpp_add_test( hpddm_two_level CLI "--test-hpddm-one-level.pc-type=hpddm --test-hpddm-algebraic-two-level.pc-type=hpddm --test-hpddm-algebraic-two-level.pc-hpddm-levels-1-st-pc-type=mat --test-hpddm-algebraic-two-level.pc-hpddm-levels-1-eps-nev=2" )
  feelpp_add_test( hpddm_laplacian CLI "--gmsh.hsize=0.2 --test-hpddm-laplacian.pc-type=hpddm" )
  feelpp_add_test( mumps )
  # Run the opt-in Feel++ case separately from the PETSc reproducer and its macOS defaults.
  if ( NProcs2 GREATER 1 )
    foreach( mode IN ITEMS 0 10 )
      set( rhs_test feelpp_test_mumps_rhs_${mode}-np-2 )
      add_test( NAME ${rhs_test}
        COMMAND ${CMAKE_COMMAND} -E env --unset=PETSC_OPTIONS
                ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                $<TARGET_FILE:feelpp_test_mumps> --run_test=mumpssuite/feelpp_rhs_mode
                --log_level=all -- ${MPIEXEC_POSTFLAGS}
                --pc-factor-mumps.icntl-20=${mode} --directory=testsuite/${rhs_test} --rm )
      set_tests_properties( ${rhs_test} PROPERTIES
        LABELS "testalg;testsuite;testsuite-feelpp" PROCESSORS 2
        TIMEOUT ${FEELPP_DEFAULT_TEST_TIMEOUT}
        SKIP_REGULAR_EXPRESSION "Skipping MUMPS RHS modes" )
      feelpp_append_solver_runtime_env( ${rhs_test} )
    endforeach()
  endif()

  foreach(TEST vector matrix matvec)
    feelpp_add_test( ${TEST} )
  endforeach()
endif()

feelpp_add_test( backend )

feelpp_add_test( nlsolve_eigen NO_MPI_TEST )
feelpp_add_test( matrix_block )
feelpp_add_test( prepost_solve CFG test_prepost_solve.cfg )
feelpp_add_test( add_matrix )

if ( FEELPP_HAS_SLEPC )
  feelpp_add_test( eigenmode CFG test_eigenmode.cfg )
endif()

feelpp_add_test( ptap )
feelpp_add_test( tensor )
feelpp_add_test( functionspace_element_guard )
