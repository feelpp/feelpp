# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
# SPDX-FileContributor: Vincent Chabannes <vincent.chabannes@feelpp.org>
#
# SPDX-FileCopyrightText: 2026 University of Strasbourg
#
# SPDX-License-Identifier: LGPL-3.0-or-later

set_directory_properties(PROPERTIES LABELS "testsuite;testsuite-feelpp;testdiscr")

feelpp_add_test( aitken NO_MPI_TEST )

feelpp_add_test( disc NO_MPI_TEST )
feelpp_add_test( element )
feelpp_add_test( element_interpolation )
feelpp_add_test( element_compatible_interpolation )
feelpp_add_test( natural_second_operators )
feelpp_add_test( piola_second_operators_2d )
feelpp_add_test( piola_second_operators_3d )
feelpp_add_test( differential_interpolation_2d )
feelpp_add_test( differential_interpolation_3d )
feelpp_add_test( elementminmax CFG test_elementminmax.cfg GEO test_elementminmax2d.geo test_elementminmax3d.geo )
feelpp_add_test( element_serialize NO_MPI_TEST )
feelpp_add_test( evaluator )

feelpp_add_test( functionallinearfree )
feelpp_add_test( fspace_context )
feelpp_add_test( functionspace_manager_baseline )
feelpp_add_test( functionspace_manager )
feelpp_add_test( geomap )
feelpp_add_test( geomap_order_validity )
feelpp_add_test( geomap_representation )
feelpp_add_test( geomap_frames )
feelpp_add_test( geomap_inverse )
feelpp_add_test( curved_geomap_mesh )
feelpp_add_test( localization )

feelpp_add_test( spacefunc )

# comment out as it breaks compilation in the legacy testsuite pipeline
# feelpp_add_test( space_0d SKIP_TEST )


feelpp_add_test( hdiv CFG test_hdiv.cfg NO_MPI_TEST SKIP_TEST)
feelpp_add_test( hdiv_oneelt CFG test_hdiv_oneelt.cfg NO_MPI_TEST )
# feelpp_add_test( hdiv3D CFG test_hdiv3D.cfg)
feelpp_add_test( hdiv3D_oneelt CFG test_hdiv3D_oneelt.cfg NO_MPI_TEST )
feelpp_add_test( hcurl_oneelt CFG test_hcurl_oneelt.cfg NO_MPI_TEST )
feelpp_add_test( hcurl_assembly CFG test_hcurl_assembly.cfg GEO two_elements_mesh.geo eight_elements_mesh.msh NO_MPI_TEST)
feelpp_add_test( hcurl CFG test_hcurl.cfg )
feelpp_add_test( hcurl_lag CFG test_hcurl.cfg DEFS HL_DIM=3 HL_ORDER=1)
feelpp_add_test( hcurl3D_oneelt CFG test_hcurl3D_oneelt.cfg NO_MPI_TEST )

feelpp_add_test( continuity_h1 )
feelpp_add_test( continuity_hdiv NO_MPI_TEST )
feelpp_add_test( continuity_hcurl NO_MPI_TEST )
feelpp_add_test( broken_fe )
feelpp_add_test( de_rham )
feelpp_add_test( de_rham_3d )
feelpp_add_test( curved_piola_2d )
feelpp_add_test( curved_piola_3d )

feelpp_add_test( functionals NO_MPI_TEST )

feelpp_add_test( lambda )
feelpp_add_test( lift )
feelpp_add_test( lm )
feelpp_add_test( lowerdim_entity )
feelpp_add_test( meshstructured )
feelpp_add_test( mesh_transfinite CFG test_mesh_transfinite.cfg GEO test_mesh_transfinite.geo )
feelpp_add_test( mixed )
feelpp_add_test( normal3d )
feelpp_add_test( on_inside GEO test_on_inside.geo)

feelpp_add_test( operatorlinearfree )
feelpp_add_test( project NO_MPI_TEST)
feelpp_add_test( projector CLI "--pc-type=gasm --gmsh.hsize=0.2" ) # avoid destructor issue with LU-mumps in //
feelpp_add_test( spaces )

feelpp_add_test( stencil )

feelpp_add_test( makemesh )
feelpp_add_test( submesh )
feelpp_add_test( trace )
feelpp_add_test( element_component )
feelpp_add_test( element_component_3d )
feelpp_add_test( matrixfield )
feelpp_add_test( tensorformat NO_MPI_TEST )
feelpp_add_test( tensorfield_evaluate NO_MPI_TEST )

if ( FEELPP_HAS_FFTW )
  feelpp_add_test( multiscaleimage)
endif()

feelpp_add_test( matching NO_MPI_TEST )

feelpp_add_test( wire_basket CLI "--gmsh.hsize=0.075" )
feelpp_add_test( mortar CFG test_mortar.cfg NO_MPI_TEST)
feelpp_add_test( mortar2 NO_MPI_TEST)

feelpp_add_test( extended )

feelpp_add_test( nlSolveComposite CFG test_nlSolveComposite.cfg)
feelpp_add_test( project_prodspace )

if ( FEELPP_HAS_SLEPC )
  feelpp_add_test( eigs )
endif()

feelpp_add_test( twolaplaciansdistributed )
feelpp_add_test( masterworker_laplacian )

feelpp_add_test( markerhdf5_2D SRCS test_markerhdf5.cpp DEFS CHECKH5_DIM=2 GEO markerhdf5_2D.geo)
feelpp_add_test( markerhdf5_3D SRCS test_markerhdf5.cpp DEFS CHECKH5_DIM=3 GEO markerhdf5_3D.geo)

feelpp_add_test( upmarker_faces )
feelpp_add_test( listofrange )

feelpp_add_test( productspaces CLI "--pc-type=gasm --sub-pc-factor-mat-solver-package-type=umfpack" )
feelpp_add_test( staticcondensation_rhs )
feelpp_add_test( productspaces_dirichlet SRCS test_productspaces_dirichlet.cpp CFG test_productspaces_dirichlet.cfg GEO square_mmarked.geo CLI "--pc-type=gasm --sub-pc-factor-mat-solver-package-type=umfpack" )
feelpp_add_test( space_cst )
# feelpp_add_test( element0D )
feelpp_add_test( space_on_range )

feelpp_add_test( idelements)

feelpp_add_test( twospacesmap )

feelpp_add_test( on_dofs SRCS test_on_dofs.cpp GEO square_mmarked.geo CFG test_on_dofs.cfg )
#! not functional yet
# feelpp_add_test( element0D )

feelpp_add_test( operatorlagrangep1 CLI "--pc-type=gamg --gmsh.hsize=0.25" )

feelpp_add_test( oseen_header NO_MPI_TEST )
feelpp_add_test( sensors CFG sensors.cfg GEO sensorsdesc.json )

feelpp_add_test( geometricspace )

feelpp_add_test( pch_dynamic NO_MPI_TEST )
# The legacy suite contains single-element checks; only this trace regression
# exercises distributed meshes, without running those serial-only checks.
set(_pch_dynamic_trace_nprocs ${NProcs2})
if(MPIEXEC_MAX_NUMPROCS AND MPIEXEC_MAX_NUMPROCS LESS _pch_dynamic_trace_nprocs)
  set(_pch_dynamic_trace_nprocs ${MPIEXEC_MAX_NUMPROCS})
endif()
if(_pch_dynamic_trace_nprocs GREATER 1)
  set(_pch_dynamic_trace_test feelpp_test_pch_dynamic_trace-np-${_pch_dynamic_trace_nprocs})
  add_test(NAME ${_pch_dynamic_trace_test}
    COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${_pch_dynamic_trace_nprocs} ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:feelpp_test_pch_dynamic> --log_level=all
      --run_test=test_pch_dynamic/dynamic_continuous_p0_distributed_trace --
      ${MPIEXEC_POSTFLAGS}
      --directory=testsuite/test_pch_dynamic_trace_np_${_pch_dynamic_trace_nprocs} --rm)
  get_test_property(feelpp_test_pch_dynamic-np-1 LABELS _pch_dynamic_trace_labels)
  get_test_property(feelpp_test_pch_dynamic-np-1 ENVIRONMENT _pch_dynamic_trace_environment)
  set_tests_properties(${_pch_dynamic_trace_test} PROPERTIES
    LABELS "${_pch_dynamic_trace_labels}" PROCESSORS ${_pch_dynamic_trace_nprocs} TIMEOUT 300)
  if(_pch_dynamic_trace_environment)
    set_property(TEST ${_pch_dynamic_trace_test} PROPERTY ENVIRONMENT "${_pch_dynamic_trace_environment}")
  endif()
endif()
feelpp_add_test( scalar_pde_acceptance )
feelpp_add_test( compatible_pde_acceptance )
feelpp_add_test( dynamic_order_math_parity NO_MPI_TEST )
feelpp_add_test( hdiv_runtime_order_parity NO_MPI_TEST )
feelpp_add_test( doftable_fe_contract )
feelpp_add_test( periodic_mesh_functionspace SRCS test_periodic_mesh_functionspace.cpp NO_MPI_TEST )
feelpp_add_test( functionspace_composite_guardrails NO_MPI_TEST )
feelpp_add_test( functionspace_composite_fieldsplit )
feelpp_add_test( productspace_contract NO_MPI_TEST )
feelpp_add_test( productfunctionspaces_adapter NO_MPI_TEST )
feelpp_add_test( mixedspace_product_helpers NO_MPI_TEST )
feelpp_add_test( single_space_product_blockforms NO_MPI_TEST )
feelpp_add_test( mortar_functionspace_contract NO_MPI_TEST )
feelpp_add_test( functionspace_legacy_composite_disabled NO_MPI_TEST DEFS FEELPP_ENABLE_LEGACY_COMPOSITE_FUNCTIONSPACE=0 )
