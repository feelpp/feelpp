/*
 * SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
 *
 * SPDX-FileCopyrightText: 2026 University of Strasbourg
 *
 * SPDX-License-Identifier: GPL-3.0-only
 */

#define BOOST_TEST_MODULE mumps testsuite

#include <optional>

#include <feel/feelcore/testsuite.hpp>
#include <feel/feelconfig.h>

#if defined(FEELPP_HAS_PETSC_H)
#include <petscksp.h>
#include <feel/feelalg/preconditionerpetsc.hpp>
#endif

FEELPP_ENVIRONMENT_NO_OPTIONS

namespace
{

#if defined(FEELPP_HAS_PETSC_H) && defined(PETSC_HAVE_MUMPS)
void
requirePetscSuccess( PetscErrorCode ierr, char const* where )
{
    if ( ierr )
    {
        char const* text = nullptr;
        PetscErrorMessage( ierr, &text, nullptr );
        BOOST_FAIL( where << " failed with PETSc error " << ierr << ": " << ( text ? text : "unknown error" ) );
    }
}

bool hasPetscOption( char const* key, char const* prefix = nullptr )
{
    PetscBool present = PETSC_FALSE;
    requirePetscSuccess( PetscOptionsHasName( nullptr, prefix, key, &present ),
                         "PetscOptionsHasName" );
    return present;
}

void solveWithMumps( std::optional<int> expectedRhs = {}, char const* prefix = nullptr )
{
    MPI_Comm comm = PETSC_COMM_WORLD;
    int commSize = 1;
    MPI_Comm_size( comm, &commSize );

    PetscInt n = 40 * commSize;
    Mat A = nullptr;
    Vec exact = nullptr;
    Vec rhs = nullptr;
    Vec sol = nullptr;
    KSP ksp = nullptr;
    PC pc = nullptr;

    requirePetscSuccess( PetscPushErrorHandler( PetscReturnErrorHandler, nullptr ), "PetscPushErrorHandler" );

    BOOST_TEST_CHECKPOINT( "creating distributed AIJ matrix" );
    requirePetscSuccess( MatCreateAIJ( comm, PETSC_DECIDE, PETSC_DECIDE, n, n, 3, nullptr, 3, nullptr, &A ), "MatCreateAIJ" );

    PetscInt rowStart = 0;
    PetscInt rowEnd = 0;
    requirePetscSuccess( MatGetOwnershipRange( A, &rowStart, &rowEnd ), "MatGetOwnershipRange" );

    BOOST_TEST_CHECKPOINT( "filling distributed tridiagonal matrix" );
    for ( PetscInt row = rowStart; row < rowEnd; ++row )
    {
        PetscInt cols[3];
        PetscScalar vals[3];
        PetscInt nnz = 0;

        if ( row == 0 || row == n - 1 )
        {
            cols[nnz] = row;
            vals[nnz] = 1.0;
            ++nnz;
        }
        else
        {
            cols[nnz] = row - 1;
            vals[nnz] = -1.0;
            ++nnz;

            cols[nnz] = row;
            vals[nnz] = 2.0;
            ++nnz;

            cols[nnz] = row + 1;
            vals[nnz] = -1.0;
            ++nnz;
        }

        requirePetscSuccess( MatSetValues( A, 1, &row, nnz, cols, vals, INSERT_VALUES ), "MatSetValues" );
    }

    BOOST_TEST_CHECKPOINT( "assembling distributed matrix" );
    requirePetscSuccess( MatAssemblyBegin( A, MAT_FINAL_ASSEMBLY ), "MatAssemblyBegin" );
    requirePetscSuccess( MatAssemblyEnd( A, MAT_FINAL_ASSEMBLY ), "MatAssemblyEnd" );

    BOOST_TEST_CHECKPOINT( "creating vectors" );
    requirePetscSuccess( VecCreateMPI( comm, PETSC_DECIDE, n, &exact ), "VecCreateMPI" );
    requirePetscSuccess( VecDuplicate( exact, &rhs ), "VecDuplicate(rhs)" );
    requirePetscSuccess( VecDuplicate( exact, &sol ), "VecDuplicate(sol)" );
    requirePetscSuccess( VecSet( exact, 1.0 ), "VecSet(exact)" );
    requirePetscSuccess( VecSet( sol, 0.0 ), "VecSet(sol)" );
    requirePetscSuccess( MatMult( A, exact, rhs ), "MatMult" );

    BOOST_TEST_CHECKPOINT( "configuring KSP/PC MUMPS LU" );
    requirePetscSuccess( KSPCreate( comm, &ksp ), "KSPCreate" );
    if ( prefix )
        requirePetscSuccess( KSPSetOptionsPrefix( ksp, prefix ), "KSPSetOptionsPrefix" );
    requirePetscSuccess( KSPSetOperators( ksp, A, A ), "KSPSetOperators" );
    requirePetscSuccess( KSPSetType( ksp, KSPPREONLY ), "KSPSetType" );
    requirePetscSuccess( KSPGetPC( ksp, &pc ), "KSPGetPC" );
    requirePetscSuccess( PCSetType( pc, PCLU ), "PCSetType" );
    requirePetscSuccess( PCFactorSetMatSolverType( pc, MATSOLVERMUMPS ), "PCFactorSetMatSolverType" );

    requirePetscSuccess( KSPSetFromOptions( ksp ), "KSPSetFromOptions" );
    if ( expectedRhs )
    {
        BOOST_REQUIRE( !hasPetscOption( "-mat_mumps_icntl_20", prefix ) );
        Feel::ConfigurePCLU lu( pc, nullptr, Feel::Environment::worldCommPtr(), "", "", {} );
    }

    BOOST_TEST_CHECKPOINT( "setting up MUMPS LU factorization" );
    requirePetscSuccess( KSPSetUp( ksp ), "KSPSetUp" );

    BOOST_TEST_CHECKPOINT( "solving with MUMPS LU factorization" );
    PetscErrorCode solveErr = KSPSolve( ksp, rhs, sol );
    requirePetscSuccess( solveErr, "KSPSolve" );

    if ( expectedRhs )
    {
        Mat factor = nullptr;
        PetscInt actualRhs = -1;
        requirePetscSuccess( PCFactorGetMatrix( pc, &factor ), "PCFactorGetMatrix" );
        requirePetscSuccess( MatMumpsGetIcntl( factor, 20, &actualRhs ), "MatMumpsGetIcntl" );
        BOOST_CHECK_EQUAL( actualRhs, *expectedRhs );
        BOOST_CHECK( !hasPetscOption( "-mat_mumps_icntl_20", prefix ) );
    }

    BOOST_TEST_CHECKPOINT( "checking MUMPS solve result" );
    KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    requirePetscSuccess( KSPGetConvergedReason( ksp, &reason ), "KSPGetConvergedReason" );
    BOOST_REQUIRE_GT( reason, 0 );

    requirePetscSuccess( VecAXPY( sol, -1.0, exact ), "VecAXPY" );
    PetscReal err = 0;
    requirePetscSuccess( VecNorm( sol, NORM_INFINITY, &err ), "VecNorm" );
    BOOST_CHECK_SMALL( static_cast<double>( err ), 1e-10 );

    requirePetscSuccess( KSPDestroy( &ksp ), "KSPDestroy" );
    requirePetscSuccess( VecDestroy( &sol ), "VecDestroy(sol)" );
    requirePetscSuccess( VecDestroy( &rhs ), "VecDestroy(rhs)" );
    requirePetscSuccess( VecDestroy( &exact ), "VecDestroy(exact)" );
    requirePetscSuccess( MatDestroy( &A ), "MatDestroy" );
    requirePetscSuccess( PetscPopErrorHandler(), "PetscPopErrorHandler" );
}
#endif

} // namespace

BOOST_AUTO_TEST_SUITE( mumpssuite )

BOOST_AUTO_TEST_CASE( distributed_lu_mumps_solve )
{
#if defined(FEELPP_HAS_PETSC_H) && defined(PETSC_HAVE_MUMPS)
    // Keep the original PETSc reproducer's defaults out of the Feel++ option tests.
    if ( !hasPetscOption( "-mat_mumps_icntl_21" ) )
        requirePetscSuccess( PetscOptionsSetValue( nullptr, "-mat_mumps_icntl_21", "0" ),
                             "PetscOptionsSetValue(-mat_mumps_icntl_21)" );
#if defined( MACOSX ) || defined( __APPLE__ )
    if ( !hasPetscOption( "-mat_mumps_icntl_20" ) )
        requirePetscSuccess( PetscOptionsSetValue( nullptr, "-mat_mumps_icntl_20", "0" ),
                             "PetscOptionsSetValue(-mat_mumps_icntl_20)" );
#endif
    solveWithMumps();
#else
    BOOST_TEST_MESSAGE( "PETSc/MUMPS support is not available; skipping MUMPS reproducer" );
#endif
}

//! @test On two ranks the dense RHS mode must survive the solve with either factor prefix.
//! The infinity error for the unit solution must stay below 1e-10 in both runs.
BOOST_AUTO_TEST_CASE( feelpp_rhs_mode, *boost::unit_test::disabled() )
{
#if !defined(FEELPP_HAS_PETSC_H) || !defined(PETSC_HAVE_MUMPS) || !defined(PETSC_PKG_MUMPS_VERSION_GE)
    BOOST_TEST_MESSAGE( "Skipping MUMPS RHS modes (PETSc/MUMPS support unavailable)" );
#elif !PETSC_VERSION_GE( 3, 14, 0 ) || !PETSC_PKG_MUMPS_VERSION_GE( 5, 3, 0 )
    BOOST_TEST_MESSAGE( "Skipping MUMPS RHS modes (requires PETSc >= 3.14 and MUMPS >= 5.3)" );
#else
    BOOST_REQUIRE_EQUAL( Feel::Environment::worldComm().globalSize(), 2 );
    auto const& option = Feel::Environment::vm()["pc-factor-mumps.icntl-20"];
    BOOST_REQUIRE( !option.empty() && !option.defaulted() );
    int const mode = option.as<int>();
    BOOST_REQUIRE( mode == 0 || mode == 10 );

    solveWithMumps( mode );
    solveWithMumps( mode, "rhs_" );
#endif
}

BOOST_AUTO_TEST_SUITE_END()
