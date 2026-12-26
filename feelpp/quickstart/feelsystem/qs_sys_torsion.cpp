// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileCopyrightText: 2026 University of Strasbourg
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>

#include <feel/feelcore/environment.hpp>
#include <feel/feeldiscr/pch.hpp>
#include <feel/feeldiscr/pchv.hpp>
#include <feel/feelfilters/exporter.hpp>
#include <feel/feelfilters/loadmesh.hpp>
#include <feel/feelsystem/system.hpp>
#include <feel/feelvf/vf.hpp>
#include <feel/options.hpp>

int main( int argc, char** argv )
{
    using namespace Feel;
    using namespace Feel::vf;

    po::options_description options( "Finite-strain torsion quickstart" );
    options.add( backend_options( "torsion" ) ).add( backend_options( "stress-projection" ) );
    options.add_options()
        ( "young-modulus", po::value<double>()->default_value( 124e6 ), "Young modulus in Pa" )
        ( "poisson-ratio", po::value<double>()->default_value( 0.33 ), "Poisson ratio" )
        ( "final-angle", po::value<double>()->default_value( 3 ), "final rotation in radians" )
        ( "angle-step", po::value<double>()->default_value( 0.1 ), "rotation increment in radians" )
        ( "order", po::value<int>()->default_value( 2 ), "displacement order" )
        ( "geometry.order", po::value<int>()->default_value( 2 ), "geometry order" )
        ( "quadrature-order", po::value<int>()->default_value( 4 ), "equilibrium and energy quadrature order (at least 4 for P2 on affine cells)" )
        ( "manufactured", po::bool_switch(), "use an exact affine deformation" )
        ( "check-tangent", po::bool_switch(), "check the tangent at the first converged state" )
        ( "no-export", po::bool_switch(), "skip field export" );

    Environment env( _argc = argc, _argv = argv, _desc = options,
                     _about = about( _name = "qs_sys_torsion", _author = "University of Strasbourg",
                                     _email = "feelpp-devel@feelpp.org" ) );

    double const young = doption( "young-modulus" );
    double const poisson = doption( "poisson-ratio" );
    double const finalAngle = doption( "final-angle" );
    double const angleStep = doption( "angle-step" );
    bool const manufactured = boption( "manufactured" );
    bool const exportFields = !boption( "no-export" );
    CHECK( young > 0 && poisson > -1 && poisson < 0.5 && finalAngle >= angleStep && angleStep > 0 );
    auto const steps = std::lround( finalAngle / angleStep );
    CHECK( std::abs( steps * angleStep - finalAngle ) < angleStep * 1e-8 );
    auto const order = RuntimeOrder::checked( ioption( "order" ) );
    auto const geometryOrder = RuntimeOrder::checked( ioption( "geometry.order" ) );
    int const quadratureOrder = ioption( "quadrature-order" );
    CHECK( order.value == geometryOrder.value ) << "Use isoparametric displacement and geometry orders";
    CHECK( quadratureOrder >= 4 * ( order.value - 1 ) );
    auto mesh = loadMesh( _mesh = new Mesh<Simplex<3, Dynamic>>( geometryOrder ),
                          _rebuild_partitions = Environment::numberOfProcessors() > 1 );
    CHECK( mesh->order() == geometryOrder.value ) << "Loaded an unexpected geometric order";
    CHECK( manufactured || ( mesh->hasAnyMarker( {"Fixed"} ) && mesh->hasAnyMarker( {"Torsion"} ) ) );

    auto Vh = Pchv<Dynamic>( mesh, order );
    auto displacement = Vh->element( "displacement" );
    displacement.zero();
    displacement.close();
    auto trialDisplacement = trial( Vh );
    auto testDisplacement = test( Vh );
    auto cells = elements( mesh );
    auto fixed = markedfaces( mesh, "Fixed" );
    auto torsion = markedfaces( mesh, "Torsion" );
    auto boundary = boundaryfaces( mesh );
    auto const identity = eye<3, 3>();
    // Scale equilibrium by the Young modulus to balance the boundary equations.
    double const lambda = poisson / ( ( 1 + poisson ) * ( 1 - 2 * poisson ) );
    double const mu = 1 / ( 2 * ( 1 + poisson ) );
    auto problem = nonlinearProblem( _space = Vh, _name = "torsion" )
        .residual( [&]( auto const& state, auto& residual )
        {
            auto F = identity + gradv( state );
            auto E = 0.5 * ( trans( F ) * F - identity );
            auto S = lambda * trace( E ) * identity + 2 * mu * E;
            residual += integrate( _range = cells, _expr = inner( F * S, grad( testDisplacement ) ),
                                    _quad = quadratureOrder );
        } )
        .jacobian( [&]( auto const& state, auto& jacobian )
        {
            auto F = identity + gradv( state );
            auto E = 0.5 * ( trans( F ) * F - identity );
            auto S = lambda * trace( E ) * identity + 2 * mu * E;
            auto H = grad( trialDisplacement );
            auto dE = sym( trans( F ) * H );
            auto dS = lambda * trace( dE ) * identity + 2 * mu * dE;
            jacobian += integrate( _range = cells,
                                   _expr = inner( H * S + F * dS, grad( testDisplacement ) ),
                                   _quad = quadratureOrder );
        } );

    auto imposedY = expr( "0.5+(y-0.5)*cos(rotation)-(z-0.5)*sin(rotation)-y:y:z:rotation" );
    auto imposedZ = expr( "0.5+(y-0.5)*sin(rotation)+(z-0.5)*cos(rotation)-z:y:z:rotation" );
    auto exact = expr<3,1>( "{rotation*x,-0.5*rotation*y,0.25*rotation*z}:x:y:z:rotation" );
    auto predictor = expr<3,1>(
        "{0,(y-0.5)*(cos(rotation*(1-x/5))-cos(previous*(1-x/5)))"
        "-(z-0.5)*(sin(rotation*(1-x/5))-sin(previous*(1-x/5))),"
        "(y-0.5)*(sin(rotation*(1-x/5))-sin(previous*(1-x/5)))"
        "+(z-0.5)*(cos(rotation*(1-x/5))-cos(previous*(1-x/5)))}:x:y:z:rotation:previous" );
    if ( manufactured )
        problem.dirichlet( _range = boundary, _element = displacement, _expr = exact );
    else
        problem.dirichlet( _range = fixed, _element = displacement, _expr = zero<3,1>() )
               .dirichlet( _range = torsion, _element = displacement.comp( ComponentType::Y ), _expr = imposedY )
               .dirichlet( _range = torsion, _element = displacement.comp( ComponentType::Z ), _expr = imposedZ );

    double const referenceVolume = integrate( _range = cells, _expr = cst( 1.0 ) ).evaluate()( 0, 0 );
    double const torsionArea = manufactured ? 1 : integrate( _range = torsion, _expr = cst( 1.0 ) ).evaluate()( 0, 0 );
    CHECK( referenceVolume > 0 && torsionArea > 0 );
    auto& postprocess = problem.postprocess();
    postprocess.addQuantity( "min_J", "1", [&]( auto const& state )
    {
        return minmax( _range = cells, _pset = _Q<6>(), _expr = det( identity + gradv( state ) ) ).min();
    } ).addQuantity( "max_J", "1", [&]( auto const& state )
    {
        return minmax( _range = cells, _pset = _Q<6>(), _expr = det( identity + gradv( state ) ) ).max();
    } ).addQuantity( "volume_change", "1", [&]( auto const& state )
    {
        return integrate( _range = cells, _expr = det( identity + gradv( state ) ),
                          _quad = quadratureOrder ).evaluate()( 0, 0 ) / referenceVolume - 1;
    } ).addQuantity( "energy", "J", [&]( auto const& state )
    {
        auto F = identity + gradv( state );
        auto E = 0.5 * ( trans( F ) * F - identity );
        return young * integrate( _range = cells,
            _expr = 0.5 * lambda * trace( E ) * trace( E ) + mu * inner( E, E ),
            _quad = quadratureOrder ).evaluate()( 0, 0 );
    } ).addQuantity( "boundary_error", "m^2", [&]( auto const& state )
    {
        if ( manufactured )
            return normL2( _range = boundary, _expr = idv( state ) - exact );
        auto dy = state.comp( ComponentType::Y );
        auto dz = state.comp( ComponentType::Z );
        return normL2( _range = fixed, _expr = idv( state ) ) +
            normL2( _range = torsion, _expr = idv( dy ) - imposedY ) +
            normL2( _range = torsion, _expr = idv( dz ) - imposedZ );
    } );
    if ( manufactured )
        postprocess.addQuantity( "manufactured_error", "m^(5/2)", [&]( auto const& state )
        {
            return normL2( _range = cells, _expr = idv( state ) - exact );
        } );
    else
        postprocess.addQuantity( "axial_motion", "m", [&]( auto const& state )
        {
            auto dx = state.comp( ComponentType::X );
            return integrate( _range = torsion, _expr = idv( dx ) ).evaluate()( 0, 0 ) / torsionArea;
        } ).addQuantity( "reaction_torque", "N m", [&]( auto const& state )
        {
            // Virtual unit rotation of the deformed loaded end. Evaluate the
            // unmodified weak residual to obtain the discrete reaction moment.
            auto dy = state.comp( ComponentType::Y );
            auto dz = state.comp( ComponentType::Z );
            auto virtualRotation = Vh->element();
            virtualRotation.zero();
            auto rotationY = virtualRotation.comp( ComponentType::Y );
            auto rotationZ = virtualRotation.comp( ComponentType::Z );
            rotationY.on( _range = torsion, _expr = -( Pz() + idv( dz ) - 0.5 ) );
            rotationZ.on( _range = torsion, _expr = Py() + idv( dy ) - 0.5 );
            virtualRotation.close();
            auto F = identity + gradv( state );
            auto E = 0.5 * ( trans( F ) * F - identity );
            auto S = lambda * trace( E ) * identity + 2 * mu * E;
            return young * integrate( _range = cells, _expr = inner( F * S, gradv( virtualRotation ) ),
                                      _quad = quadratureOrder ).evaluate()( 0, 0 );
        } );
    if ( !manufactured )
    {
        // Elasticity AMG needs the translational and rotational low-energy modes.
        problem.nearNullSpace( oneX(), oneY(), oneZ(),
                               vec( Py(), -Px(), cst( 0. ) ),
                               vec( -Pz(), cst( 0. ), Px() ),
                               vec( cst( 0. ), Pz(), -Py() ) );
    }
    auto system = problem.assemble();
    auto increment = Vh->element();
    std::ofstream metrics;
    double previousTorque = 0;
    double work = 0;
    if ( Environment::isMasterRank() )
    {
        Feel::cout << "mesh elements: " << mesh->numGlobalElements() << ", dofs: " << Vh->nDof()
                   << ", geometry order: " << mesh->order() << ", displacement order: " << Vh->order() << '\n';
        metrics.open( "torsion.csv" );
        metrics << std::setprecision( 16 );
    }

    for ( int step = 1; step <= steps; ++step )
    {
        double const angle = step * angleStep;
        problem.setParameterValues( { { "rotation", angle } } );
        imposedY.setParameterValues( { { "rotation", angle } } );
        imposedZ.setParameterValues( { { "rotation", angle } } );
        exact.setParameterValues( { { "rotation", angle } } );
        // Continue from the previous equilibrium with admissible end motion.
        if ( manufactured )
            displacement.on( _range = boundary, _expr = exact );
        else
        {
            // Distribute the rotation increment throughout the reference bar
            // before Newton instead of concentrating it in the end cells.
            predictor.setParameterValues( { { "rotation", angle }, { "previous", angle - angleStep } } );
            increment.on( _range = cells, _expr = predictor );
            increment.close();
            displacement += increment;
            auto dy = displacement.comp( ComponentType::Y );
            auto dz = displacement.comp( ComponentType::Z );
            dy.on( _range = torsion, _expr = imposedY );
            dz.on( _range = torsion, _expr = imposedZ );
        }
        displacement.close();
        auto result = system.solve( _solution = displacement, _maxit = 40, _rtolerance = 1e-10 );
        CHECK( result.converged ) << "Newton failed at angle " << angle;

        auto quantities = postprocess.evaluate( displacement );
        auto value = [&]( std::string const& name )
        {
            auto it = std::ranges::find( quantities, name, &systems::QuantityOfInterest::name );
            CHECK( it != quantities.end() );
            return it->value;
        };
        CHECK( value( "min_J" ) > 0 && value( "boundary_error" ) < 1e-7 &&
               ( !manufactured || value( "manufactured_error" ) < 1e-7 ) )
            << "Invalid deformation or prescribed motion at angle " << angle;
        if ( Environment::isMasterRank() )
        {
            if ( step == 1 )
            {
                metrics << "angle,newton_iterations,residual";
                for ( auto const& quantity : quantities )
                    metrics << ',' << quantity.name;
                if ( !manufactured )
                    metrics << ",work,relative_work_error";
                metrics << '\n';
                std::ofstream units( "torsion-quantities.csv" );
                units << "name,unit\nangle,rad\nnewton_iterations,1\nresidual,solver-scaled\n";
                for ( auto const& quantity : quantities )
                    units << quantity.name << ',' << quantity.unit << '\n';
                if ( !manufactured )
                    units << "work,J\nrelative_work_error,1\n";
            }
            metrics << angle << ',' << result.iterations << ',' << result.residual;
            for ( auto const& quantity : quantities )
                metrics << ',' << quantity.value;
            if ( !manufactured )
            {
                double const torque = value( "reaction_torque" );
                work += 0.5 * ( previousTorque + torque ) * angleStep;
                previousTorque = torque;
                double const energy = value( "energy" );
                metrics << ',' << work << ',' << std::abs( work - energy ) / std::max( std::abs( energy ), 1e-12 );
            }
            metrics << '\n';
            metrics.flush();
            Feel::cout << "angle=" << angle << " Newton iterations=" << result.iterations
                       << " min J=" << value( "min_J" ) << " volume change=" << value( "volume_change" )
                       << " energy=" << value( "energy" ) << '\n';
        }

        if ( step == 1 && boption( "check-tangent" ) )
        {
            auto backend = system.backend();
            auto state = backend->newVector( _test = Vh );
            auto direction = backend->newVector( _test = Vh );
            {
                auto stateField = Vh->element( state );
                stateField = displacement;
                stateField.close();
                auto directionField = Vh->element( direction );
                directionField.on( _range = cells, _expr = expr<3,1>( "{0.05*x+0.02*y,0.07*y,0.03*z}:x:y:z" ) );
                directionField.close();
            }
            auto tangent = backend->newVector( _test = Vh );
            system.assembleJacobian( state );
            system.jacobianPtr()->multVector( direction, tangent );
            constexpr double epsilon = 1e-6;
            auto plus = vf::cloneVectorWithValues( state );
            plus->add( epsilon, *direction );
            plus->close();
            system.assembleResidual( plus );
            auto difference = vf::cloneVectorWithValues( system.residualPtr() );
            auto minus = vf::cloneVectorWithValues( state );
            minus->add( -epsilon, *direction );
            minus->close();
            system.assembleResidual( minus );
            difference->add( -1.0, *system.residualPtr() );
            difference->scale( 0.5 / epsilon );
            difference->add( -1.0, *tangent );
            difference->close();
            double const error = difference->l2Norm() / std::max( tangent->l2Norm(), 1e-12 );
            Feel::cout << "Relative tangent error: " << error << '\n';
            CHECK( error < 1e-5 );
        }
    }

    if ( exportFields )
    {
        auto F = identity + gradv( displacement );
        auto E = 0.5 * ( trans( F ) * F - identity );
        auto S = lambda * trace( E ) * identity + 2 * mu * E;
        auto sigma = young * F * S * trans( F ) / det( F );
        auto deviator = sigma - trace( sigma ) / 3.0 * identity;
        auto equivalentStress = sqrt( 1.5 * inner( deviator, deviator ) );
        auto Qh = Pch<Dynamic>( mesh, order );
        auto stress = Qh->element( "von_mises_projected" );
        auto q = trial( Qh );
        auto r = test( Qh );
        auto projection = linearProblem( _space = Qh, _name = "stress-projection" )
            .lhs( integrate( _range = cells, _expr = q * r ) )
            .rhs( integrate( _range = cells, _expr = equivalentStress * r, _quad = 8 ) );
        CHECK( projection.solve( _solution = stress ).converged );
        auto ex = exporter( _mesh = mesh, _name = "torsion" );
        ex->step( finalAngle )->add( "displacement", displacement );
        ex->step( finalAngle )->add( "von_mises_projected", stress );
        ex->save();
    }
    return 0;
}
