/*
 * SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
 *
 * SPDX-FileCopyrightText: 2026 University of Strasbourg
 *
 * SPDX-License-Identifier: LGPL-3.0-or-later
 */
#define BOOST_TEST_MODULE geo0d_ownership
#include <feel/feelcore/testsuite.hpp>
#include <feel/feelmesh/geo0d.hpp>

using namespace Feel;
FEELPP_ENVIRONMENT_NO_OPTIONS

namespace
{
using Point = Geo0D<3>;
Point::node_type coordinates( double x )
{
    Point::node_type result( 3 );
    result( 0 ) = x;
    result( 1 ) = x + 1;
    result( 2 ) = x + 2;
    return result;
}
}

BOOST_AUTO_TEST_CASE( coordinateAndExpressionConstructorsOwnTheirStorage )
{
    auto values = coordinates( 1 );
    for ( int cycle = 0; cycle < 10000; ++cycle )
    {
        Point point( 17, values, true, true );
        Point expression( values + values );
        BOOST_REQUIRE( &point.node() != &values );
        BOOST_CHECK_EQUAL( point.id(), 17 );
        BOOST_CHECK( point.isOnBoundary() );
        BOOST_CHECK( point.isVertex() );
        for ( int component = 0; component < 3; ++component )
        {
            BOOST_CHECK_EQUAL( point( component ), values( component ) );
            BOOST_CHECK_EQUAL( expression( component ), 2 * values( component ) );
        }
    }
}

BOOST_AUTO_TEST_CASE( copiesAreIndependentAndAssignmentReplacesOwnedCoordinates )
{
    Point source( 4, coordinates( 2 ) );
    Point target( 8, coordinates( -5 ) );
    for ( int cycle = 0; cycle < 10000; ++cycle )
    {
        target = source;
        BOOST_REQUIRE( &target.node() != &source.node() );
        target( 0 ) = -1;
        BOOST_CHECK_EQUAL( source( 0 ), 2 );
    }
    Point copy( source );
    copy( 1 ) = -10;
    BOOST_CHECK_EQUAL( source( 1 ), 3 );
    Point const& self = source;
    source = self;
    BOOST_CHECK_EQUAL( source( 0 ), 2 );
}

BOOST_AUTO_TEST_CASE( viewsRemainBorrowedAndMovesDoNotDeleteExternalCoordinates )
{
    auto external = coordinates( 6 );
    Point view( 1, &external, false, false, true );
    Point copiedView( view );
    BOOST_CHECK( &view.node() == &external );
    BOOST_CHECK( &copiedView.node() == &external );
    Point owner( 2, coordinates( -1 ) );
    auto const* ownedStorage = &owner.node();
    view = std::move( owner );
    BOOST_CHECK( &view.node() == ownedStorage );
    BOOST_CHECK_EQUAL( external( 0 ), 6 );
    Point destination( 3 );
    destination = copiedView;
    BOOST_CHECK( &destination.node() == &external );
    destination( 0 ) = 9;
    BOOST_CHECK_EQUAL( external( 0 ), 9 );
    Point movedView( std::move( destination ) );
    BOOST_CHECK( &movedView.node() == &external );
}

BOOST_AUTO_TEST_CASE( assigningAnOwningPointFromItsAliasPreservesTheOwner )
{
    Point owner( 1, coordinates( 4 ) );
    auto const* storage = &owner.node();
    Point alias( 2, storage, false, false, true );
    owner = alias;
    BOOST_CHECK( &owner.node() == storage );
    BOOST_CHECK_EQUAL( owner( 2 ), 6 );
    owner = std::move( alias );
    BOOST_CHECK( &owner.node() == storage );
    BOOST_CHECK_EQUAL( owner( 0 ), 4 );
}
