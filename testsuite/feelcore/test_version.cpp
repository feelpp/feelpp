/*
 * SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
 *
 * SPDX-FileCopyrightText: 2026 University of Strasbourg
 *
 * SPDX-License-Identifier: LGPL-3.0-or-later
 */

#include <feel/feelcore/version.hpp>

#include <boost/core/lightweight_test.hpp>

#include <feel/feelcore/info.hpp>

using Feel::Version;

//! @test The preprocessor must reject the next micro release even with a nonzero minor.
#if !FEELPP_IS_VERSION( FEELPP_VERSION_MAJOR, FEELPP_VERSION_MINOR, FEELPP_VERSION_MICRO )
#error "The current version must satisfy its own minimum"
#endif
#if FEELPP_IS_VERSION( FEELPP_VERSION_MAJOR, FEELPP_VERSION_MINOR, FEELPP_VERSION_MICRO + 1 )
#error "The installed headers cannot satisfy a newer micro requirement"
#endif

//! @test Preserve existing library codes and keep the minor independent of the major.
constexpr Version stable{ 0, 112, 1 };
constexpr Version preview{ 0, 900, 0 };
constexpr Version firstMajor{ 1, 0, 0 };

static_assert( stable.encoded() == 57345 );
static_assert( preview.encoded() == 460800 );
static_assert( firstMajor.encoded() == 1048576 );
static_assert( preview.major() == 0 && preview.minor() == 900 && preview.micro() == 0 );
static_assert( stable < preview && preview < firstMajor );
static_assert( Version{ 0, 900, 1 } > preview );
static_assert( Version{ 0, 900, 511 } < Version{ 0, 901, 0 } );
static_assert( Version{ 0, 2047, 511 }.encoded() + 1 == firstMajor.encoded() );
static_assert( Version{ 4095, 2047, 511 }.encoded() == 0xffffffffULL );
static_assert( FEELPP_MAKE_VERSION( 0, 900, 0 ) < FEELPP_MAKE_VERSION( 1, 0, 0 ) );
static_assert( FEELPP_VERSION_LESS_THAN( 1, 0, 0 ) == ( Feel::headerVersion < firstMajor ) );
static_assert( FEELPP_VERSION_GREATER_THAN( 0, 112, 1 ) == ( Feel::headerVersion > stable ) );
static_assert( FEELPP_IS_VERSION( 0, 900, 0 ) == ( Feel::headerVersion >= preview ) );

//! @test The linked library and generated headers report the same version, including suffixes.
int main()
{
    using Feel::Info;
    Version const linked{ Info::versionMajor(), Info::versionMinor(), Info::versionMicro() };

    BOOST_TEST( linked == Feel::headerVersion );
    BOOST_TEST_EQ( linked.encoded(), Info::version() );
    BOOST_TEST_EQ( Info::version(), FEELPP_VERSION );
    BOOST_TEST( Feel::headerVersionString == Info::versionString() );

    BOOST_TEST_THROWS( Version( 4096, 0, 0 ), std::out_of_range );
    BOOST_TEST_THROWS( Version( 0, 2048, 0 ), std::out_of_range );
    BOOST_TEST_THROWS( Version( 0, 0, 512 ), std::out_of_range );
    BOOST_TEST_THROWS( Version( 0, 1ULL << 32, 0 ), std::out_of_range );
    return boost::report_errors();
}
