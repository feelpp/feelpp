/*
 * SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
 * SPDX-FileContributor: Vincent Chabannes <vincent.chabannes@feelpp.org>
 *
 * SPDX-FileCopyrightText: 2005-2006 EPFL
 * SPDX-FileCopyrightText: 2008-2012 Université Joseph Fourier (Grenoble I)
 * SPDX-FileCopyrightText: 2012-2026 University of Strasbourg
 *
 * SPDX-License-Identifier: LGPL-3.0-or-later
 */
/**
   \file info.cpp
   \author Christophe Prud'homme <christophe.prudhomme@feelpp.org>
   \date 2005-02-19
 */
#include <sstream>

#include <fmt/core.h>
#include <iostream>
#include <feel/feelconfig.h>
#include <feel/feelinfo.h>
#include <feel/feelcore/info.hpp>

#undef linux
#undef gnu
#undef x86_64

#define stringize2(x) #x
#define stringize(x) stringize2(x)

namespace Feel
{

char const*
Info::buildId()
{
    return stringize(FEELPP_BUILDID);
}

char const*
Info::revision()
{
    return stringize(FEELPP_REVISION);
}

unsigned long long
Info::version()
{
    return FEELPP_VERSION;
}

unsigned int
Info::versionMajor()
{
    return FEELPP_VERSION_MAJOR;
}

unsigned int
Info::versionMinor()
{
    return FEELPP_VERSION_MINOR;
}

unsigned int
Info::versionMicro()
{
    return FEELPP_VERSION_MICRO;
}

char const*
Info::versionString()
{
    return stringize( FEELPP_VERSION_STRING );
}

fs::path
Info::prefix()
{
    return fs::path{stringize( FEELPP_PREFIX )};
}

fs::path
Info::libdir()
{
    return prefix() / fs::path{stringize( FEELPP_LIBDIR )};
}

fs::path
Info::relativeLibdir()
{
    return fs::relative( libdir(), prefix() );
}
fs::path
Info::plugindir()
{
    return prefix() / fs::path{stringize( FEELPP_LIBDIR )};
}

fs::path
Info::relativePlugindir()
{
    return fs::relative( plugindir(), prefix() );
}

fs::path
Info::casesdir()
{
    return prefix() / stringize( FEELPP_CASESDIR );
}

fs::path
Info::relativeCasesdir()
{
    return fs::relative( casesdir(), prefix() );
}

fs::path
Info::datadir()
{
    // Prefer build data directory if it exists (for testing without install)
    fs::path buildDataDir = fs::path{ stringize( FEELPP_BUILD_DIR ) } / "share/feelpp/data";
    if ( fs::exists( buildDataDir ) )
        return buildDataDir;
    return fs::path{ stringize( FEELPP_DATADIR ) };
}

fs::path
Info::relativeDatadir()
{
    return fs::relative( datadir(), prefix() );

}
} // Feel
