// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileCopyrightText: 2026 University of Strasbourg
// SPDX-License-Identifier: LGPL-3.0-or-later
#ifndef FEELPP_FILTERS_EXPORTERIO_HPP
#define FEELPP_FILTERS_EXPORTERIO_HPP 1

#include <feel/feelcore/iowriter.hpp>

namespace Feel
{
/**
 * \brief Select how a supporting exporter writes distributed payloads.
 *
 * With EnSight Gold, \c Automatic uses a single writer on Linux NFS and
 * independent writes elsewhere. Explicit independent or collective writes
 * on Linux NFS are only accepted if all participating ranks are on one node.
 * In collective mode, aggregator count and placement are tuned through the
 * MPI-IO backend, not through this policy.
 *
 * \par Example
 * Select the same policy on every exporter rank before the first save.
 * This example uses \c --exporter.format=ensightgold.
 * \code{.cpp}
 * using namespace Feel;
 * auto output = exporter( _mesh = mesh, _name = "forward", _geo = "static" );
 * output->setIOPolicy( ExporterIOPolicy::Collective );
 * output->step( time )->add( "displacement", displacement );
 * output->save();
 * \endcode
 */
enum class ExporterIOPolicy
{
    Automatic,   //!< Detect Linux NFS; use independent writes otherwise.
    Independent, //!< Disjoint per-rank writes on a validated filesystem.
    Root,        //!< One bounded-memory streaming writer per file.
    Collective   //!< Collective MPI-IO, with backend-managed aggregation.
};

//! Compatibility adapter; new applications can configure application writers directly.
inline io::WriteOptions toWriteOptions( ExporterIOPolicy policy )
{
    switch ( policy )
    {
    case ExporterIOPolicy::Automatic: return io::WriteOptions::automatic();
    case ExporterIOPolicy::Independent: return io::WriteOptions::independent();
    case ExporterIOPolicy::Collective: return io::WriteOptions::collective();
    case ExporterIOPolicy::Root: return io::WriteOptions::root();
    }
    throw std::invalid_argument("Invalid exporter I/O policy");
}
} // namespace Feel

#endif // FEELPP_FILTERS_EXPORTERIO_HPP
