// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileContributor: Vincent Chabannes <vincent.chabannes@feelpp.org>
// SPDX-FileCopyrightText: 2016-2026 Feel++ Consortium
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <mesh_partitioner.hpp>
#include <feel/feelcore/environment.hpp>
#include <feel/feelfilters/loadmesh.hpp>
#include <feel/feelmesh/partitionmesh.hpp>
#include <feel/feelfilters/partitionio.hpp>
#include <feel/feeldiscr/pdh.hpp>
#include <feel/feelfilters/exporter.hpp>

namespace Feel
{

/** Execute a sequential preparation pipeline and coordinate errors with peers.
 * RuntimeOrder carries the geometry order. Shape and dimensions remain template
 * parameters. Only the master reads geometry and opens output files.
 */
template <typename ShapeType>
void partition( nl::json const& configuration )
{
    using MeshType = Mesh<ShapeType>;
    std::string failure;

    // Prepare the sequential mesh and its output archives on the master.
    if ( Environment::isMasterRank() )
    {
        try
        {
            // Validate every requested partition count before writing anything.
            auto const& input = configuration.at( "input" );
            auto const& settings = configuration.at( "partitioner" );
            std::vector<int> counts;
            auto const& parts = settings.at( "number-of-partition" );
            if ( parts.is_number_integer() )
                counts.push_back( parts.get<int>() );
            else
                counts = parts.get<std::vector<int>>();
            if ( counts.empty() )
                throw std::invalid_argument( "At least one partition count is required" );

            std::set<int> unique;
            for ( int count : counts )
                if ( count < 1 || count >= invalid_rank_type_value || !unique.insert( count ).second )
                    throw std::invalid_argument( "Partition counts must be positive, distinct and fit rank_type" );

            // Load the geometry with METIS adjacency and any faces needed by constraints.
            auto filename = input.at( "filename" ).get<std::string>();
            if ( !fs::exists( filename ) )
                throw std::invalid_argument( "Input mesh does not exist: " + filename );

            size_type updates = MESH_UPDATE_ELEMENTS_ADJACENCY | MESH_NO_UPDATE_MEASURES | MESH_GEOMAP_NOT_CACHED;
            if ( settings.contains( "aggregates" ) || settings.contains( "constraints" ) )
                updates |= MESH_UPDATE_FACES_MINIMAL;
            auto mesh = loadMesh(
                _mesh = std::make_shared<MeshType>( RuntimeOrder{ input.value( "order", 1 ) },
                                                   "", Environment::worldCommSeqPtr() ),
                _filename = filename, _savehdf5 = 0, _update = updates, _straighten = false );

            // Use one destination and base name for all target counts.
            fs::path directory = configuration.at( "output" ).at( "directory" ).get<std::string>();
            fs::create_directories( directory );
            auto stem = configuration.at( "output" ).value( "filename", fs::path( filename ).stem().string() );

            // Allocate a P0 field for cell owners only when visualization is requested.
            decltype( Pdh<0>( mesh ) ) space;
            std::optional<Pdh_element_t<MeshType, 0>> field;
            decltype( Feel::exporter( _mesh = mesh, _geo = "static" ) ) visualization;
            if ( configuration.contains( "visualization-exporter" ) &&
                 configuration["visualization-exporter"].value( "enabled", false ) )
            {
                space = Pdh<0>( mesh );
                field.emplace( space->element() );
                visualization = Feel::exporter( _mesh = mesh, _geo = "static" );

                // This exporter uses the sequential mesh on the master.
                if ( visualization->type() == "ensightgold" )
                    visualization->setWriteOptions( io::WriteOptions::root() );
            }

            // Write one native archive for each requested partition count.
            for ( int count : counts )
            {
                auto output = ( directory / fmt::format( "{}_p{}.json", stem, count ) ).string();
                if ( fs::absolute( output ) == fs::absolute( filename ) )
                    throw std::invalid_argument( "Output must not replace the input mesh" );
                PartitionIO<MeshType> archive( output );
                archive.write( partitionMesh( mesh, rank_type( count ), {}, configuration ) );

                // Copy the partition IDs into the field before resetting cell owners.
                if ( field )
                    for ( auto const& wrapper : allelements( mesh ) )
                    {
                        auto const& element = unwrap_ref( wrapper );
                        for ( auto const& dof : field->dof()->localDof( element.id() ) )
                            field->set( dof.second.index(), element.processId() );
                    }

                // Restore the sequential working mesh before the next partitioning.
                for ( auto const& wrapper : allelements( mesh ) )
                    const_cast<typename MeshType::element_type&>( unwrap_ref( wrapper ) ).setProcessId( 0 );
                mesh->setNumberOfPartitions( 1 );

                // Export one step per partition count from the sequential mesh.
                if ( visualization )
                {
                    visualization->step( count )->add( "pid", *field );
                    visualization->save();
                }
                std::cout << "Partitioned " << output << " order=" << mesh->order() << std::endl;
            }
        }
        catch ( std::exception const& error )
        {
            failure = error.what();
        }
    }

    // Deliver any master failure to every launcher rank.
    mpi::broadcast( Environment::worldComm().localComm(), failure, 0 );
    if ( !failure.empty() )
        throw std::runtime_error( failure );
}
} // namespace Feel
