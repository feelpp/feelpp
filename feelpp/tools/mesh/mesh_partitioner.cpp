// SPDX-FileContributor: Vincent Chabannes <vincent.chabannes@feelpp.org>
// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileCopyrightText: 2016-2026 Feel++ Consortium
// SPDX-License-Identifier: LGPL-2.1-or-later

#include <feel/feelcore/environment.hpp>
#include <feel/feeldiscr/mesh.hpp>
#include <mesh_partitioner.hpp>
#include <array>
#include <filesystem>
#include <fstream>

/** @file mesh_partitioner.cpp
 * @brief Runtime-order mesh preparation using METIS.
 * @code{.sh}
 * feelpp_mesh_partitioner --ifile scene.msh --dim 2 --realdim 3 --order 3 \
 *   --part 128 256 --odir prepared
 * @endcode
 * Preparation is sequential, independently of the target number of partitions.
 */
int main( int argc, char** argv )
{
    using namespace Feel;
    namespace filesystem = std::filesystem;

    // Keep command-line paths relative to the launch directory.
    auto initial = filesystem::current_path();

    // Register the mesh description, partition counts, and output options.
    po::options_description options( "Mesh partitioner" );
    options.add_options()
        ( "dim", po::value<int>()->default_value( 3 ), "Topological dimension" )
        ( "realdim", po::value<int>(), "Coordinate dimension" )
        ( "shape", po::value<std::string>()->default_value( "simplex" ), "simplex or hypercube" )
        ( "order", po::value<int>()->default_value( 1 ), "Runtime geometry order for mesh import/generation" )
        ( "part", po::value<std::vector<int>>()->multitoken(), "Target partition counts; independent of launcher size" )
        ( "json", po::value<std::string>(), "Partitioner JSON configuration" )
        ( "splitting", po::value<std::string>(), "Legacy METIS splitting JSON" )
        ( "ifile", po::value<std::string>(), "Input mesh" )
        ( "odir", po::value<std::string>(), "Output directory" )
        ( "ofile", po::value<std::string>(), "Output base filename" )
        ( "export-visualization", po::value<bool>(), "Write partition-ID visualization" );

    // Initialize Feel++ and parse the launcher options.
    Environment environment( _argc = argc, _argv = argv, _desc = options,
                             _about = about( _name = "mesh_partitioner",
                                             _author = "Feel++ Consortium",
                                             _email = "feelpp-devel@feelpp.org" ),
                             _directory = ".", _subdir = false );

    // The master resolves the configuration. Peers only need the dispatch keys.
    nl::json configuration;
    std::array<int, 3> geometry{}; // dimension, real dimension, hypercube.
    std::string failure;
    if ( Environment::isMasterRank() )
    {
        try
        {
            // Read the JSON defaults before applying explicit command-line values.
            auto const& vm = Environment::vm();
            auto base = initial;
            if ( vm.count( "json" ) )
            {
                filesystem::path filename = Environment::expand( soption( "json" ) );
                if ( filename.is_relative() )
                    filename = initial / filename;
                std::ifstream stream( filename );
                if ( !stream )
                    throw std::invalid_argument( "Cannot open partition configuration: " + filename.string() );

                configuration = nl::json::parse( stream, nullptr, true, true );
                base = filename.parent_path();
            }

            // Resolve paths from their source directory and expand $cfgdir.
            auto path = [&]( std::string value, filesystem::path const& root )
            {
                auto offset = value.find( "$cfgdir" );
                if ( offset != std::string::npos )
                    value.replace( offset, 7, base.string() );
                filesystem::path result = Environment::expand( value );
                return ( result.is_relative() ? root / result : result ).lexically_normal().string();
            };
            auto& input = configuration["input"];
            if ( vm.count( "ifile" ) )
                input["filename"] = path( soption( "ifile" ), initial );
            else if ( input.contains( "filename" ) )
                input["filename"] = path( input["filename"].get<std::string>(), base );
            else
                throw std::invalid_argument( "An input mesh is required (--ifile or input.filename)" );

            // Validate the shape, dimensions, and requested geometry order.
            auto integer = [&]( char const* option, char const* key, int fallback )
            {
                return vm.count( option ) && !vm.at( option ).defaulted()
                    ? ioption( option )
                    : input.value( key, fallback );
            };
            int dimension = integer( "dim", "dimension", 3 );
            int realDimension = integer( "realdim", "real-dimension", dimension );
            int order = integer( "order", "order", 1 );
            auto shape = !vm.at( "shape" ).defaulted()
                ? soption( "shape" )
                : input.value( "shape", std::string( "simplex" ) );
            if ( dimension < 1 || dimension > 3 || realDimension < dimension || realDimension > 3 || order < 1 ||
                 ( shape != "simplex" && shape != "hypercube" ) )
                throw std::invalid_argument( "Invalid dimension, coordinate dimension, shape or runtime order" );
            input["order"] = order;
            geometry = { dimension, realDimension, shape == "hypercube" ? 1 : 0 };

            // Set the target counts and any legacy subdomain splitting.
            auto& settings = configuration["partitioner"];
            if ( vm.count( "part" ) )
                settings["number-of-partition"] = vm.at( "part" ).as<std::vector<int>>();
            if ( !settings.contains( "number-of-partition" ) )
                throw std::invalid_argument( "Target partitions are required (--part)" );
            if ( vm.count( "splitting" ) )
                settings["splitting"] = nl::json::parse( soption( "splitting" ) );

            // Set the archive destination and optional visualization output.
            auto& output = configuration["output"];
            if ( vm.count( "odir" ) )
                output["directory"] = path( soption( "odir" ), initial );
            else if ( output.contains( "directory" ) )
                output["directory"] = path( output["directory"].get<std::string>(), base );
            else
                output["directory"] = ( initial / "partitioned" ).string();
            if ( vm.count( "ofile" ) )
                output["filename"] = soption( "ofile" );
            if ( vm.count( "export-visualization" ) )
                configuration["visualization-exporter"]["enabled"] = boption( "export-visualization" );

            std::cout << "Mesh partitioner: runtime order " << order
                      << ", target partitions " << settings["number-of-partition"] << std::endl;
        }
        catch ( std::exception const& error )
        {
            failure = error.what();
        }
    }

    // Share startup errors before any rank enters the partitioning pipeline.
    auto const& comm = Environment::worldComm().localComm();
    mpi::broadcast( comm, failure, 0 );
    if ( !failure.empty() )
    {
        if ( Environment::isMasterRank() )
            std::cerr << failure << '\n';
        return 1;
    }
    mpi::broadcast( comm, geometry.data(), int( geometry.size() ), 0 );

    // Dispatch by shape and dimensions. The order stays in the runtime configuration.
    try
    {
        auto [dimension, realDimension, hypercube] = geometry;
        auto dispatch = [&]<template<int, int, int> class Shape>()
        {
            if ( dimension == 1 && realDimension == 1 )
                partition<Shape<1, Dynamic, 1>>( configuration );
            else if ( dimension == 1 && realDimension == 2 )
                partition<Shape<1, Dynamic, 2>>( configuration );
            else if ( dimension == 1 && realDimension == 3 )
                partition<Shape<1, Dynamic, 3>>( configuration );
            else if ( dimension == 2 && realDimension == 2 )
                partition<Shape<2, Dynamic, 2>>( configuration );
            else if ( dimension == 2 && realDimension == 3 )
                partition<Shape<2, Dynamic, 3>>( configuration );
            else
                partition<Shape<3, Dynamic, 3>>( configuration );
        };

        if ( hypercube )
            dispatch.template operator()<Hypercube>();
        else
            dispatch.template operator()<Simplex>();
    }
    catch ( std::exception const& error )
    {
        if ( Environment::isMasterRank() )
            std::cerr << "Mesh partitioning failed: " << error.what() << '\n';
        return 1;
    }

    return 0;
}
