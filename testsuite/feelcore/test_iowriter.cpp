// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileCopyrightText: 2026 University of Strasbourg
// SPDX-License-Identifier: LGPL-3.0-or-later

/** @file test_iowriter.cpp
 * @brief Test policy agreement, file participation and bounded transport on MPI producers.
 */
#define BOOST_TEST_MODULE iowriter
#include <feel/feelcore/testsuite.hpp>
#include <feel/feelcore/iowriter.hpp>
#include <fstream>
#include <set>
#include <sstream>

using namespace Feel;
FEELPP_ENVIRONMENT_NO_OPTIONS

static_assert( !std::is_constructible_v<io::WriterCommunicator, boost::mpi::communicator> );
static_assert( !std::is_copy_constructible_v<io::WriterPlan> );

/** @test Invalid or divergent settings must fail on every producer before file I/O. */
BOOST_AUTO_TEST_CASE( configuration_is_validated_before_file_participation )
{
    auto const& comm = Environment::worldComm().localComm();

    // Reject invalid counts and limits locally before creating a plan.
    BOOST_CHECK_THROW( io::WriteOptions::aggregated( 0 ), std::invalid_argument );
    BOOST_CHECK_THROW( io::WriteOptions::root().withBufferLimit( 1 ), std::invalid_argument );
    BOOST_CHECK_THROW( io::WriteOptions::root().withBufferLimit( -1 ), std::invalid_argument );
    BOOST_CHECK_THROW(
        io::WriterPlan::make( comm, io::WriteOptions::aggregated( comm.size() + 1 ), fs::current_path().string() ),
        io::ConfigurationError );

    // Report rank-local parsing failures and inconsistent plans on every rank.
    BOOST_CHECK_THROW( io::resolveWriteOptions( comm,
                                                [&]() -> io::WriteOptions
                                                {
                                                    if ( comm.rank() == comm.size() - 1 )
                                                        throw std::invalid_argument(
                                                            "rank-local configuration failure" );
                                                    return io::WriteOptions::root();
                                                } ),
                       io::ConfigurationError );
    if ( comm.size() > 1 )
    {
        BOOST_CHECK_THROW(
            io::WriterPlan::make( comm, comm.rank() == 0 ? io::WriteOptions::root() : io::WriteOptions::independent(),
                                  fs::current_path().string() ),
            io::ConfigurationError );
        BOOST_CHECK_THROW(
            io::WriterPlan::make( comm, io::WriteOptions::root().withBufferLimit( comm.rank() == 0 ? 4096 : 8192 ),
                                  fs::current_path().string() ),
            io::ConfigurationError );
        auto differentPath = ( fs::current_path() / std::to_string( comm.rank() ) ).string();
        BOOST_CHECK_THROW( io::WriterPlan::make( comm, io::WriteOptions::root(), differentPath ),
                           io::ConfigurationError );
    }
}

/** @test CLI and INI settings under the same prefix produce identical typed options. */
BOOST_AUTO_TEST_CASE( shared_configuration_has_prefixed_keys_and_rejects_contradictions )
{
    // Parse the same configuration through both entry points.
    auto description = io_options( "review" );
    for ( bool configuration : { false, true } )
    {
        po::variables_map vm;
        if ( configuration )
        {
            std::istringstream input( "[review.io.write]\npolicy=aggregated\nwriters=2\nbuffer-bytes=8192\n" );
            po::store( po::parse_config_file( input, description ), vm );
        }
        else
        {
            std::vector<std::string> arguments{ "--review.io.write.policy=aggregated", "--review.io.write.writers=2",
                                                "--review.io.write.buffer-bytes=8192" };
            po::store( po::command_line_parser( arguments ).options( description ).run(), vm );
        }
        auto options = io_write_options( vm, "review" );
        BOOST_CHECK_EQUAL( std::get<io::Aggregated>( options.strategy() ).writers(), 2 );
        BOOST_CHECK_EQUAL( options.bufferLimit(), 8192 );
    }

    // Reject contradictory settings and default an absent policy to automatic.
    BOOST_CHECK_THROW( io::parseWriteOptions( "root", 2 ), io::ConfigurationError );
    BOOST_CHECK_THROW( io::parseWriteOptions( "collective", 2 ), io::ConfigurationError );
    BOOST_CHECK_THROW( io::parseWriteOptions( "aggregated", 0 ), io::ConfigurationError );
    BOOST_CHECK_THROW( io::parseWriteOptions( "aggreagted" ), io::ConfigurationError );
    po::variables_map empty;
    BOOST_CHECK( std::holds_alternative<io::Automatic>( io_write_options( empty ).strategy() ) );
}

/** @test NFS automatic selection uses one writer and explicit writers stay on one client. */
BOOST_AUTO_TEST_CASE( nfs_rejects_file_participation_across_clients )
{
#ifdef __linux__
    auto const& comm = Environment::worldComm().localComm();
    auto const directory = fs::current_path().string();

    // Detect NFS across the producer communicator, as the writer plan does.
    struct statfs info;
    int localNfs = ::statfs( directory.c_str(), &info ) == 0 && info.f_type == NFS_SUPER_MAGIC;
    int nfs = 0;
    io::detail::check( comm, MPI_Allreduce( &localNfs, &nfs, 1, MPI_INT, MPI_MAX, comm ), "test filesystem agreement" );
    if ( !nfs )
        return;

    // Automatic policy uses one writer. Explicit multi-client file ownership fails.
    auto automatic = io::WriterPlan::make( comm, io::WriteOptions::automatic(), directory );
    BOOST_CHECK_EQUAL( automatic.writerCount(), 1 );
    MPI_Comm local;
    io::detail::check( comm, MPI_Comm_split_type( comm, MPI_COMM_TYPE_SHARED, comm.rank(), MPI_INFO_NULL, &local ),
                       "test NFS client split" );
    int clientSize = 0;
    MPI_Comm_size( local, &clientSize );
    MPI_Comm_free( &local );
    MPI_Bcast( &clientSize, 1, MPI_INT, 0, comm );
    if ( clientSize == comm.size() )
        return;

    BOOST_CHECK_THROW( io::WriterPlan::make( comm, io::WriteOptions::independent(), directory ),
                       io::ConfigurationError );
    BOOST_CHECK_THROW( io::WriterPlan::make( comm, io::WriteOptions::collective(), directory ),
                       io::ConfigurationError );
    BOOST_CHECK_THROW( io::WriterPlan::make( comm, io::WriteOptions::aggregated( clientSize + 1 ), directory ),
                       io::ConfigurationError );
#endif
}

/**
 * @test Preserve sparse byte ranges across grouped writes and reads.
 * Exercise a nonzero root, empty producers and data larger than the chunk
 * limit. Verify the writer count, the receive limit and the closed file.
 */
BOOST_AUTO_TEST_CASE( bounded_writer_groups_preserve_sparse_ranges_and_empty_producers )
{
    auto const& comm = Environment::worldComm().localComm();
    MPI_Comm local;
    int localSize = 0;
    MPI_Comm_split_type( comm, MPI_COMM_TYPE_SHARED, comm.rank(), MPI_INFO_NULL, &local );
    MPI_Comm_size( local, &localSize );
    MPI_Comm_free( &local );
    int root = comm.size() - 1; // exercise a writer that is not payload-communicator rank zero
    MPI_Bcast( &localSize, 1, MPI_INT, root, comm );
    std::set<int> counts{ 1, std::min( 2, localSize ), std::min( 4, localSize ) };
    constexpr MPI_Offset stride = 131072;
    auto sizeOnRank = []( int rank ) { return rank % 3 == 2 ? 0 : 16385 + ( 257 * rank ) % 65536; };
    for ( int writers : counts )
    {
        // Only the selected writer subset opens and sizes the sparse file.
        auto path = ( fs::current_path() / std::string( "writers-" + std::to_string( writers ) + ".bin" ) ).string();
        auto plan = io::WriterPlan::forFile( comm, io::WriteOptions::aggregated( writers ).withBufferLimit( 8192 ),
                                             path, root );
        int local = plan.isWriter(), total = 0;
        io::detail::check( comm, MPI_Allreduce( &local, &total, 1, MPI_INT, MPI_SUM, comm ),
                           "count actual file participants" );
        BOOST_CHECK_EQUAL( total, writers );
        BOOST_CHECK_EQUAL( plan.writerCount(), writers );
        MPI_File file = MPI_FILE_NULL;
        if ( auto const* selected = plan.writerCommunicator() )
        {
            BOOST_CHECK_EQUAL( selected->native().size(), writers );
            io::detail::check(
                comm, io::openMPIFile( *selected, path.c_str(), MPI_MODE_CREATE | MPI_MODE_RDWR, MPI_INFO_NULL, &file ),
                "test file open" );
            io::detail::check( comm, MPI_File_set_size( file, stride * comm.size() ), "test file size" );
        }

        // Stream deterministic bytes into each producer's own region.
        std::vector<std::byte> data( sizeOnRank( comm.rank() ) );
        for ( std::size_t n = 0; n < data.size(); ++n )
            data[n] = std::byte( ( comm.rank() + n ) % 251 );
        std::uint64_t descriptor[]{ std::uint64_t( comm.rank() ) };
        std::size_t received = 0, largest = 0;
        plan.stream( data, descriptor, 1,
                     [&]( auto region, std::uint64_t offset, auto values )
                     {
                         received += values.size();
                         largest = std::max( largest, values.size() );
                         MPI_Status status;
                         io::detail::check( comm,
                                            MPI_File_write_at( file, stride * region[0] + offset, values.data(),
                                                               int( values.size() ), MPI_BYTE, &status ),
                                            "test sparse write" );
                     } );
        BOOST_CHECK_LE( largest, plan.chunkBytes() );
        if ( !plan.isWriter() )
            BOOST_CHECK_EQUAL( received, 0 );
        std::uint64_t localReceived = received, globalReceived = 0, expected = 0;
        MPI_Allreduce( &localReceived, &globalReceived, 1, MPI_UINT64_T, MPI_SUM, comm );
        for ( int rank = 0; rank < comm.size(); ++rank )
            expected += sizeOnRank( rank );
        BOOST_CHECK_EQUAL( globalReceived, expected );

        // Read the same regions back through the writer subset and close the file.
        std::vector<std::byte> restored( data.size() );
        plan.distribute( restored, descriptor, 1,
                         [&]( auto region, std::uint64_t offset, auto values )
                         {
                             MPI_Status status;
                             io::detail::check( comm,
                                                MPI_File_read_at( file, stride * region[0] + offset, values.data(),
                                                                  int( values.size() ), MPI_BYTE, &status ),
                                                "test distributed read" );
                         } );
        BOOST_CHECK( restored == data );
        plan.synchronize();
        if ( auto const* selected = plan.writerCommunicator() )
            io::detail::check( comm, io::closeMPIFile( *selected, &file ), "test close" );
        plan.synchronize();

        // Independently verify the closed file and its offsets from rank zero.
        bool valid = true;
        if ( comm.rank() == 0 )
        {
            std::ifstream input( path, std::ios::binary );
            for ( int rank = 0; rank < comm.size(); ++rank )
            {
                std::vector<unsigned char> values( sizeOnRank( rank ) );
                input.seekg( stride * rank );
                input.read( reinterpret_cast<char*>( values.data() ), values.size() );
                valid = valid && bool( input );
                for ( std::size_t n = 0; n < values.size(); ++n )
                    valid = valid && values[n] == ( rank + n ) % 251;
            }
        }
        boost::mpi::broadcast( comm, valid, 0 );
        BOOST_CHECK( valid );
    }
}
