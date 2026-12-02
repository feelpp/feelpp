// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileCopyrightText: 2026 University of Strasbourg
// SPDX-License-Identifier: LGPL-3.0-or-later
#pragma once

#include <boost/mpi/communicator.hpp>
#include <boost/mpi/collectives/broadcast.hpp>
#include <boost/serialization/string.hpp>
#include <algorithm>
#include <array>
#include <cstddef>
#include <concepts>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>
#ifdef __linux__
#include <sys/vfs.h>
#include <linux/magic.h>
#endif

namespace Feel::io
{

//! Select one writer on Linux NFS and independent writes on other filesystems.
struct Automatic
{
};

//! Write disjoint payload ranges from all producer ranks.
struct Independent
{
};

//! Let the MPI-IO backend aggregate writes from the full producer communicator.
struct Collective
{
};

/** @brief Application writers, independent of MPI-IO aggregator hints. */
class Aggregated
{
  public:
    //! Number of application ranks that will own a file handle.
    int writers() const noexcept { return M_writers; }

  private:
    friend class WriteOptions;
    explicit Aggregated( int writers ) : M_writers( writers ) {}
    int M_writers;
};

/**
 * @brief Immutable writing configuration; only aggregation has a writer count.
 *
 * Application aggregation determines the ranks owning file handles. Collective
 * MPI-IO delegates payload aggregation to MPI while retaining all file ranks.
 * Select the same configuration on every participant before opening files.
 * @code{.cpp}
 * auto writing = Feel::io::WriteOptions::root(); // aggregated(1)
 * // auto writing = Feel::io::WriteOptions::aggregated(4);
 * // auto writing = Feel::io::WriteOptions::independent();
 * // auto writing = Feel::io::WriteOptions::collective();
 * writing = writing.withBufferLimit(4 * 1024 * 1024);
 * output->setWriteOptions(writing);
 * @endcode
 * @see WriterPlan, Feel::ExporterEnsightGold
 */
class WriteOptions
{
  public:
    //! Unresolved strategy supplied by the caller.
    using strategy_type = std::variant<Automatic, Independent, Collective, Aggregated>;

    //! Default to automatic placement and a 4 MiB payload buffer per writer.
    WriteOptions() = default;

    //! Detect the filesystem when the writer plan is built.
    static WriteOptions automatic() { return {}; }

    //! Explicit all-rank, disjoint writes on a qualified filesystem.
    static WriteOptions independent() { return WriteOptions( Independent{} ); }
    //! Collective MPI-IO; its internal aggregators are backend-managed.
    static WriteOptions collective() { return WriteOptions( Collective{} ); }
    //! One application writer for opening, writing and closing each file.
    static WriteOptions root() { return aggregated( 1 ); }
    /** @brief Select exactly @p writers application file participants.
     * @throws std::invalid_argument if the count is not positive.
     * Placement and communicator size are validated collectively by WriterPlan.
     */
    static WriteOptions aggregated( int writers )
    {
        if ( writers < 1 )
            throw std::invalid_argument( "I/O writer count must be positive" );
        return WriteOptions( Aggregated( writers ) );
    }
    /** @brief Return a configuration with bounded per-writer payload storage.
     * @param bytes Receive/coalescing bytes, excluding per-rank control descriptors.
     * @throws std::invalid_argument for negative, overflowing or sub-1024-byte limits.
     */
    template <std::integral Size>
        requires( !std::same_as<Size, bool> )
    [[nodiscard]] WriteOptions withBufferLimit( Size bytes ) const
    {
        if ( std::cmp_less( bytes, 1024 ) || !std::in_range<std::size_t>( bytes ) )
            throw std::invalid_argument( "I/O buffer limit must be at least 1024 bytes and fit size_t" );
        auto result = *this;
        result.M_bufferBytes = std::size_t( bytes );
        return result;
    }
    //! Borrow the requested strategy before filesystem-specific resolution.
    strategy_type const& strategy() const noexcept { return M_strategy; }

    //! Maximum payload buffer bytes per writer, excluding control descriptors.
    std::size_t bufferLimit() const noexcept { return M_bufferBytes; }

  private:
    explicit WriteOptions( strategy_type strategy ) : M_strategy( std::move( strategy ) ) {}
    strategy_type M_strategy = Automatic{};
    std::size_t M_bufferBytes = 4 * 1024 * 1024;
};

//! Invalid writing policy, destination, or rank placement.
struct ConfigurationError : std::invalid_argument
{
    using std::invalid_argument::invalid_argument;
};

/** @brief Parse shared configuration without treating MPI hints as writer counts.
 * @param policy One of automatic, root, aggregated, independent, or collective.
 * @param writers Optional application-writer count for root or aggregated.
 * @param bufferBytes Optional payload buffer bound in bytes per writer.
 * @return Typed writing options with the selected policy and limits.
 * @throws ConfigurationError for unknown policies or contradictory/count/buffer settings.
 * @code{.cpp}
 * auto writing = Feel::io::parseWriteOptions("aggregated", 4, 4*1024*1024);
 * output->setWriteOptions(writing);
 * @endcode
 * Callers agree rank-local configuration errors before starting I/O.
 */
inline WriteOptions parseWriteOptions( std::string_view policy, std::optional<int> writers = {},
                                       std::optional<std::size_t> bufferBytes = {} )
{
    WriteOptions result;
    try
    {
        // Validate writer counts against the requested strategy.
        if ( policy == "root" )
        {
            if ( writers && *writers != 1 )
                throw ConfigurationError( "root requires exactly one writer; use aggregated for multiple writers" );
            result = WriteOptions::root();
        }
        else if ( policy == "aggregated" )
            result = WriteOptions::aggregated( writers.value_or( 1 ) );
        else
        {
            if ( writers )
                throw ConfigurationError( "The writer count is only valid for root or aggregated I/O" );
            if ( policy == "automatic" )
                result = WriteOptions::automatic();
            else if ( policy == "independent" )
                result = WriteOptions::independent();
            else if ( policy == "collective" )
                result = WriteOptions::collective();
            else
                throw ConfigurationError(
                    "I/O policy must be automatic, root, aggregated, independent, or collective" );
        }

        // Apply the bound after the strategy and count are valid.
        if ( bufferBytes )
            result = result.withBufferLimit( *bufferBytes );
    }
    catch ( std::invalid_argument const& error )
    {
        throw ConfigurationError( error.what() );
    }
    return result;
}

namespace detail
{
inline void check( MPI_Comm comm, int error, std::string const& operation )
{
    if ( error == MPI_SUCCESS )
        return;
    char text[MPI_MAX_ERROR_STRING];
    int length = 0;
    MPI_Error_string( error, text, &length );
    std::cerr << "I/O " << operation << ": " << std::string_view( text, length ) << std::endl;
    MPI_Abort( comm, error );
    std::terminate();
}
inline std::string agreeError( boost::mpi::communicator const& comm, std::string message )
{
    int first = message.empty() ? comm.size() : comm.rank(), source = 0;
    check( comm, MPI_Allreduce( &first, &source, 1, MPI_INT, MPI_MIN, comm ), "configuration error agreement" );
    if ( source == comm.size() )
        return {};
    boost::mpi::broadcast( comm, message, source );
    return message;
}
} // namespace detail

/** @brief Resolve configuration and agree failures before entering a file operation.
 * Every producer calls this function, even when some use explicit C++ options
 * and others consult configuration. Rank-local parser errors become the same
 * ConfigurationError on all participants.
 * @param comm Producer communicator on which failures are agreed.
 * @param provider Local callable returning WriteOptions.
 * @return The local options. WriterPlan checks agreement on their values.
 * @throws ConfigurationError On all producers if any provider fails.
 * @code{.cpp}
 * auto writing = io::resolveWriteOptions(comm, [&] {
 *     return io_write_options(Environment::vm(), "exporter");
 * });
 * @endcode
 */
template <typename Provider>
    requires std::invocable<Provider>
[[nodiscard]] WriteOptions resolveWriteOptions( boost::mpi::communicator const& comm, Provider&& provider )
{
    // Collect local errors before any rank enters file participation.
    WriteOptions result;
    std::string error;
    try
    {
        result = std::forward<Provider>( provider )();
    }
    catch ( std::exception const& exception )
    {
        error = exception.what();
    }
    catch ( ... )
    {
        error = "Unknown I/O configuration error";
    }
    if ( auto agreed = detail::agreeError( comm, std::move( error ) ); !agreed.empty() )
        throw ConfigurationError( agreed );
    return result;
}

/** @brief Capability issued only to ranks selected by WriterPlan.
 * Backend file constructors require this token, preventing an accidental world
 * communicator from increasing file participation in aggregated mode.
 */
class WriterCommunicator
{
  public:
    //! Transfer ownership of the file communicator.
    WriterCommunicator( WriterCommunicator&& ) = default;
    //! Replace this file communicator with another capability.
    WriterCommunicator& operator=( WriterCommunicator&& ) = default;
    //! A file capability cannot be copied.
    WriterCommunicator( WriterCommunicator const& ) = delete;

    //! Borrow the communicator containing only ranks that own file handles.
    boost::mpi::communicator const& native() const noexcept { return M_comm; }

  private:
    friend class WriterPlan;
    explicit WriterCommunicator( boost::mpi::communicator comm ) : M_comm( std::move( comm ) ) {}
    boost::mpi::communicator M_comm;
};

/**
 * @brief Collective participation plan and bounded producer-to-writer transport.
 *
 * Aggregated(K) gives file access to exactly K ranks. On NFS those writers
 * must share one client; automatic selects one writer. Other filesystems keep
 * the historical independent default. No MPI hint changes this participation.
 * The plan is reused across files; only explicit operations are collective.
 * @code{.cpp}
 * auto plan = Feel::io::WriterPlan::make(comm, writing, outputDirectory);
 * auto writers = plan.writerRanks();
 * if (auto const* capability = plan.writerCommunicator()) {
 *     auto const& fileComm = capability->native(); // backend operations only
 * }
 * @endcode
 */
class WriterPlan
{
  public:
    //! Resolved transport mode, after applying filesystem and placement rules.
    enum class Mode
    {
        Independent,
        Collective,
        Aggregated
    };

    //! Transfer ownership of the communicators and buffers.
    WriterPlan( WriterPlan&& ) = default;
    //! Replace the current plan with another one.
    WriterPlan& operator=( WriterPlan&& ) = default;
    //! The plan owns MPI and buffer state and cannot be copied.
    WriterPlan( WriterPlan const& ) = delete;

    /** @brief Resolve collectively before any output file is created.
     * @param comm Non-null producer communicator; all its ranks participate.
     * @param options Identical writing options on every rank.
     * @param destination Existing directory used to resolve the filesystem.
     * For a file target use forFile(), which avoids probing the not-yet-created
     * file on every client and caching a negative NFS lookup before creation.
     * @param root Producer rank owning root metadata and leading aggregation.
     * @throws ConfigurationError On every rank for inconsistent options/paths,
     * invalid counts, unsupported NFS placement, or buffer allocation failure.
     */
    [[nodiscard]] static WriterPlan make( boost::mpi::communicator const& comm, WriteOptions const& options,
                                          std::string const& destination, int root = 0 )
    {
        return makeImpl( comm, options, destination, false, root );
    }

    /** @brief Validate a filename while probing only its existing parent directory.
     * Agreement covers the complete filename. Non-writers never look up the
     * target file, so an early existence check cannot poison their NFS cache.
     * @param comm Producer communicator whose ranks participate in planning.
     * @param options Identical writing options on every producer.
     * @param destination File path whose parent is used to identify the filesystem.
     * @param root Producer rank that owns metadata and leads aggregation.
     * @throws ConfigurationError For the same conditions as make().
     */
    [[nodiscard]] static WriterPlan forFile( boost::mpi::communicator const& comm, WriteOptions const& options,
                                             std::string const& destination, int root = 0 )
    {
        return makeImpl( comm, options, destination, true, root );
    }

  private:
    static WriterPlan makeImpl( boost::mpi::communicator const& comm, WriteOptions const& options,
                                std::string const& destination, bool file, int root )
    {
        // Agree the requested policy and limits before making any file communicators.
        int requestedWriters = 0;
        if ( auto const* selected = std::get_if<Aggregated>( &options.strategy() ) )
            requestedWriters = selected->writers();
        std::uint64_t requested[5]{ options.strategy().index(), std::uint64_t( requestedWriters ),
                                    options.bufferLimit(), std::uint64_t( root ), std::uint64_t( file ) };
        std::uint64_t minimum[5], maximum[5];
        detail::check( comm, MPI_Allreduce( requested, minimum, 5, MPI_UINT64_T, MPI_MIN, comm ),
                       "minimum write options" );
        detail::check( comm, MPI_Allreduce( requested, maximum, 5, MPI_UINT64_T, MPI_MAX, comm ),
                       "maximum write options" );
        if ( !std::equal( std::begin( minimum ), std::end( minimum ), std::begin( maximum ) ) )
            throw ConfigurationError( "I/O options must agree on every participating rank" );
        if ( requestedWriters > comm.size() )
            throw ConfigurationError( "I/O writer count exceeds the participating rank count" );
        if ( root < 0 || root >= comm.size() )
            throw ConfigurationError( "I/O root is outside the participating communicator" );

        // Agree the complete destination even when only its directory will be probed.
        std::string path, error;
        try
        {
            path = std::filesystem::absolute( destination ).lexically_normal().string();
        }
        catch ( std::exception const& exception )
        {
            error = exception.what();
        }
        if ( auto agreed = detail::agreeError( comm, std::move( error ) ); !agreed.empty() )
            throw ConfigurationError( agreed );
        auto reference = path;
        boost::mpi::broadcast( comm, reference, root );
        if ( auto agreed =
                 detail::agreeError( comm, path == reference ? "" : "I/O destinations differ across participants" );
             !agreed.empty() )
            throw ConfigurationError( agreed );

        // A single explicit writer needs no filesystem placement check.
        bool nfs = false;
        if ( requestedWriters != 1 )
        {
            error.clear();
#ifdef __linux__
            struct statfs info;
            auto probePath =
                file ? std::filesystem::path( destination ).parent_path() : std::filesystem::path( destination );
            if ( probePath.empty() )
                probePath = ".";
            if ( ::statfs( probePath.c_str(), &info ) != 0 )
                error = "Cannot identify I/O destination filesystem: " + probePath.string();
            else
                nfs = info.f_type == NFS_SUPER_MAGIC;
#endif
            if ( auto agreed = detail::agreeError( comm, std::move( error ) ); !agreed.empty() )
                throw ConfigurationError( std::move( agreed ) );
            int local = nfs, any = 0;
            detail::check( comm, MPI_Allreduce( &local, &any, 1, MPI_INT, MPI_MAX, comm ),
                           "destination filesystem agreement" );
            nfs = any;
        }

        // Resolve automatic selection and place the writer ranks.
        Mode mode = std::holds_alternative<Collective>( options.strategy() ) ? Mode::Collective : Mode::Independent;
        if ( requestedWriters || ( std::holds_alternative<Automatic>( options.strategy() ) && nfs ) )
        {
            mode = Mode::Aggregated;
            if ( !requestedWriters )
                requestedWriters = 1;
        }
        int count = mode == Mode::Aggregated ? requestedWriters : comm.size();
        std::vector<int> writers;
        if ( nfs && count > 1 )
        {
            // Constrain the file writers to the root rank's filesystem client.
            MPI_Comm localComm;
            detail::check( comm,
                           MPI_Comm_split_type( comm, MPI_COMM_TYPE_SHARED, comm.rank(), MPI_INFO_NULL, &localComm ),
                           "identify NFS clients" );
            int rank = comm.rank(), leader;
            detail::check( comm, MPI_Allreduce( &rank, &leader, 1, MPI_INT, MPI_MIN, localComm ), "NFS client leader" );
            detail::check( comm, MPI_Comm_free( &localComm ), "release client communicator" );
            std::vector<int> leaders( comm.size() );
            detail::check( comm, MPI_Allgather( &leader, 1, MPI_INT, leaders.data(), 1, MPI_INT, comm ),
                           "NFS client directory" );
            writers.push_back( root );
            for ( int p = 0; p < comm.size(); ++p )
                if ( p != root && leaders[p] == leaders[root] )
                    writers.push_back( p );
            if ( count > int( writers.size() ) )
                throw ConfigurationError(
                    "Multiple NFS writers must share one filesystem client; select root or fewer writers" );
            writers.resize( count );
        }
        else
            for ( int p = 0; p < count; ++p )
                writers.push_back( mode == Mode::Aggregated
                                       ? ( root + int( std::int64_t( p ) * comm.size() / count ) ) % comm.size()
                                       : p );

        // Only file owners receive a file capability. Aggregation retains a producer group.
        WriterPlan plan( comm, mode, std::move( writers ), options.bufferLimit() );
        auto found = std::find( plan.M_writers.begin(), plan.M_writers.end(), comm.rank() );
        bool owns = found != plan.M_writers.end();
        auto fileComm = comm.split( owns ? 0 : MPI_UNDEFINED, comm.rank() );
        if ( owns )
            plan.M_fileComm.emplace( WriterCommunicator( std::move( fileComm ) ) );
        if ( mode == Mode::Aggregated )
        {
            // Assign consecutive producers to each group and keep every writer with its group.
            int group =
                owns ? int( found - plan.M_writers.begin() ) : int( std::int64_t( comm.rank() ) * count / comm.size() );
            plan.M_payloadComm.emplace( comm.split( group, comm.rank() ) );
            auto const& payload = *plan.M_payloadComm;
            int localRoot = owns ? payload.rank() : -1;
            detail::check( comm, MPI_Allreduce( &localRoot, &plan.M_groupRoot, 1, MPI_INT, MPI_MAX, payload ),
                           "payload group writer" );

            // Allocate receive and descriptor buffers only on the writer of each group.
            std::string error;
            try
            {
                if ( owns )
                {
                    plan.M_receive.resize( plan.chunkBytes() );
                    plan.M_headers.resize( 4 * payload.size() );
                    plan.M_descriptors.resize( S_maxMetadata * payload.size() );
                }
            }
            catch ( std::exception const& exception )
            {
                error = exception.what();
            }
            if ( auto agreed = detail::agreeError( comm, std::move( error ) ); !agreed.empty() )
                throw ConfigurationError( "Cannot allocate bounded I/O buffers: " + agreed );
        }
        return plan;
    }

  public:
    //! Return the resolved transport mode.
    Mode mode() const noexcept { return M_mode; }

    //! Return whether this producer belongs to the file communicator.
    bool isWriter() const noexcept { return M_fileComm.has_value(); }

    //! Return the number of ranks that open and close each file.
    int writerCount() const noexcept { return M_writers.size(); }

    //! Borrow the selected writer ranks as indices in participants().
    std::span<int const> writerRanks() const noexcept { return M_writers; }

    //! Return the configured payload storage limit per writer in bytes.
    std::size_t bufferLimit() const noexcept { return M_bufferLimit; }

    //! Return the maximum chunk size after applying the buffer and MPI count bounds.
    std::size_t chunkBytes() const noexcept
    {
        return std::min( M_bufferLimit / 4, std::size_t( std::numeric_limits<int>::max() ) );
    }

    //! Return the file capability on a writer, or nullptr on a producer without file access.
    WriterCommunicator const* writerCommunicator() const noexcept { return M_fileComm ? &*M_fileComm : nullptr; }

    //! Borrow the communicator containing every producer, including all writers.
    boost::mpi::communicator const& participants() const noexcept { return M_participants; }

    //! Explicit producer fence around subset file closing; no file API is invoked.
    void synchronize() const
    {
        detail::check( M_participants, MPI_Barrier( M_participants ), "finish distributed file operation" );
    }

    /** @brief All producers call in the same order, including empty contributors.
     * The sink executes only on writers. Descriptor sizes agree within a call;
     * alignment controls chunk boundaries without materializing a complete rank.
     * Once streaming begins, unrecoverable producer/sink errors abort all peers.
     * @param data Borrowed local bytes, possibly empty; valid until this call returns.
     * @param descriptor Format-owned region metadata; its size agrees across the group.
     * @param alignment Every chunk contains a multiple of this many bytes.
     * @param sink Writer-only callback `(descriptor, byteOffset, chunk)`; views expire on return.
     * @param period Optional rectangular-tile boundary that chunks must not cross.
     */
    template <typename Sink>
    void stream( std::span<std::byte const> data, std::span<std::uint64_t const> descriptor, std::size_t alignment,
                 Sink&& sink, std::size_t period = 0 )
    {
        transfer<true>( data, descriptor, alignment, std::forward<Sink>( sink ), period );
    }

    /** @brief Fill producer buffers through the same bounded transport used by stream().
     * The writer-only source fills `(descriptor, byteOffset, writableChunk)`.
     * Every producer participates, including empty selections. This supports
     * reading through an aggregated read/write file without opening it elsewhere.
     * @param data Borrowed destination bytes on this producer, possibly empty.
     * @param descriptor Format-owned region metadata of the same size within each group.
     * @param alignment Every chunk contains a multiple of this many bytes.
     * @param source Writer callback filling the chunk at the given region and offset.
     * @param period Optional rectangular-tile boundary that chunks must not cross.
     */
    template <typename Source>
    void distribute( std::span<std::byte> data, std::span<std::uint64_t const> descriptor, std::size_t alignment,
                     Source&& source, std::size_t period = 0 )
    {
        transfer<false>( data, descriptor, alignment, std::forward<Source>( source ), period );
    }

  private:
    template <bool Writing, typename Buffer, typename Operation>
    void transfer( Buffer data, std::span<std::uint64_t const> descriptor, std::size_t alignment, Operation&& operation,
                   std::size_t period )
    {
        // Validate local alignment and bounds before exchanging descriptors.
        auto check = [&]( int error, std::string const& operation )
        { detail::check( M_participants, error, operation ); };
        if ( M_mode != Mode::Aggregated || descriptor.size() > S_maxMetadata || !alignment ||
             alignment > chunkBytes() || data.size() % alignment ||
             ( period && ( period % alignment || data.size() % period ) ) )
            check( MPI_ERR_COUNT, "invalid stream block" );

        // Send the chunk layout and region metadata to the group writer.
        auto const& comm = *M_payloadComm;
        std::uint64_t header[4]{ data.size(), descriptor.size(), alignment, period };
        check( MPI_Gather( header, 4, MPI_UINT64_T, M_headers.data(), 4, MPI_UINT64_T, M_groupRoot, comm ),
               "gather stream descriptors" );
        if ( isWriter() )
            for ( int peer = 0; peer < comm.size(); ++peer )
                if ( M_headers[4 * peer + 1] != descriptor.size() )
                    check( MPI_ERR_COUNT, "inconsistent stream descriptor sizes" );
        std::uint64_t empty = 0;
        check( MPI_Gather( descriptor.empty() ? &empty : descriptor.data(), int( descriptor.size() ), MPI_UINT64_T,
                           M_descriptors.data(), int( descriptor.size() ), MPI_UINT64_T, M_groupRoot, comm ),
               "gather stream regions" );

        // Non-writers transfer their data a chunk at a time through the group communicator.
        if ( !isWriter() )
        {
            auto const chunk = chunkBytes() / alignment * alignment;
            for ( std::size_t offset = 0; offset < data.size(); )
            {
                std::size_t bytes = std::min( chunk, data.size() - offset );
                if ( period )
                    bytes = std::min( bytes, period - offset % period );
                if constexpr ( Writing )
                    check( MPI_Send( data.data() + offset, int( bytes ), MPI_BYTE, M_groupRoot, 0, comm ),
                           "send stream chunk" );
                else
                    receive( data.data() + offset, int( bytes ), M_groupRoot );
                offset += bytes;
            }
            return;
        }

        // The writer visits each producer and keeps only one receive chunk in memory.
        try
        {
            for ( int peer = 0; peer < comm.size(); ++peer )
            {
                auto region = std::span<std::uint64_t const>( M_descriptors )
                                  .subspan( peer * descriptor.size(), descriptor.size() );
                auto const chunk = chunkBytes() / M_headers[4 * peer + 2] * M_headers[4 * peer + 2];
                auto const boundary = M_headers[4 * peer + 3];
                for ( std::uint64_t offset = 0; offset < M_headers[4 * peer]; )
                {
                    auto amount = std::min<std::uint64_t>( chunk, M_headers[4 * peer] - offset );
                    if ( boundary )
                        amount = std::min( amount, boundary - offset % boundary );
                    int bytes = int( amount );
                    using Byte = std::conditional_t<Writing, std::byte const, std::byte>;
                    std::span<Byte> values = peer == M_groupRoot ? std::span<Byte>( data.subspan( offset, bytes ) )
                                                                 : std::span<Byte>( M_receive ).first( bytes );
                    if constexpr ( Writing )
                    {
                        if ( peer != M_groupRoot )
                            receive( M_receive.data(), bytes, peer );
                    }
                    operation( region, offset, values );
                    if constexpr ( !Writing )
                        if ( peer != M_groupRoot )
                            check( MPI_Send( values.data(), bytes, MPI_BYTE, peer, 0, comm ),
                                   "distribute stream chunk" );
                    offset += bytes;
                }
            }
        }
        catch ( std::exception const& exception )
        {
            std::cerr << "I/O stream operation: " << exception.what() << std::endl;
            check( MPI_ERR_IO, "stream operation failure" );
        }
        catch ( ... )
        {
            check( MPI_ERR_IO, "stream operation failure" );
        }
    }

    void receive( std::byte* data, int bytes, int source )
    {
        MPI_Status status;
        int received = 0;
        detail::check( M_participants, MPI_Recv( data, bytes, MPI_BYTE, source, 0, *M_payloadComm, &status ),
                       "receive stream chunk" );
        detail::check( M_participants, MPI_Get_count( &status, MPI_BYTE, &received ), "stream chunk size" );
        if ( received != bytes )
            detail::check( M_participants, MPI_ERR_IO, "short stream chunk" );
    }

    WriterPlan( boost::mpi::communicator comm, Mode mode, std::vector<int> writers, std::size_t limit )
        : M_participants( std::move( comm ) ), M_mode( mode ), M_writers( std::move( writers ) ), M_bufferLimit( limit )
    {
    }
    static constexpr std::size_t S_maxMetadata = 128;
    boost::mpi::communicator M_participants;
    Mode M_mode;
    std::vector<int> M_writers;
    std::size_t M_bufferLimit;
    std::optional<WriterCommunicator> M_fileComm;
    std::optional<boost::mpi::communicator> M_payloadComm;
    int M_groupRoot = 0;
    std::vector<std::byte> M_receive;
    std::vector<std::uint64_t> M_headers, M_descriptors;
};

/**
 * @brief Open an MPI file collectively on the ranks selected by the writer plan.
 * @param writers File capability borrowed from WriterPlan::writerCommunicator().
 * @param path Same filename on every writer.
 * @param mode MPI file access flags.
 * @param info MPI-IO backend hints.
 * @param file Storage for the opened MPI file handle.
 * @return The MPI_File_open error code. Check it before proceeding with I/O.
 */
inline int openMPIFile( WriterCommunicator const& writers, char const* path, int mode, MPI_Info info, MPI_File* file )
{
    return MPI_File_open( writers.native(), path, mode, info, file );
}
/**
 * @brief Close an MPI file collectively on the writers that opened it.
 * @param file Handle obtained with openMPIFile() and the same writer capability.
 * @return The MPI_File_close error code.
 */
inline int closeMPIFile( WriterCommunicator const&, MPI_File* file )
{
    return MPI_File_close( file );
}

} // namespace Feel::io
