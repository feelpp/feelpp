// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileCopyrightText: 2026 University of Strasbourg
// SPDX-License-Identifier: LGPL-3.0-or-later
#ifndef FEELPP_FILTERS_DETAIL_ENSIGHTGOLDPAYLOADWRITER_HPP
#define FEELPP_FILTERS_DETAIL_ENSIGHTGOLDPAYLOADWRITER_HPP 1

#include <algorithm>
#include <cstddef>
#include <exception>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

#include <boost/mpi/communicator.hpp>
#include <feel/feelcore/iowriter.hpp>

namespace Feel::detail
{
//! \brief A rank's contiguous range within one field or geometry payload.
struct EnSightGoldRange
{
    MPI_Offset offset;     //!< Absolute byte offset in the default MPI file view.
    void const* data;      //!< Source buffer, which may be null when count is zero.
    std::size_t count;     //!< Number of entries of datatype, not the byte count.
    MPI_Datatype datatype; //!< Contiguous MPI datatype with zero lower bound.
};

//! \brief Propagate an unrecoverable I/O failure to all producers through MPI_Abort.
inline void checkEnSightGoldIo( MPI_Comm comm, int error, std::string_view operation )
{
    if ( error == MPI_SUCCESS )
        return;
    char message[MPI_MAX_ERROR_STRING];
    int length = 0;
    MPI_Error_string( error, message, &length );
    std::cerr << "EnSight Gold " << operation << ": " << std::string_view( message, length ) << std::endl;
    MPI_Abort( comm, error );
    std::terminate();
}

//! \brief Validate a contiguous range and return the datatype width in bytes.
inline int enSightGoldRangeWidth( MPI_Comm comm, EnSightGoldRange const& range )
{
    int width = 0;
    MPI_Aint lower = 0;
    MPI_Aint extent = 0;
    checkEnSightGoldIo( comm, MPI_Type_size( range.datatype, &width ), "datatype size" );
    checkEnSightGoldIo( comm, MPI_Type_get_extent( range.datatype, &lower, &extent ), "datatype extent" );
    if ( width <= 0 || lower != 0 || extent != width || range.offset < 0 ||
         range.count > std::size_t( ( std::numeric_limits<MPI_Offset>::max() - range.offset ) / width ) ||
         ( range.count && !range.data ) )
        checkEnSightGoldIo( comm, MPI_ERR_COUNT, "invalid or overflowing write range" );
    return width;
}

//! \brief Guard the 32-bit count API; offsets are independent of this limit.
inline int enSightGoldMpiCount( MPI_Comm comm, std::size_t count )
{
    if ( count > std::size_t( std::numeric_limits<int>::max() ) )
        checkEnSightGoldIo( comm, MPI_ERR_COUNT, "write count exceeds the MPI int limit" );
    return int( count );
}

//! \brief Abort on a short write reported by the MPI status.
inline void checkEnSightGoldWriteCount( MPI_Comm comm, MPI_Status const* status, MPI_Datatype datatype, int expected )
{
    int written = 0;
    checkEnSightGoldIo( comm, MPI_Get_count( status, datatype, &written ), "MPI_Get_count" );
    if ( written != expected )
        checkEnSightGoldIo( comm, MPI_ERR_IO, "short write" );
}

//! \brief Write a header or a payload range independently at its absolute byte offset.
inline void writeEnSightGoldAt( MPI_Comm comm, MPI_File file, EnSightGoldRange const& range, MPI_Status* status )
{
    enSightGoldRangeWidth( comm, range );
    int const count = enSightGoldMpiCount( comm, range.count );
    checkEnSightGoldIo( comm, MPI_File_write_at( file, range.offset, range.data, count, range.datatype, status ),
                        "MPI_File_write_at" );
    checkEnSightGoldWriteCount( comm, status, range.datatype, count );
}

/**
 * \brief Write distributed EnSight Gold payloads without changing the file layout.
 *
 * The exporter owns the file and its default MPI byte view, and supplies
 * nonoverlapping absolute byte ranges. Every producer calls write() in the
 * same order, including empty producers and ranks outside the file
 * communicator. The exporter owns metadata and the lifetime of the file.
 *
 * \par Example
 * On all file ranks, given an open file and the serializer's offset for this
 * rank, write one component. The MPI backend chooses any aggregators.
 * \code{.cpp}
 * Feel::detail::EnSightGoldCollectiveWriter writer( fileComm );
 * MPI_Status status;
 * writer.write( file, { byteOffset, localValues.data(), localValues.size(), MPI_FLOAT }, &status );
 * \endcode
 * Here \c localValues is a \c std::vector<float>, possibly empty.
 */
class EnSightGoldPayloadWriter
{
  public:
    //! \brief Borrow the communicator of all payload producers.
    explicit EnSightGoldPayloadWriter( MPI_Comm producers ) : M_producerComm( producers ) {}

    //! Destroy the transport while leaving ownership of the file with the caller.
    virtual ~EnSightGoldPayloadWriter() = default;

    /**
     * \brief Synchronously write the local contribution to this payload.
     * \param file Open MPI file using the default byte view on writers. MPI_FILE_NULL elsewhere.
     * \param range This rank's range, disjoint from those of other ranks.
     * \param status Writable MPI status for internal I/O checks, not MPI_STATUS_IGNORE.
     */
    virtual void write( MPI_File file, EnSightGoldRange const& range, MPI_Status* status ) = 0;

  protected:
    //! Borrow the communicator shared by all producers.
    MPI_Comm producerComm() const { return M_producerComm; }

  private:
    MPI_Comm M_producerComm;
};

//! \brief Write each rank's range independently at its supplied offset.
class EnSightGoldIndependentWriter final : public EnSightGoldPayloadWriter
{
  public:
    using EnSightGoldPayloadWriter::EnSightGoldPayloadWriter;

    //! \copydoc EnSightGoldPayloadWriter::write
    void write( MPI_File file, EnSightGoldRange const& range, MPI_Status* status ) override
    {
        writeEnSightGoldAt( producerComm(), file, range, status );
    }
};

//! \brief Let the MPI-IO backend aggregate disjoint rank ranges into larger writes.
//! Aggregator count and placement are backend/site tuning, not file-format settings.
class EnSightGoldCollectiveWriter final : public EnSightGoldPayloadWriter
{
  public:
    using EnSightGoldPayloadWriter::EnSightGoldPayloadWriter;

    //! \copydoc EnSightGoldPayloadWriter::write
    void write( MPI_File file, EnSightGoldRange const& range, MPI_Status* status ) override
    {
        enSightGoldRangeWidth( producerComm(), range );
        int const count = enSightGoldMpiCount( producerComm(), range.count );

        // Give empty producers a valid address for the collective call.
        char const empty = 0;
        void const* buffer = count ? range.data : &empty;
        checkEnSightGoldIo( producerComm(),
                            MPI_File_write_at_all( file, range.offset, buffer, count, range.datatype, status ),
                            "MPI_File_write_at_all" );
        if ( count )
            checkEnSightGoldWriteCount( producerComm(), status, range.datatype, count );
    }
};

//! \brief Stream to one writer per producer group with bounded storage.
class EnSightGoldAggregatedWriter final : public EnSightGoldPayloadWriter
{
  public:
    /**
     * \brief Serialize each producer group through its application-selected writer.
     * The common plan owns routing, private communicators, and receive storage.
     * \param plan Aggregated plan that must outlive this writer.
     */
    explicit EnSightGoldAggregatedWriter( io::WriterPlan& plan )
        : EnSightGoldPayloadWriter( plan.participants() ), M_plan( plan ),
          M_buffer( plan.isWriter() ? plan.bufferLimit() - plan.chunkBytes() : 0 )
    {
    }

    //! \copydoc EnSightGoldPayloadWriter::write
    void write( MPI_File file, EnSightGoldRange const& range, MPI_Status* status ) override
    {
        // Describe the producer's contribution as a byte range.
        int const width = enSightGoldRangeWidth( producerComm(), range );
        std::uint64_t const descriptor[1]{ std::uint64_t( range.offset ) };
        auto bytes = std::span<std::byte const>( static_cast<std::byte const*>( range.data ), range.count * width );

        // The writer collects adjacent bytes in a reusable buffer.
        MPI_Offset batchOffset = 0;
        std::size_t used = 0;
        auto flush = [&]()
        {
            if ( used )
            {
                writeEnSightGoldAt( producerComm(), file, { batchOffset, M_buffer.data(), used, MPI_BYTE }, status );
                used = 0;
            }
        };

        // Flush the batch at each gap or whenever the next chunk would exceed the limit.
        M_plan.stream(
            bytes, descriptor, 1,
            [&]( auto region, std::uint64_t received, auto values )
            {
                MPI_Offset const offset = MPI_Offset( region[0] + received );
                if ( used && ( offset != batchOffset + MPI_Offset( used ) || values.size() > M_buffer.size() - used ) )
                    flush();
                if ( !used )
                    batchOffset = offset;
                std::copy( values.begin(), values.end(), M_buffer.begin() + used );
                used += values.size();
            } );
        flush();
    }

  private:
    io::WriterPlan& M_plan;
    std::vector<std::byte> M_buffer;
};
} // namespace Feel::detail

#endif // FEELPP_FILTERS_DETAIL_ENSIGHTGOLDPAYLOADWRITER_HPP
