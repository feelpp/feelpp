// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileContributor: Alexandre Ancel <alexandre.ancel@cemosis.fr>
// SPDX-FileContributor: Vincent Chabannes <vincent.chabannes@feelpp.org>
// SPDX-FileCopyrightText: 2008-2012 Universite Joseph Fourier (Grenoble I)
// SPDX-FileCopyrightText: 2012-2026 University of Strasbourg
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FEELPP_FILTERS_EXPORTERENSIGHTGOLD_HPP
#define FEELPP_FILTERS_EXPORTERENSIGHTGOLD_HPP 1

#include <algorithm>
#include <fstream>
#include <iostream>
#include <memory>
#include <optional>
#include <string_view>

#include <feel/feelfilters/detail/ensightgoldpayloadwriter.hpp>
#include <feel/feelfilters/detail/fileindex.hpp>
#include <feel/feelfilters/detail/meshcontiguousnumberingmapping.hpp>
#include <feel/feelmesh/filters.hpp>

namespace Feel
{

//! \class ExporterEnsightGold
//! \brief exporter to EnsightGold format
//!
//! \ingroup Exporter
//! @author Christophe Prud'homme
//! @author Alexandre Ancel
template <typename MeshType, int N> class ExporterEnsightGold : public Exporter<MeshType, N>
{
    typedef Exporter<MeshType, N> super;

  public:
    //! @name Typedefs
    //@{

    typedef MeshType mesh_type;
    typedef std::shared_ptr<mesh_type> mesh_ptrtype;
    using index_type = typename mesh_type::index_type;
    typedef typename super::timeset_type timeset_type;
    typedef typename super::timeset_ptrtype timeset_ptrtype;
    typedef typename super::timeset_iterator timeset_iterator;
    typedef typename super::timeset_const_iterator timeset_const_iterator;
    //! \return False for packed/merged files, whose static-variable combination
    //! is not supported correctly by the verified ParaView legacy reader.
    bool supportsNativeStaticFields() const override { return !M_mergeTimeSteps; }

    //! Per-rank wall times from the most recent save. Reductions belong to the caller.
    struct SavePhases
    {
        double geometry = 0.; //!< Geometry preparation and payload time in seconds.
        double fields = 0.;   //!< Field payload time in seconds.
        double metadata = 0.; //!< Case and server-of-servers descriptor time in seconds.
    };

    //! Borrow the timings on this rank after the latest save.
    SavePhases const& lastSavePhases() const noexcept { return M_lastSavePhases; }

    /** @brief Set a compatibility policy on every producer before the first save.
     * @throws std::logic_error If the exporter has already resolved its writer plan.
     */
    void setIOPolicy( ExporterIOPolicy policy ) override
    {
        if ( M_payloadWriter )
            throw std::logic_error( "EnSight I/O policy is frozen after the first save" );
        M_ioPolicy = policy;
        M_explicitIOPolicy = true;
        M_explicitWriteOptions = false;
    }

    /**
     * @brief Select the MPI file participants and bounded payload transport.
     * Call on every exporter rank before the first save. Automatic uses one
     * application writer on Linux NFS. An explicit multi-writer NFS plan
     * places the writers on one filesystem client.
     * @param options Identical writing options on all producers.
     * @throws std::logic_error If the exporter has already resolved its writer plan.
     * @code{.cpp}
     * auto output = exporter( _mesh = mesh, _name = "temperature", _geo = "static" );
     * output->setWriteOptions( io::WriteOptions::root() );
     * output->step( time )->add( "temperature", field );
     * output->save();
     * @endcode
     */
    void setWriteOptions( io::WriteOptions const& options ) override
    {
        if ( M_payloadWriter )
            throw std::logic_error( "EnSight write options are frozen after the first save" );
        M_writeOptions = options;
        M_explicitWriteOptions = true;
    }

  protected:
    using mesh_contiguous_numbering_mapping_type =
        Feel::detail::MeshContiguousNumberingMapping<mesh_type, float>;
    using mesh_contiguous_numbering_mapping_ptrtype =
        std::shared_ptr<mesh_contiguous_numbering_mapping_type>;
    using step_ptrtype = typename super::step_ptrtype;
    using steps_write_on_disk_type = typename super::steps_write_on_disk_type;

  public:
    //@}

    //! @name Constructors, destructor
    //@{
    //! The elements that are supported by the EnSight6 format are:
    //!
    //! \htmlonly
    //! <pre>
    //! 1                 1------------------2        1----------2--------3
    //! point                   two node bar                three node bar
    //!
    //!
    //! 7
    //! 4-------------3          4-------------3
    //! 3                 |             |          |             |
    //! 3                        /\                |             |          |             |
    //! /\                      /  \               |             |        8 |             | 6
    //! /  \               6    /    \  5           |             |          |             |
    //! /    \                  /      \             |             |          |             |
    //! /      \                /        \            |             |          |             |
    //! /        \              /          \           |             |          |      5      |
    //! /          \            /    4       \          1-------------2          1-------------2
    //! 1------------2           1------------2
    //! three node triangle       six node triangle       four node quadrangle     eight node
    //! quadrangle
    //!
    //!
    //! /\
//! / |\
//! /  |4\
//! /   |  \
//! /    |   \
//! /     |    \
//! 1------|-----\
//! \     |    3/
    //! \    |    /
    //! \  2|   /
    //! \  |  /
    //! \ | /
    //! \\2/
    //!
    //! four node tetrahedron
    //! </pre>
    //! \endhtmlonly
    explicit ExporterEnsightGold( worldcomm_ptr_t const &worldComm = Environment::worldCommPtr() );

    ExporterEnsightGold( std::string const &__p = "default", int freq = 1,
                         worldcomm_ptr_t const &worldComm = Environment::worldCommPtr() );

    explicit ExporterEnsightGold( std::string const &exp_prefix,
                                  worldcomm_ptr_t const &worldComm = Environment::worldCommPtr() );

    //! \brief Copy configuration but start with fresh I/O and numbering caches.
    ExporterEnsightGold( ExporterEnsightGold const &ex ) : super( ex )
    {
        init();
        M_ioPolicy = ex.M_ioPolicy;
        M_writeOptions = ex.M_writeOptions;
        M_explicitIOPolicy = ex.M_explicitIOPolicy;
        M_explicitWriteOptions = ex.M_explicitWriteOptions;
    }

    ~ExporterEnsightGold() override;

    //@}

    //! @name Operator overloads
    //@{

    //@}

    //! @name Accessors
    //@{

    //! \return the ensight element type
    std::string const &elementType() const { return M_element_type; }

    //@}

    //! @name  Mutators
    //@{

    //@}

    //! @name  Methods
    //@{

    void visit( mesh_type *mesh ) override;

    //@}

  protected:
    //! save the timeset
    void save( steps_write_on_disk_type const &stepsToWriteOnDisk ) const override;

  private:
    //! Resolve file participation once per destination before opening any payload.
    void resolveIOPolicy() const
    {
        if ( M_payloadWriter && M_resolvedIOPath == this->path() )
            return;

        auto const& comm = this->worldComm().comm();

        // Explicit typed options take precedence over the compatibility setter and CLI.
        auto options = io::resolveWriteOptions( comm, [&] {
            if ( M_explicitWriteOptions )
                return M_writeOptions;
            if ( M_explicitIOPolicy )
                return toWriteOptions( M_ioPolicy );
            return io_write_options( Environment::vm(), prefixvm( this->optionsPrefix(), "exporter" ) );
        } );
        auto plan = io::WriterPlan::make( comm, options, this->path(), this->worldComm().masterRank() );

        // Release the old transport before replacing the plan it references.
        M_payloadWriter.reset();
        M_writerPlan.emplace( std::move( plan ) );

        // Select a transport for the producer ranks and agree any allocation failure.
        std::string error;
        try
        {
            switch ( M_writerPlan->mode() )
            {
            case io::WriterPlan::Mode::Aggregated:
                M_payloadWriter = std::make_unique<Feel::detail::EnSightGoldAggregatedWriter>( *M_writerPlan );
                break;
            case io::WriterPlan::Mode::Independent:
                M_payloadWriter = std::make_unique<Feel::detail::EnSightGoldIndependentWriter>( comm );
                break;
            case io::WriterPlan::Mode::Collective:
                M_payloadWriter = std::make_unique<Feel::detail::EnSightGoldCollectiveWriter>( comm );
                break;
            }
        }
        catch ( std::exception const& exception )
        {
            error = exception.what();
        }

        if ( auto agreed = io::detail::agreeError( comm, std::move( error ) ); !agreed.empty() )
        {
            M_payloadWriter.reset();
            M_writerPlan.reset();
            throw io::ConfigurationError( "Cannot prepare EnSight payload storage: " + agreed );
        }
        M_resolvedIOPath = this->path();
    }

    //! The serializer computes absolute offsets and all producer ranks participate.
    void writePayload( MPI_File file, MPI_Offset offset, void const* data, std::size_t count,
                       MPI_Datatype datatype, MPI_Status* status ) const
    {
        M_payloadWriter->write( file, { offset, data, count, datatype }, status );
    }

    void checkMpiIo( int error, std::string_view operation ) const
    {
        Feel::detail::checkEnSightGoldIo( this->worldComm().comm(), error, operation );
    }

    //! Write metadata and trailers at explicit offsets on the master.
    void writeAt( MPI_File file, MPI_Offset offset, void const* data, std::size_t count,
                  MPI_Datatype datatype, MPI_Status* status ) const
    {
        Feel::detail::writeEnSightGoldAt( this->worldComm().comm(), file, { offset, data, count, datatype }, status );
    }

    //! The plan supplies the only communicator allowed to open this file.
    void openFile( char const* filename, int mode, MPI_Info info, MPI_File* file ) const
    {
        *file = MPI_FILE_NULL;
        if ( auto const* writers = M_writerPlan->writerCommunicator() )
            checkMpiIo( io::openMPIFile( *writers, filename, mode, info, file ),
                        "MPI_File_open " + std::string( filename ) );
    }

    //! Finish every producer before closing on the writer subset.
    void closeFile( MPI_File* file ) const
    {
        M_writerPlan->synchronize();
        if ( auto const* writers = M_writerPlan->writerCommunicator() )
            checkMpiIo( io::closeMPIFile( *writers, file ), "MPI_File_close" );
        M_writerPlan->synchronize();
    }

    //! init the ensight exporter
    FEELPP_NO_EXPORT void init();

    //! select format element names from the effective mesh order
    FEELPP_NO_EXPORT void updateElementTypes( uint16_type order ) const;

    //! write the '' file for ensight
    FEELPP_NO_EXPORT void writeSoSFile() const;

    //! write case file variables
    template <typename Iterator, typename TSt>
    void writeCaseFileVariables( Iterator it, Iterator end, std::string const &loc, TSt const &__ts,
                                 std::ostream &__out, typename super::field_set_ptrtype const &step,
                                 bool isStatic = false ) const;

    //! write the 'case' file for ensight
    FEELPP_NO_EXPORT void writeCaseFile() const;

    //! write the 'geo' file for ensight
    FEELPP_NO_EXPORT void writeGeoFiles( timeset_ptrtype __ts, mesh_ptrtype mesh, int timeIndex,
                                         bool isFirstStep ) const;

    FEELPP_NO_EXPORT void writeGeoMarkers( MPI_File fh,
                                           mesh_contiguous_numbering_mapping_type const &mp,
                                           bool writeHeaderBeginFile, bool writeBeginEndTimeSet,
                                           Feel::detail::FileIndex &index ) const;

    FEELPP_NO_EXPORT void
    writeGeoMarkedFaces( MPI_File fh, mesh_ptrtype mesh,
                         std::pair<const std::string, std::vector<index_type>> &m ) const;

    FEELPP_NO_EXPORT void writeGeoMarkedElements( MPI_File fh,
                                                  mesh_contiguous_numbering_mapping_type const &mp,
                                                  int part ) const;

    //! write the variables file for ensight
    FEELPP_NO_EXPORT void writeVariableFiles( timeset_ptrtype __ts, step_ptrtype step ) const;

    template <bool IsNodal, typename Iterator>
    FEELPP_NO_EXPORT void saveFields( timeset_ptrtype __ts,
                                      typename super::field_set_ptrtype __step, bool writeNewFile,
                                      std::string const &filenameStepIndex, bool isFirstStep,
                                      Iterator __var, Iterator en, bool isStatic = false ) const;

  private:
    //! Requested policy and destination-specific resolution; metadata always uses the master.
    ExporterIOPolicy M_ioPolicy = ExporterIOPolicy::Automatic;
    io::WriteOptions M_writeOptions;
    bool M_explicitIOPolicy = false;
    bool M_explicitWriteOptions = false;
    mutable std::string M_resolvedIOPath;
    mutable std::optional<io::WriterPlan> M_writerPlan;
    mutable std::unique_ptr<Feel::detail::EnSightGoldPayloadWriter> M_payloadWriter;
    mutable SavePhases M_lastSavePhases;
    mutable std::string M_filename;
    mutable std::string M_element_type;
    mutable std::string M_face_type;
    bool M_mergeTimeSteps;
    int M_packTimeSteps;

    // mapping allow to get ordering between Feel++ and Ensight format with curve element
    std::map<std::string, std::vector<uint16_type>> M_nodesOrderingInElementToEnsight;

    /* Number of digits used in timesteps */
    /* Set to 4 by default: range [0000; 9999] for timesteps */
    mutable int M_timeExponent;
    // file position for explicit pointers
    mutable MPI_Offset posInFile;
    mutable std::map<std::string, mesh_contiguous_numbering_mapping_ptrtype> M_cache_mp;
    //! Array-to-DOF maps belong to a time set and a part, not to a part alone.
    mutable std::map<std::string, std::map<int, std::vector<size_type>>> M_mapNodalArrayToDofId;
    mutable std::map<std::string, std::map<int, std::vector<size_type>>> M_mapElementArrayToDofId;
};

} // namespace Feel

// #if !defined( FEELPP_INSTANTIATION_MODE )
#include <feel/feelfilters/exporterensightgold_impl.hpp>
// #endif // FEELPP_INSTANTIATION_MODE

#endif /* __ExporterEnsightGold_H */
