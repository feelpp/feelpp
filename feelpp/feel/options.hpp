// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileContributor: Vincent Chabannes <vincent.chabannes@feelpp.org>
// SPDX-FileCopyrightText: 2008-2012 Joseph Fourier University
// SPDX-FileCopyrightText: 2012-2026 University of Strasbourg
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FEELPP_OPTIONS_HPP
#define FEELPP_OPTIONS_HPP 1

#include <boost/program_options.hpp>
#include <feel/feelcore/iowriter.hpp>
#include <feel/feelopt/solveroptimizationoptions.hpp>

namespace Feel
{
namespace po = boost::program_options;


po::options_description
file_options( std::string const& prefix );

po::options_description
generic_options();

po::options_description
feel_options( std::string const& prefix = "" );

inline po::options_description
feel_nooptions() { return po::options_description(); }

//! case options
po::options_description
case_options( int default_dim, std::string const& default_discr, std::string const& prefix = "" );

//! add benchmark options to feel++ applications
po::options_description benchmark_options( std::string const& prefix = "" );

/**
 * \param prefix prefix given to the  backend option
 * \return backend command line options description
 */
po::options_description backend_options( std::string const& prefix = "" );

po::options_description backendpetsc_options( std::string const& prefix = "" );

po::options_description mesh_options( int Dim, std::string const& prefix = "" );

po::options_description mesh_options( std::string const& prefix = "" );

/**
 * @brief Register the shared writing settings under `<prefix>.io.write.*`.
 * @param prefix Component or exporter options namespace.
 * @return Options for the policy, application writer count and payload buffer limit.
 */
po::options_description io_options( std::string const& prefix = "" );

/**
 * @brief Parse the shared writing settings into the typed I/O policy.
 * @param vm Parsed command-line or configuration-file variables.
 * @param prefix Namespace used to register the options.
 * @throws io::ConfigurationError For invalid or contradictory settings.
 * @see io_options, io::resolveWriteOptions
 */
io::WriteOptions io_write_options( po::variables_map const& vm, std::string const& prefix = "" );

po::options_description gmsh_options( std::string const& prefix = "" );

po::options_description gmsh_domain_options( std::string const& prefix = "" );

/**
 * command line options for Onelab interface
 */
po::options_description onelab_options( std::string const& prefix = "" );

/**
 * command line options for multithreading and GPU parallelization
 */
po::options_description parallel_options( std::string const& prefix = "" );

po::options_description ginac_options( std::string const& prefix = "" );

/**
 * defines solver eigen options
 *
 * The \p prefix parameter allows to set different eigensolver options for
 * different eigensolver. It allows to distinguish between these options
 * \code
 * // register two slepc eigensolver options
 * add_options( solvereigen_options( "eigen1" ) ).add_options( solvereigen_options( "eigen2" ));
 * // build an eigen solver associated with option set eigen1
 * SolverEigen<double>::build( vm, "eigen1" );
 * \endcode
 *
 * \param prefix prefix allows to prefix options
 */
po::options_description solvereigen_options( std::string const& prefix = "" );

/**
 * command line options for non linear solver
 */
po::options_description nlsolver_options();

/**
 * command line options for BDF
 */
po::options_description on_options( std::string const& prefix = "" );

po::options_description ts_options( std::string const& prefix = "" );
po::options_description bdf_options( std::string const& prefix = "" );
po::options_description cnab2_options( std::string const& prefix = "" );

/**
 * command line options for exporter
 */

po::options_description exporter_options( std::string const& prefix = "" );

po::options_description material_options( std::string const& prefix = "" );

po::options_description error_options( std::string const& prefix = "" );

po::options_description functionspace_options( std::string const& prefix = "" );

/**
 * @brief Return command-line options controlling function-space reuse.
 * @param prefix optional option-name prefix
 * @return function-space manager options description
 */
po::options_description functionspace_manager_options( std::string const& prefix = "" );

po::options_description aitken_options( std::string const& prefix = "" );

/**
 * command line options for specific preconditionner
 */
po::options_description pcd_options( std::string const& prefix = "" );
po::options_description blockns_options( std::string const& prefix = "" );
po::options_description blockms_options( std::string const& prefix = "" );
po::options_description ams_options( std::string const& prefix = "" );


po::options_description stabilization_options( std::string const& prefix="" );

po::options_description sc_options( std::string const& prefix="" );

/**
 * create new parameters with a prefix
 */
po::options_description parameters_options( std::string const& prefix="" );
/**
 * create new functions with a prefix
 */
po::options_description functions_options( std::string const& prefix="" );

/**
 * command line for data interpolator
 */
po::options_description fit_options( std::string const& prefix="" );

//!
//! checker class options
//! \p prefix to create new checkers when there is a need for several checkers in an application
//!
po::options_description checker_options( std::string const& prefix="" );

//!
//! Journal observer class options (benchmark system).
//!
po::options_description journal_options( std::string const& prefix="" );

//! ptree options
po::options_description ptree_options( std::string const& prefix="" );

//! json options
po::options_description json_options( std::string const& prefix = "" );

//! empirical quadrature options
po::options_description eq_options( std::string const& prefix="" );

//! deim options
po::options_description deimOptions( std::string const& prefix ="");

//! geim options
po::options_description geim_options( std::string const& prefix="" );

//! pbdw options
po::options_description pbdw_options( std::string const& prefix="" );
}
#endif // FEELPP_OPTIONS_HPP
