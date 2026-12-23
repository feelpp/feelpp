// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileCopyrightText: 2026 University of Strasbourg
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FEELPP_FEELSYSTEM_POSTPROCESS_HPP
#define FEELPP_FEELSYSTEM_POSTPROCESS_HPP 1

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Feel::systems
{

/** @brief Scalar quantity of interest and its physical unit. */
struct QuantityOfInterest
{
    std::string name;
    std::string unit;
    double value;
};

/**
 * @brief Replayable postprocessing of a finite-element state.
 *
 * Register scalar measurements once and evaluate them after each accepted
 * solve. Evaluation is collective when a callback performs distributed
 * integration or reduction; all ranks must register and visit the same
 * quantities in the same order. No solver or file output is performed.
 */
template <typename State>
class ProblemPostprocess
{
public:
    template <typename Function>
    ProblemPostprocess& addQuantity( std::string name, std::string unit, Function&& function )
    {
        if ( name.empty() || unit.empty() ||
             std::ranges::any_of( M_quantities, [&]( auto const& entry ) { return entry.name == name; } ) )
            throw std::invalid_argument( "Expected a unique quantity name and unit" );
        M_quantities.push_back( { std::move( name ), std::move( unit ), std::forward<Function>( function ) } );
        return *this;
    }

    /** @brief Evaluate the registered quantities in their declaration order. */
    std::vector<QuantityOfInterest> evaluate( State const& state ) const
    {
        std::vector<QuantityOfInterest> values;
        values.reserve( M_quantities.size() );
        for ( auto const& entry : M_quantities )
        {
            double const value = entry.function( state );
            if ( !std::isfinite( value ) )
                throw std::runtime_error( "Nonfinite quantity of interest: " + entry.name );
            values.push_back( { entry.name, entry.unit, value } );
        }
        return values;
    }

private:
    struct Entry
    {
        std::string name;
        std::string unit;
        std::function<double( State const& )> function;
    };
    std::vector<Entry> M_quantities;
};

} // namespace Feel::systems

#endif // FEELPP_FEELSYSTEM_POSTPROCESS_HPP
