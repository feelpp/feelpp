/*
 * SPDX-FileContributor: Vincent Chabannes <vincent.chabannes@feelpp.org>
 *
 * SPDX-FileCopyrightText: 2026-2026 University of Strasbourg
 *
 * SPDX-License-Identifier: LGPL-3.0-or-later
 */

#pragma once

#include <charconv>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>

namespace Feel::FeelModels
{

struct SolidMechanicsDiscretization
{
    int polynomialOrder = 1;
    int geometryOrder = 1;
    std::string convexType = "simplex";
};

// Solid toolbox CLI syntax: P<k>, P<k>G<g>, Q<k> or Q<k>G<g>.
constexpr std::optional<SolidMechanicsDiscretization>
parseSolidMechanicsDiscretization( std::string_view value )
{
    if ( value.empty() || ( value.front() != 'P' && value.front() != 'Q' ) )
        return std::nullopt;

    auto const* end = value.data() + value.size();
    std::uint16_t polynomialOrder{};
    auto const [next, polynomialError] = std::from_chars( value.data() + 1, end, polynomialOrder );
    if ( polynomialError != std::errc{} || polynomialOrder == 0 )
        return std::nullopt;

    std::uint16_t geometryOrder = 1;
    if ( next != end )
    {
        if ( *next != 'G' )
            return std::nullopt;

        auto const [geometryEnd, geometryError] = std::from_chars( next + 1, end, geometryOrder );
        if ( geometryError != std::errc{} || geometryOrder == 0 || geometryEnd != end )
            return std::nullopt;
    }

    return SolidMechanicsDiscretization{
        .polynomialOrder = polynomialOrder,
        .geometryOrder = geometryOrder,
        .convexType = value.front() == 'P' ? "simplex" : "hypercube"
    };
}

} // namespace Feel::FeelModels
