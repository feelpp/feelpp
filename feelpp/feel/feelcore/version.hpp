/*
 * SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
 *
 * SPDX-FileCopyrightText: 2015-2026 University of Strasbourg
 *
 * SPDX-License-Identifier: LGPL-2.1-or-later
 */

#if !defined( FEELPP_VERSION_HPP )
#define FEELPP_VERSION_HPP 1

#include <compare>
#include <stdexcept>
#include <string_view>

#include <feel/feelinfo.h>

// Compare components independently so a large minor cannot change the major.
#define FEELPP_VERSION_LESS_THAN(major,minor,micro)                   \
    ((FEELPP_VERSION_MAJOR < (major) ||                                  \
      (FEELPP_VERSION_MAJOR == (major) && (FEELPP_VERSION_MINOR < (minor) || \
                                          (FEELPP_VERSION_MINOR == (minor) && \
                                           FEELPP_VERSION_MICRO < (micro))))) ? 1 : 0)

#define FEELPP_VERSION_GREATER_THAN(major,minor,micro)                \
    ((FEELPP_VERSION_MAJOR > (major) ||                                  \
      (FEELPP_VERSION_MAJOR == (major) && (FEELPP_VERSION_MINOR > (minor) || \
                                          (FEELPP_VERSION_MINOR == (minor) && \
                                           FEELPP_VERSION_MICRO > (micro))))) ? 1 : 0)

#define FEELPP_VERSION_GREATER_OR_EQUAL_THAN( major, minor, micro ) \
    ( !FEELPP_VERSION_LESS_THAN( major, minor, micro ) )

// Historical spelling for "at least".
#define FEELPP_IS_VERSION( major, minor, micro ) \
    FEELPP_VERSION_GREATER_OR_EQUAL_THAN( major, minor, micro )

namespace Feel
{

//! Numeric Feel++ version for API checks. Suffixes are part of headerVersionString only.
//! @code{.cpp}
//! constexpr bool hasVersion = Feel::headerVersion >= Feel::Version{ 0, 900, 0 };
//! @endcode
class Version
{
  public:
    //! @throws std::out_of_range if major exceeds 4095, minor exceeds 2047 or micro exceeds 511.
    constexpr Version( unsigned long long major, unsigned long long minor, unsigned long long micro )
        : M_major( checked( major, FEELPP_VERSION_MAJOR_MAX ) ),
          M_minor( checked( minor, FEELPP_VERSION_MINOR_MAX ) ),
          M_micro( checked( micro, FEELPP_VERSION_MICRO_MAX ) )
    {
    }

    //! Compare major, minor and micro in that order.
    constexpr auto operator<=>( Version const& ) const = default;

    //! Return the major component.
    [[nodiscard]] constexpr unsigned int major() const noexcept { return M_major; }

    //! Return the minor component.
    [[nodiscard]] constexpr unsigned int minor() const noexcept { return M_minor; }

    //! Return the micro (patch) component.
    [[nodiscard]] constexpr unsigned int micro() const noexcept { return M_micro; }

    //! Return the numeric code used by FEELPP_MAKE_VERSION and Info::version().
    [[nodiscard]] constexpr unsigned long long encoded() const noexcept
    {
        return FEELPP_MAKE_VERSION( M_major, M_minor, M_micro );
    }

  private:
    static constexpr unsigned int checked( unsigned long long value, unsigned int maximum )
    {
        if ( value > maximum )
            throw std::out_of_range( "Feel++ version component out of range" );
        return static_cast<unsigned int>( value );
    }

    unsigned int M_major;
    unsigned int M_minor;
    unsigned int M_micro;
};

//! Version used to compile this client. Info::version() reports the linked library's code.
inline constexpr Version headerVersion{ FEELPP_VERSION_MAJOR, FEELPP_VERSION_MINOR,
                                        FEELPP_VERSION_MICRO };

//! Complete configured release string, including any prerelease suffix and build metadata.
inline constexpr std::string_view headerVersionString = FEELPP_VERSION_STRING_LITERAL;

static_assert( headerVersion.encoded() == FEELPP_VERSION );

} // namespace Feel

#endif // FEELPP_VERSION_HPP
