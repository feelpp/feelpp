// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileCopyrightText: 2016-2026 Feel++ Consortium
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <feel/feelcore/feel.hpp>
#include <feel/feelcore/json.hpp>

namespace Feel
{

/** Prepare runtime-order archives on the master and propagate failures to all launcher ranks. */
template <typename ShapeType>
void partition( nl::json const& configuration );

}
