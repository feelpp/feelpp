// SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
// SPDX-FileCopyrightText: 2017-2026 Feel++ Consortium
// SPDX-License-Identifier: LGPL-2.1-or-later

#include <mesh_partitioner_impl.hpp>

namespace Feel
{

// Curves in one, two, or three coordinate dimensions.
template void partition<Hypercube<1, Dynamic, 1>>( nl::json const& );
template void partition<Hypercube<1, Dynamic, 2>>( nl::json const& );
template void partition<Hypercube<1, Dynamic, 3>>( nl::json const& );

// Planar meshes and surfaces embedded in 3D.
template void partition<Hypercube<2, Dynamic, 2>>( nl::json const& );
template void partition<Hypercube<2, Dynamic, 3>>( nl::json const& );

// Volume meshes in 3D.
template void partition<Hypercube<3, Dynamic, 3>>( nl::json const& );

} // namespace Feel
