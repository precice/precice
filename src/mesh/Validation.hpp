#pragma once

#include <optional>

#include "mesh/Data.hpp"
#include "precice/Types.hpp"
#include "time/Sample.hpp"

namespace precice::mesh {

/** Validates the data bounds of a sample
 *
 * @param[in] data the data which defines the bounds
 * @param[in] sample the sample which bounds to check
 *
 * @return the VertexID of the first violating datum or nothing
 */
std::optional<VertexID> validateDataBounds(const mesh::Data &data, const time::Sample &sample);

} // namespace precice::mesh
