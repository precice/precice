#include "mesh/Validation.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace {

// Blocks without an early exit let the compiler vectorize the loop.
// These blocks are doubles, they can split data points.
constexpr std::size_t blockSize = 32;

/** Validation function that validates each dimension separately.
 * This performs especially well for <= 200 vertices, or iterations of the inner loop.
 * Outperforms the compile time blocked variant for data dimensions > 3.
 * Can skip dimensions without defined bounds.
 */
std::optional<precice::VertexID> validate_dim_outer(const precice::mesh::Data &data, const precice::time::Sample &sample)
{
  const int    dims = data.getDimensions();
  const size_t num  = sample.values.size();

  for (int d = 0; d < dims; ++d) {
    auto lo = data.getLowerBound()[d];
    auto uo = data.getUpperBound()[d];
    if (!lo.has_value() && !uo.has_value()) {
      continue;
    }

    double l = lo.value_or(-std::numeric_limits<double>::infinity());
    double u = uo.value_or(std::numeric_limits<double>::infinity());
    for (size_t idx = d; idx < num; idx += dims) {
      double val = sample.values[idx];
      if (val < l || val > u) {
        return idx / dims;
      }
    }
  }
  return {};
}

/** Validation function that uses a blocked approach to allow vectorization.
 * Blocks of fixed sizes are checked using a branchless method which is highly vectorizable.
 * On violation, the exact location is then
 */
std::optional<precice::VertexID> validate_blocked(const precice::mesh::Data &data, const precice::time::Sample &sample)
{
  const std::size_t D = data.getDimensions();

  // We need to check all bounds, even not set ones.
  std::vector<double> upper(D), lower(D);
  for (size_t d = 0; d < D; ++d) {
    upper[d] = data.getUpperBound()[d].value_or(std::numeric_limits<double>::infinity());
    lower[d] = data.getLowerBound()[d].value_or(-std::numeric_limits<double>::infinity());
  }

  // To allow vectorized comparison, the bounds are repeated until they line up with the block size
  const std::size_t   period = std::lcm(D, blockSize);
  std::vector<double> lowerPeriod(period), upperPeriod(period);
  for (std::size_t k = 0; k < period; ++k) {
    lowerPeriod[k] = lower[k % D];
    upperPeriod[k] = upper[k % D];
  }

  const std::size_t total = sample.values.size();
  const double     *datap = sample.values.data();

  std::size_t i = 0; // index into the values
  std::size_t k = 0; // index into the period

  // This loop skips blocks that don't violate a bound.
  for (; total - i >= blockSize; i += blockSize) {
    std::uint64_t bad = 0;

    // Check entire block for violating bound.
    for (std::size_t j = 0; j < blockSize; ++j) {
      bad |= static_cast<uint64_t>(datap[i + j] < lowerPeriod[k + j]) | static_cast<uint64_t>(datap[i + j] > upperPeriod[k + j]);
    }

    // stop at the violating block
    if (bad) {
      break;
    }

    // Reset the index into the period, when the end has been reached.
    // Branchless version of: k+=block; if (k==period) k=0;
    k = (k + blockSize) * ((k + blockSize) != period);
  }

  // After the above loop, i points either at the first element of a block that violates a bound,
  // or at the first element of the tail which is smaller than a block size.
  // We check the remaining at max "block" entries.
  for (; i < total; ++i)
    if (datap[i] < lower[i % D] || datap[i] > upper[i % D]) {
      return i / D;
    }
  return {};
}

// templated variant of validate_blocked
// only change is to use an array at the beginning and declaring some constants constexpr
template <size_t D>
std::optional<precice::VertexID> validate_blocked(const precice::mesh::Data &data, const precice::time::Sample &sample)
{
  std::array<double, D> upper, lower;
  for (size_t d = 0; d < D; ++d) {
    upper[d] = data.getUpperBound()[d].value_or(std::numeric_limits<double>::infinity());
    lower[d] = data.getLowerBound()[d].value_or(-std::numeric_limits<double>::infinity());
  }

  constexpr std::size_t period = std::lcm(D, blockSize);
  std::vector<double>   lowerPeriod(period), upperPeriod(period);
  for (std::size_t k = 0; k < period; ++k) {
    lowerPeriod[k] = lower[k % D];
    upperPeriod[k] = upper[k % D];
  }

  const std::size_t total = sample.values.size();
  const double     *datap = sample.values.data();
  std::size_t       i = 0, k = 0;
  for (; total - i >= blockSize; i += blockSize) {
    std::uint64_t bad = 0;
    for (std::size_t j = 0; j < blockSize; ++j) {
      bad |= static_cast<uint64_t>(datap[i + j] < lowerPeriod[k + j]) | static_cast<uint64_t>(datap[i + j] > upperPeriod[k + j]);
    }

    if (bad) {
      break;
    }

    k = (k + blockSize) * ((k + blockSize) != period);
  }

  for (; i < total; ++i)
    if (datap[i] < lower[i % D] || datap[i] > upper[i % D]) {
      return i / D;
    }
  return {};
}

} // namespace

namespace precice::mesh {

std::optional<VertexID> validateDataBounds(const mesh::Data &data, const time::Sample &sample)
{
  if (!data.hasBounds() || sample.values.size() == 0) {
    return {};
  }

  const size_t n = sample.values.size();

  // We require at least two full blocks to use the block variants.
  constexpr std::size_t blockLimit = blockSize * 2;
  if (n < blockLimit) {
    return validate_dim_outer(data, sample);
  }

  const auto d = sample.dataDims;

  // For fundamental dimensions, we use compile time versions
  if (d == 1) {
    return validate_blocked<1>(data, sample);
  }
  if (d == 2) {
    return validate_blocked<2>(data, sample);
  }
  if (d == 3) {
    return validate_blocked<3>(data, sample);
  }

  // For higher dimensions, we use runtime versions.
  // The outer dimension variant is the fastest up to 200 vertices.
  const auto nPoints = sample.values.size() / sample.dataDims;
  if (nPoints <= 200) {
    return validate_dim_outer(data, sample);
  }

  return validate_blocked(data, sample);
}

} // namespace precice::mesh
