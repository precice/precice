#include <benchmark/benchmark.h>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

#include "helper.hpp"
#include "mesh/Data.hpp"

#define UNLIKELY(x) __builtin_expect(!!(x), 0)

using namespace precice;

using OptBounds = std::vector<std::optional<double>>;

class DataValidation : public benchmark::Fixture {
public:
  std::optional<mesh::Data>   data;
  std::optional<time::Sample> sample;

  size_t npoints;
  size_t ndoubles;
  size_t nbytes;

  int d;

  void SetUp(const benchmark::State &state) override
  {
    d       = state.range(0);
    npoints = state.range(1);

    std::vector<std::optional<double>> lower(d, 0.1);
    std::vector<std::optional<double>> upper(d, 0.9);
    ndoubles = npoints * d;
    nbytes   = ndoubles * sizeof(double);
    data     = mesh::Data{"test", 0, d, d, 1, lower, upper};

    std::random_device                     r;
    std::default_random_engine             e1(r());
    std::uniform_real_distribution<double> dist(0.1, 0.9);

    sample = time::Sample(d, npoints);
    std::generate(sample->values.begin(), sample->values.end(), [&dist, &e1] { return dist(e1); });
  }
};

static void ValidationArgs(benchmark::Benchmark *b)
{
  b->ArgsProduct({{1, 2, 3, 9, 27},
                  {100, 1000, 10000, 10000, 1000000}});
}

std::optional<VertexID> validate_simple_dinner(const mesh::Data &data, const time::Sample &sample)
{
  std::vector<double> upper, lower;
  for (auto u : data.getUpperBound()) {
    upper.push_back(u.value_or(std::numeric_limits<double>::infinity()));
  }
  for (auto l : data.getLowerBound()) {
    lower.push_back(l.value_or(-std::numeric_limits<double>::infinity()));
  }

  const int    dims = data.getDimensions();
  const size_t num  = sample.values.size();
  for (size_t idx = 0; idx < num; idx += dims) {
    for (int d = 0; d < dims; ++d) {
      double val = sample.values[idx + d];
      if (UNLIKELY(val < lower[d] || val > upper[d])) {
        return idx;
      }
    }
  }
  return {};
}

std::optional<VertexID> validate_simple_douter(const mesh::Data &data, const time::Sample &sample)
{
  const int    dims = data.getDimensions();
  const size_t num  = sample.values.size();
  for (int d = 0; d < dims; ++d) {
    double l = data.getLowerBound()[d].value_or(-std::numeric_limits<double>::infinity());
    double u = data.getUpperBound()[d].value_or(std::numeric_limits<double>::infinity());
    for (size_t idx = d; idx < num; idx += dims) {
      double val = sample.values[idx];
      if (UNLIKELY(val < l || val > u)) {
        return idx;
      }
    }
  }
  return {};
}

std::optional<VertexID> validate_blocked(const mesh::Data &data, const time::Sample &sample)
{
  std::vector<double> upper, lower;
  for (auto u : data.getUpperBound()) {
    upper.push_back(u.value_or(std::numeric_limits<double>::infinity()));
  }
  for (auto l : data.getLowerBound()) {
    lower.push_back(l.value_or(-std::numeric_limits<double>::infinity()));
  }

  // Blocks without an early exit let the compiler vectorize the loop.
  constexpr std::size_t block = 32;
  const std::size_t     d     = data.getDimensions();

  // Repeat the bounds so that each block aligns with them.
  const std::size_t   period = std::lcm(d, block);
  std::vector<double> l(period), h(period);
  for (std::size_t k = 0; k < period; ++k) {
    l[k] = lower[k % d];
    h[k] = upper[k % d];
  }

  const std::size_t total = sample.values.size();
  const double     *datap = sample.values.data();
  std::size_t       i = 0, k = 0;
  for (; total - i >= block; i += block) {
    std::uint64_t bad = 0;
    for (std::size_t j = 0; j < block; ++j) {
      bad |= static_cast<uint64_t>(datap[i + j] < l[k + j]) | static_cast<uint64_t>(datap[i + j] > h[k + j]);
    }

    if (bad)
      break;
    k += block;
    if (k == period)
      k = 0;
  }

  // Find the exact point.
  for (; i < total; ++i)
    if (datap[i] < lower[i % d] || datap[i] > upper[i % d]) {
      return i / d;
    }
  return {};
}

BENCHMARK_DEFINE_F(DataValidation, DInner)(benchmark::State &state)
{
  for (auto _ : state) {
    auto res = validate_simple_dinner(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, DInner)->Apply(ValidationArgs);

BENCHMARK_DEFINE_F(DataValidation, DOuter)(benchmark::State &state)
{
  for (auto _ : state) {
    auto res = validate_simple_douter(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, DOuter)->Apply(ValidationArgs);

BENCHMARK_DEFINE_F(DataValidation, Blocked)(benchmark::State &state)
{
  for (auto _ : state) {
    auto res = validate_blocked(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, Blocked)->Apply(ValidationArgs);

#if 0


///

template <int D>
std::optional<VertexID> td_branchless(const mesh::Data &data, const time::Sample &sample)
{
  const auto   lower = data.getLowerBound();
  const auto   upper = data.getUpperBound();
  const size_t n     = sample.values.size() / D;

  std::array<double, D> lo, hi;
  for (int j = 0; j < D; ++j) {
    lo[j] = lower[j].value_or(-std::numeric_limits<double>::infinity());
    hi[j] = upper[j].value_or(std::numeric_limits<double>::infinity());
  }

  for (std::size_t i = 0; i < n; ++i) {
    const double *p = sample.values.data() + i * D;
    for (int j = 0; j < D; ++j) {
      const double v = p[j];
      if (UNLIKELY((v < lo[j]) || (v > hi[j]))) {
        return i;
      }
    }
  }
  return {};
}

// Dispatch on the runtime dimension: compile-time specialization for the
// common cases (D = 2, 3), universal fallback for every other dimension.
std::optional<VertexID> td3_branchless(const mesh::Data &data, const time::Sample &sample)
{
  auto d = data.getDimensions();
  if (d == 1)
    return td_branchless<1>(data, sample);
  if (d == 2)
    return td_branchless<2>(data, sample);
  if (d == 3)
    return td_branchless<3>(data, sample);
  if (d == 9)
    return td_branchless<9>(data, sample);
  if (d == 27)
    return td_branchless<27>(data, sample);
  throw std::runtime_error{"not impl"};
}

BENCHMARK_DEFINE_F(DataValidation, CompileTime)(benchmark::State &state)
{
  for (auto _ : state) {
    auto res = td3_branchless(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, CompileTime)->Apply(ValidationArgs);

#endif
