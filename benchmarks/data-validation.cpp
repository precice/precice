#include <benchmark/benchmark.h>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

#include "helper.hpp"
#include "mesh/Data.hpp"
#include "mesh/Validation.hpp"

using namespace precice;

using OptBounds = std::vector<std::optional<double>>;

class DataValidation : public benchmark::Fixture {
public:
  // test inputs
  std::optional<mesh::Data>   data;
  std::optional<time::Sample> sample;

  // convenience info
  size_t npoints;
  size_t ndoubles;
  size_t nbytes;
  int    d;

  void SetUp(const benchmark::State &state) override
  {
    if (state.thread_index() > 0)
      return;

    d        = state.range(0);
    npoints  = state.range(1);
    ndoubles = npoints * d;
    nbytes   = ndoubles * sizeof(double);

    // We test the case of "everything ok".
    // Data is all within bounds of 0.1 and 0.9
    std::vector<std::optional<double>> lower(d, 0.1);
    std::vector<std::optional<double>> upper(d, 0.9);
    data = mesh::Data{"test", 0, d, d, 1, lower, upper};

    std::random_device                     r;
    std::default_random_engine             e1(r());
    std::uniform_real_distribution<double> dist(0.1, 0.9);
    sample = time::Sample(d, npoints);
    std::generate(sample->values.begin(), sample->values.end(), [&dist, &e1] { return dist(e1); });
  }
};

static void ValidationArgs(benchmark::Benchmark *b)
{
  b->ArgsProduct({
      {1, 2, 3, 9},                           // dimensions
      {100, 200, 1000, 10000, 10000, 1000000} // points
  });
  b->MinTime(1);
  // b->Threads(12);
}

/// runtime dimension and inner dimension loop
std::optional<VertexID> validate_rt_dinner(const mesh::Data &data, const time::Sample &sample)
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
      if (val < lower[d] || val > upper[d]) {
        return idx;
      }
    }
  }
  return {};
}

/// compile time dimension and inner dimension loop
template <size_t D>
std::optional<VertexID> validate_ct_dinner(const mesh::Data &data, const time::Sample &sample)
{
  std::array<double, D> upper, lower;
  for (size_t d = 0; d < D; ++d) {
    upper[d] = data.getUpperBound()[d].value_or(std::numeric_limits<double>::infinity());
    lower[d] = data.getLowerBound()[d].value_or(-std::numeric_limits<double>::infinity());
  }

  const size_t num = sample.values.size();
  for (size_t idx = 0; idx < num; idx += D) {
    for (size_t d = 0; d < D; ++d) {
      double val = sample.values[idx + d];
      if (val < lower[d] || val > upper[d]) {
        return idx;
      }
    }
  }
  return {};
}

std::optional<VertexID> validate_ct_dinner(const mesh::Data &data, const time::Sample &sample)
{
  switch (data.getDimensions()) {
  case 1:
    return validate_ct_dinner<1>(data, sample);
  case 2:
    return validate_ct_dinner<2>(data, sample);
  case 3:
    return validate_ct_dinner<3>(data, sample);
  case 9:
    return validate_ct_dinner<9>(data, sample);
  case 27:
    return validate_ct_dinner<27>(data, sample);
  default:
    throw std::runtime_error{"Not impl"};
  }
}

/// runtime dimension and outer dimension loop
std::optional<VertexID> validate_rt_douter(const mesh::Data &data, const time::Sample &sample)
{
  const int    dims = data.getDimensions();
  const size_t num  = sample.values.size();
  for (int d = 0; d < dims; ++d) {
    double l = data.getLowerBound()[d].value_or(-std::numeric_limits<double>::infinity());
    double u = data.getUpperBound()[d].value_or(std::numeric_limits<double>::infinity());
    for (size_t idx = d; idx < num; idx += dims) {
      double val = sample.values[idx];
      if (val < l || val > u) {
        return idx;
      }
    }
  }
  return {};
}

/// compile time dimension and outer dimension loop
template <size_t D>
std::optional<VertexID> validate_ct_douter(const mesh::Data &data, const time::Sample &sample)
{
  const size_t num = sample.values.size();
  for (size_t d = 0; d < D; ++d) {
    double l = data.getLowerBound()[d].value_or(-std::numeric_limits<double>::infinity());
    double u = data.getUpperBound()[d].value_or(std::numeric_limits<double>::infinity());
    for (size_t idx = d; idx < num; idx += D) {
      double val = sample.values[idx];
      if (val < l || val > u) {
        return idx;
      }
    }
  }
  return {};
}

std::optional<VertexID> validate_ct_douter(const mesh::Data &data, const time::Sample &sample)
{
  switch (data.getDimensions()) {
  case 1:
    return validate_ct_douter<1>(data, sample);
  case 2:
    return validate_ct_douter<2>(data, sample);
  case 3:
    return validate_ct_douter<3>(data, sample);
  case 9:
    return validate_ct_douter<9>(data, sample);
  case 27:
    return validate_ct_douter<27>(data, sample);
  default:
    throw std::runtime_error{"Not impl"};
  }
}

/// runtime dimension and blocked loop with vectorization
std::optional<VertexID> validate_rt_blocked(const mesh::Data &data, const time::Sample &sample)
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

  std::size_t i = 0, k = 0;
  for (; total - i >= block; i += block) {
    std::uint64_t bad = 0;

    // Check entire block for violating bound.
    for (std::size_t j = 0; j < block; ++j) {
      bad |= static_cast<uint64_t>(datap[i + j] < l[k + j]) | static_cast<uint64_t>(datap[i + j] > h[k + j]);
    }

    // stop at the violating block
    if (bad)
      break;

    // go back to start of perios k=0 if we would reach the end of the period
    k = (k + block) * ((k + block) != period);
  }

  // Find either exact point in the violating block (i, i+block),
  // or in the remainder, smaller than a full block
  for (; i < total; ++i)
    if (datap[i] < lower[i % d] || datap[i] > upper[i % d]) {
      return i / d;
    }
  return {};
}

/// compile time dimension and blocked loop with vectorization
template <size_t D>
std::optional<VertexID> validate_ct_blocked(const mesh::Data &data, const time::Sample &sample)
{
  std::array<double, D> upper, lower;
  for (size_t d = 0; d < D; ++d) {
    upper[d] = data.getUpperBound()[d].value_or(std::numeric_limits<double>::infinity());
    lower[d] = data.getLowerBound()[d].value_or(-std::numeric_limits<double>::infinity());
  }

  constexpr std::size_t block  = 32;
  constexpr std::size_t period = std::lcm(D, block);
  std::vector<double>   l(period), h(period);
  for (std::size_t k = 0; k < period; ++k) {
    l[k] = lower[k % D];
    h[k] = upper[k % D];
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

    k = (k + block) * ((k + block) != period);
  }

  for (; i < total; ++i)
    if (datap[i] < lower[i % D] || datap[i] > upper[i % D]) {
      return i / D;
    }
  return {};
}

std::optional<VertexID> validate_ct_blocked(const mesh::Data &data, const time::Sample &sample)
{
  switch (data.getDimensions()) {
  case 1:
    return validate_ct_blocked<1>(data, sample);
  case 2:
    return validate_ct_blocked<2>(data, sample);
  case 3:
    return validate_ct_blocked<3>(data, sample);
  case 9:
    return validate_ct_blocked<9>(data, sample);
  case 27:
    return validate_ct_blocked<27>(data, sample);
  default:
    throw std::runtime_error{"Not impl"};
  }
}

BENCHMARK_DEFINE_F(DataValidation, RDInner)(benchmark::State &state)
{
  for (auto _ : state) {
    auto res = validate_rt_dinner(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  if (state.thread_index() == 0) {
    state.SetBytesProcessed(state.iterations() * nbytes);
  }
}

BENCHMARK_REGISTER_F(DataValidation, RDInner)->Apply(ValidationArgs);

BENCHMARK_DEFINE_F(DataValidation, CDInner)(benchmark::State &state)
{
  for (auto _ : state) {
    std::optional<int> res = validate_ct_dinner(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  if (state.thread_index() == 0) {
    state.SetBytesProcessed(state.iterations() * nbytes);
  }
}

BENCHMARK_REGISTER_F(DataValidation, CDInner)->Apply(ValidationArgs);

BENCHMARK_DEFINE_F(DataValidation, RDOuter)(benchmark::State &state)
{
  for (auto _ : state) {
    auto res = validate_rt_douter(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  if (state.thread_index() == 0) {
    state.SetBytesProcessed(state.iterations() * nbytes);
  }
}

BENCHMARK_REGISTER_F(DataValidation, RDOuter)->Apply(ValidationArgs);

BENCHMARK_DEFINE_F(DataValidation, CDOuter)(benchmark::State &state)
{
  for (auto _ : state) {
    std::optional<int> res = validate_ct_douter(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  if (state.thread_index() == 0) {
    state.SetBytesProcessed(state.iterations() * nbytes);
  }
}

BENCHMARK_REGISTER_F(DataValidation, CDOuter)->Apply(ValidationArgs);

BENCHMARK_DEFINE_F(DataValidation, RBlocked)(benchmark::State &state)
{
  for (auto _ : state) {
    auto res = validate_rt_blocked(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  if (state.thread_index() == 0) {
    state.SetBytesProcessed(state.iterations() * nbytes);
  }
}

BENCHMARK_REGISTER_F(DataValidation, RBlocked)->Apply(ValidationArgs);

BENCHMARK_DEFINE_F(DataValidation, CBlocked)(benchmark::State &state)
{
  for (auto _ : state) {
    std::optional<int> res = validate_ct_blocked<1>(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  if (state.thread_index() == 0) {
    state.SetBytesProcessed(state.iterations() * nbytes);
  }
}

BENCHMARK_REGISTER_F(DataValidation, CBlocked)->Apply(ValidationArgs);

std::optional<VertexID> validate_selective(const mesh::Data &data, const time::Sample &sample)
{
  const auto d = sample.dataDims;

  if (d == 1) {
    return validate_ct_blocked<1>(data, sample);
  }
  if (d == 2) {
    return validate_ct_blocked<2>(data, sample);
  }
  if (d == 3) {
    return validate_ct_blocked<3>(data, sample);
  }

  const auto n = sample.values.size() / sample.dataDims;
  if (n <= 200) {
    return validate_rt_douter(data, sample);
  }

  return validate_rt_blocked(data, sample);
}

BENCHMARK_DEFINE_F(DataValidation, Selective)(benchmark::State &state)
{
  for (auto _ : state) {
    std::optional<int> res = validate_selective(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  if (state.thread_index() == 0) {
    state.SetBytesProcessed(state.iterations() * nbytes);
  }
}

BENCHMARK_REGISTER_F(DataValidation, Selective)->Apply(ValidationArgs);

BENCHMARK_DEFINE_F(DataValidation, Result)(benchmark::State &state)
{
  for (auto _ : state) {
    std::optional<int> res = mesh::validateDataBounds(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  if (state.thread_index() == 0) {
    state.SetBytesProcessed(state.iterations() * nbytes);
  }
}

BENCHMARK_REGISTER_F(DataValidation, Result)->Apply(ValidationArgs);
