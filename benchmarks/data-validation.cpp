#include <benchmark/benchmark.h>
#include <limits>
#include <random>

#include "helper.hpp"
#include "mesh/Data.hpp"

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

bool validate_naive(const mesh::Data &data, const time::Sample &sample)
{
  auto upper = data.getUpperBound();
  auto lower = data.getLowerBound();

  const int    dims = data.getDimensions();
  const size_t num  = sample.values.size();
  for (size_t idx = 0; idx < num; idx += dims) {
    for (int d = 0; d < dims; ++d) {
      double val = sample.values[idx + d];
      if (auto l = lower[d];
          l && (val < l)) {
        return false;
      }
      if (auto u = upper[d];
          u && (val > u)) {
        return false;
      }
    }
  }
  return true;
}

bool validate_simple(const mesh::Data &data, const time::Sample &sample)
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
        return false;
      }
    }
  }
  return true;
}

bool validate_simplebl(const mesh::Data &data, const time::Sample &sample)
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

#ifdef BOOL
  bool bad = false;
#else
  unsigned bad = 0;
#endif
  for (size_t idx = 0; idx < num; idx += dims) {
    for (int d = 0; d < dims; ++d) {
      double val = sample.values[idx + d];
#ifdef BOOL
      bad |= (val < lower[d] || val > upper[d]);
#else
      bad |= static_cast<unsigned>(val < lower[d]) | static_cast<unsigned>(val > upper[d]);
#endif
    }
  }
#ifdef BOOL
  return !bad;
#else
  return bad == 0;
#endif
}

bool validate_simple_d(const mesh::Data &data, const time::Sample &sample)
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
  for (int d = 0; d < dims; ++d) {
    double l = lower[d];
    double u = upper[d];
    for (size_t idx = d; idx < num; idx += dims) {
      double val = sample.values[idx];
      if (val < l || val > u) {
        return false;
      }
    }
  }
  return true;
}

bool validate_simple_dbl(const mesh::Data &data, const time::Sample &sample)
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
#ifdef BOOL
  bool bad = false;
#else
  unsigned bad = 0;
#endif
  for (int d = 0; d < dims; ++d) {
    double l = lower[d];
    double u = upper[d];
    for (size_t idx = d; idx < num; idx += dims) {
      double val = sample.values[idx];
#ifdef BOOL
      bad |= (val < l || val > u);
#else
      bad |= static_cast<unsigned>(val < l) | static_cast<unsigned>(val > u);
#endif
    }
  }
#ifdef BOOL
  return !bad;
#else
  return bad == 0;
#endif
}

bool validate_scanp(const mesh::Data &data, const time::Sample &sample)
{
  std::vector<double> upper, lower;
  for (auto u : data.getUpperBound()) {
    upper.push_back(u.value_or(std::numeric_limits<double>::infinity()));
  }
  for (auto l : data.getLowerBound()) {
    lower.push_back(l.value_or(-std::numeric_limits<double>::infinity()));
  }

  const size_t d = data.getDimensions();

  auto       next = sample.values.cbegin();
  const auto end  = sample.values.cend();

#ifdef BOOL
  bool bad = false;
#else
  unsigned bad = 0;
#endif
  size_t dx = 0;
  while (next != end) {
    double val = *next;
#ifdef BOOL
    bad |= (val < lower[dx] || val > upper[dx]);
#else
    bad |= static_cast<unsigned>(val < lower[dx]) | static_cast<unsigned>(val > upper[dx]);
#endif
    dx = (dx + 1) * (dx + 1 != d);
    ++next;
  }
#ifdef BOOL
  return !bad;
#else
  return bad == 0;
#endif
}

bool validate_scani(const mesh::Data &data, const time::Sample &sample)
{
  std::vector<double> upper, lower;
  for (auto u : data.getUpperBound()) {
    upper.push_back(u.value_or(std::numeric_limits<double>::infinity()));
  }
  for (auto l : data.getLowerBound()) {
    lower.push_back(l.value_or(-std::numeric_limits<double>::infinity()));
  }

  const size_t d = data.getDimensions();

  const size_t n = sample.values.size();

#ifdef BOOL
  bool bad = false;
#else
  unsigned bad = 0;
#endif
  for (size_t idx = 0, dx = 0; idx < n; ++idx, ++dx) {
    dx *= (dx != d);
    double val = sample.values[idx];
#ifdef BOOL
    bad |= (val < lower[dx] || val > upper[dx]);
#else
    bad |= static_cast<unsigned>(val < lower[dx]) | static_cast<unsigned>(val > upper[dx]);
#endif
  }
#ifdef BOOL
  return !bad;
#else
  return bad == 0;
#endif
}

BENCHMARK_DEFINE_F(DataValidation, Naive)(benchmark::State &state)
{
  for (auto _ : state) {
    bool res = validate_naive(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, Naive)->ArgsProduct({{1, 2, 3, 9, 27}, {100, 10000, 1000000}});

BENCHMARK_DEFINE_F(DataValidation, Simple)(benchmark::State &state)
{
  for (auto _ : state) {
    bool res = validate_simple(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, Simple)->ArgsProduct({{1, 2, 3, 9, 27}, {100, 10000, 1000000}});

BENCHMARK_DEFINE_F(DataValidation, SimpleBL)(benchmark::State &state)
{
  for (auto _ : state) {
    bool res = validate_simplebl(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, SimpleBL)->ArgsProduct({{1, 2, 3, 9, 27}, {100, 10000, 1000000}});

BENCHMARK_DEFINE_F(DataValidation, SimpleD)(benchmark::State &state)
{
  for (auto _ : state) {
    bool res = validate_simple_d(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, SimpleD)->ArgsProduct({{1, 2, 3, 9, 27}, {100, 10000, 1000000}});

BENCHMARK_DEFINE_F(DataValidation, SimpleDBL)(benchmark::State &state)
{
  for (auto _ : state) {
    bool res = validate_simple_dbl(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, SimpleDBL)->ArgsProduct({{1, 2, 3, 9, 27}, {100, 10000, 1000000}});

BENCHMARK_DEFINE_F(DataValidation, ScanP)(benchmark::State &state)
{
  for (auto _ : state) {
    bool res = validate_scanp(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, ScanP)->ArgsProduct({{1, 2, 3, 9, 27}, {100, 10000, 1000000}});

BENCHMARK_DEFINE_F(DataValidation, ScanI)(benchmark::State &state)
{
  for (auto _ : state) {
    bool res = validate_scani(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, ScanI)->ArgsProduct({{1, 2, 3, 9, 27}, {100, 10000, 1000000}});

///

template <int D>
inline bool td_branchless(const mesh::Data &data, const time::Sample &sample)
{
  const auto   lower = data.getLowerBound();
  const auto   upper = data.getUpperBound();
  const size_t n     = sample.values.size() / D;

  std::array<double, D> lo, hi;
  for (int j = 0; j < D; ++j) {
    lo[j] = lower[j].value_or(-std::numeric_limits<double>::infinity());
    hi[j] = upper[j].value_or(std::numeric_limits<double>::infinity());
  }

#ifdef BOOL
  bool bad = false;
#else
  unsigned bad = 0;
#endif
  for (std::size_t i = 0; i < n; ++i) {
    const double *p = sample.values.data() + i * D;
    for (int j = 0; j < D; ++j) {
      const double v = p[j];
#ifdef BOOL
      bad |= (v < lo[j]) || (v > hi[j]);
#else
      bad |= static_cast<unsigned>(v < lo[j]) | static_cast<unsigned>(v > hi[j]);
#endif
    }
  }
#ifdef BOOL
  return !bad;
#else
  return bad == 0;
#endif
}

inline bool universal_branchless(const mesh::Data &data, const time::Sample &sample)
{
  const auto lower = data.getLowerBound();
  const auto upper = data.getUpperBound();
  size_t     d     = data.getDimensions();

  std::vector<double> loVec(d), hiVec(d);
  double             *lo = loVec.data();
  double             *hi = hiVec.data();
  for (size_t j = 0; j < d; ++j) {
    lo[j] = lower[j].value_or(-std::numeric_limits<double>::infinity());
    hi[j] = upper[j].value_or(std::numeric_limits<double>::infinity());
  }
  const std::size_t nd = sample.values.size();
  unsigned          a0 = 0, a1 = 0, a2 = 0, a3 = 0;
  std::size_t       j = 0, k = 0;
  for (; k + 4 <= nd; k += 4) {
    a0 |= static_cast<unsigned>(sample.values[k] < lo[j]) |
          static_cast<unsigned>(sample.values[k] > hi[j]);
    std::size_t j1 = j + 1;
    if (j1 == d)
      j1 = 0;
    a1 |= static_cast<unsigned>(sample.values[k + 1] < lo[j1]) |
          static_cast<unsigned>(sample.values[k + 1] > hi[j1]);
    std::size_t j2 = j1 + 1;
    if (j2 == d)
      j2 = 0;
    a2 |= static_cast<unsigned>(sample.values[k + 2] < lo[j2]) |
          static_cast<unsigned>(sample.values[k + 2] > hi[j2]);
    std::size_t j3 = j2 + 1;
    if (j3 == d)
      j3 = 0;
    a3 |= static_cast<unsigned>(sample.values[k + 3] < lo[j3]) |
          static_cast<unsigned>(sample.values[k + 3] > hi[j3]);
    j = j3 + 1;
    if (j == d)
      j = 0;
  }
  for (; k < nd; ++k) {
    a0 |= static_cast<unsigned>(sample.values[k] < lo[j]) |
          static_cast<unsigned>(sample.values[k] > hi[j]);
    ++j;
    if (j == d)
      j = 0;
  }
  return ((a0 | a1) | (a2 | a3)) == 0;
}

// Dispatch on the runtime dimension: compile-time specialization for the
// common cases (D = 2, 3), universal fallback for every other dimension.
inline bool td3_branchless(const mesh::Data &data, const time::Sample &sample)
{
  auto d = data.getDimensions();
  if (d == 1)
    return td_branchless<1>(data, sample);
  if (d == 2)
    return td_branchless<2>(data, sample);
  if (d == 3)
    return td_branchless<3>(data, sample);
  return universal_branchless(data, sample);
}

BENCHMARK_DEFINE_F(DataValidation, Branchless)(benchmark::State &state)
{
  for (auto _ : state) {
    bool res = universal_branchless(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, Branchless)->ArgsProduct({{1, 2, 3, 9, 27}, {100, 10000, 1000000}});

BENCHMARK_DEFINE_F(DataValidation, TDBranchless)(benchmark::State &state)
{
  for (auto _ : state) {
    bool res = td3_branchless(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  state.SetBytesProcessed(state.iterations() * nbytes);
}

BENCHMARK_REGISTER_F(DataValidation, TDBranchless)->ArgsProduct({{1, 2, 3, 9, 27}, {100, 10000, 1000000}});
