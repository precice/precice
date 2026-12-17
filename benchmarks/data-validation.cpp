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
  b->ArgNames({"d", "n"});
  b->MinTime(1);
  // b->Threads(12);
}

BENCHMARK_DEFINE_F(DataValidation, Selective)(benchmark::State &state)
{
  for (auto _ : state) {
    std::optional<int> res = mesh::validateDataBounds(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  if (state.thread_index() == 0) {
    state.SetBytesProcessed(state.iterations() * nbytes);
  }
}

BENCHMARK_REGISTER_F(DataValidation, Selective)->Apply(ValidationArgs);

static void LowerDispatchArgs(benchmark::Benchmark *b)
{
  int blockLimit = 64; // see Validation.cpp
  for (int d : {1, 2, 3}) {
    int upper = std::ceil(blockLimit / d);
    b->Args({d, upper - 1});
    b->Args({d, upper});
  }

  b->ArgNames({"d", "n"});
  b->MinTime(1);
  // b->Threads(12);
}

BENCHMARK_DEFINE_F(DataValidation, LowerDispatch)(benchmark::State &state)
{
  for (auto _ : state) {
    std::optional<int> res = mesh::validateDataBounds(*data, *sample);
    benchmark::DoNotOptimize(res);
  }
  if (state.thread_index() == 0) {
    state.SetBytesProcessed(state.iterations() * nbytes);
  }
}

BENCHMARK_REGISTER_F(DataValidation, LowerDispatch)->Apply(LowerDispatchArgs);
