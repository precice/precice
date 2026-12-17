#include "mesh/Validation.hpp"
#include "testing/Testing.hpp"

BOOST_AUTO_TEST_SUITE(MeshTests)

BOOST_AUTO_TEST_SUITE(ValidationTests)

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(NoBounds)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 3;
  std::vector<std::optional<double>> lower(d);
  std::vector<std::optional<double>> upper(d);
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto small = time::Sample::zero(d, 3);
  BOOST_TEST(mesh::validateDataBounds(data, small).has_value() == false);

  auto medium = time::Sample::zero(d, 1000);
  BOOST_TEST(mesh::validateDataBounds(data, medium).has_value() == false);

  auto large = time::Sample::zero(d, 1000000);
  BOOST_TEST(mesh::validateDataBounds(data, large).has_value() == false);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(LowerBoundsValid)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 3;
  std::vector<std::optional<double>> lower{{}, 0.0, -1.0};
  std::vector<std::optional<double>> upper(d);
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto small = time::Sample::zero(d, 3);
  BOOST_TEST(mesh::validateDataBounds(data, small).has_value() == false);

  auto medium = time::Sample::zero(d, 1000);
  BOOST_TEST(mesh::validateDataBounds(data, medium).has_value() == false);

  auto large = time::Sample::zero(d, 1000000);
  BOOST_TEST(mesh::validateDataBounds(data, large).has_value() == false);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(UpperBoundsValid)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 3;
  std::vector<std::optional<double>> lower(d);
  std::vector<std::optional<double>> upper{{}, 1.0, 2.0};
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto small = time::Sample::zero(d, 3);
  BOOST_TEST(mesh::validateDataBounds(data, small).has_value() == false);

  auto medium = time::Sample::zero(d, 1000);
  BOOST_TEST(mesh::validateDataBounds(data, medium).has_value() == false);

  auto large = time::Sample::zero(d, 1000000);
  BOOST_TEST(mesh::validateDataBounds(data, large).has_value() == false);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(BothBoundsValid)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 3;
  std::vector<std::optional<double>> lower{{}, 0.0, -1.0};
  std::vector<std::optional<double>> upper{{}, 1.0, 2.0};
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto small = time::Sample::zero(d, 3);
  BOOST_TEST(mesh::validateDataBounds(data, small).has_value() == false);

  auto medium = time::Sample::zero(d, 1000);
  BOOST_TEST(mesh::validateDataBounds(data, medium).has_value() == false);

  auto large = time::Sample::zero(d, 1000000);
  BOOST_TEST(mesh::validateDataBounds(data, large).has_value() == false);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(LowerBoundsInvalid)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 3;
  std::vector<std::optional<double>> lower{{}, 1.0, 0.1};
  std::vector<std::optional<double>> upper(d);
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto small = time::Sample::zero(d, 3);
  BOOST_TEST(mesh::validateDataBounds(data, small).value_or(-1) == 0);

  auto medium = time::Sample::zero(d, 1000);
  BOOST_TEST(mesh::validateDataBounds(data, medium).value_or(-1) == 0);

  auto large = time::Sample::zero(d, 1000000);
  BOOST_TEST(mesh::validateDataBounds(data, large).value_or(-1) == 0);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(UpperBoundsInvalid)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 3;
  std::vector<std::optional<double>> lower(d);
  std::vector<std::optional<double>> upper{{}, -1.0, -0.1};
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto small = time::Sample::zero(d, 3);
  BOOST_TEST(mesh::validateDataBounds(data, small).value_or(-1) == 0);

  auto medium = time::Sample::zero(d, 1000);
  BOOST_TEST(mesh::validateDataBounds(data, medium).value_or(-1) == 0);

  auto large = time::Sample::zero(d, 1000000);
  BOOST_TEST(mesh::validateDataBounds(data, large).value_or(-1) == 0);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(BothBoundsInvalid)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 3;
  std::vector<std::optional<double>> lower{{}, 1.0, 0.1};
  std::vector<std::optional<double>> upper{{}, -1.0, -0.1};
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto small = time::Sample::zero(d, 3);
  BOOST_TEST(mesh::validateDataBounds(data, small).value_or(-1) == 0);

  auto medium = time::Sample::zero(d, 1000);
  BOOST_TEST(mesh::validateDataBounds(data, medium).value_or(-1) == 0);

  auto large = time::Sample::zero(d, 1000000);
  BOOST_TEST(mesh::validateDataBounds(data, large).value_or(-1) == 0);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(LowerBoundsLastInvalid)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 3;
  std::vector<std::optional<double>> lower{{}, -1.0, -0.1};
  std::vector<std::optional<double>> upper(d);
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto small                            = time::Sample::zero(d, 3);
  small.values(small.values.size() - 1) = -10;
  BOOST_TEST(mesh::validateDataBounds(data, small).value_or(-1) == 2);

  auto medium                             = time::Sample::zero(d, 1000);
  medium.values(medium.values.size() - 1) = -10;
  BOOST_TEST(mesh::validateDataBounds(data, medium).value_or(-1) == 999);

  auto large                            = time::Sample::zero(d, 1000000);
  large.values(large.values.size() - 1) = -10;
  BOOST_TEST(mesh::validateDataBounds(data, large).value_or(-1) == 999999);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(UpperBoundsLastInvalid)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 3;
  std::vector<std::optional<double>> lower(d);
  std::vector<std::optional<double>> upper{{}, 1.0, 0.1};
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto small                            = time::Sample::zero(d, 3);
  small.values(small.values.size() - 1) = 10;
  BOOST_TEST(mesh::validateDataBounds(data, small).value_or(-1) == 2);

  auto medium                             = time::Sample::zero(d, 1000);
  medium.values(medium.values.size() - 1) = 10;
  BOOST_TEST(mesh::validateDataBounds(data, medium).value_or(-1) == 999);

  auto large                            = time::Sample::zero(d, 1000000);
  large.values(large.values.size() - 1) = 10;
  BOOST_TEST(mesh::validateDataBounds(data, large).value_or(-1) == 999999);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(BothBoundsLastInvalid)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 3;
  std::vector<std::optional<double>> lower{-1.0, -2.0, {}};
  std::vector<std::optional<double>> upper{{}, 1.0, 2.0};
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto small                            = time::Sample::zero(d, 3);
  small.values(small.values.size() - 2) = -10;
  BOOST_TEST(mesh::validateDataBounds(data, small).value_or(-1) == 2);
  small.setZero();
  small.values(small.values.size() - 1) = 10;
  BOOST_TEST(mesh::validateDataBounds(data, small).value_or(-1) == 2);

  auto medium                             = time::Sample::zero(d, 1000);
  medium.values(medium.values.size() - 2) = -10;
  BOOST_TEST(mesh::validateDataBounds(data, medium).value_or(-1) == 999);
  medium.setZero();
  medium.values(medium.values.size() - 1) = 10;
  BOOST_TEST(mesh::validateDataBounds(data, medium).value_or(-1) == 999);

  auto large                            = time::Sample::zero(d, 1000000);
  large.values(large.values.size() - 2) = -10;
  BOOST_TEST(mesh::validateDataBounds(data, large).value_or(-1) == 999999);
  large.setZero();
  large.values(large.values.size() - 1) = 10;
  BOOST_TEST(mesh::validateDataBounds(data, large).value_or(-1) == 999999);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(CompileTime1D)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 1;
  std::vector<std::optional<double>> lower{-2.0};
  std::vector<std::optional<double>> upper{2.0};
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto bad                          = time::Sample::zero(d, 1000);
  bad.values(bad.values.size() - 1) = -10;
  BOOST_TEST(mesh::validateDataBounds(data, bad).value_or(-1) == 999);
  bad.values(bad.values.size() - 1) = 10;
  BOOST_TEST(mesh::validateDataBounds(data, bad).value_or(-1) == 999);

  auto good = time::Sample::zero(d, 1000);
  BOOST_TEST(mesh::validateDataBounds(data, good).has_value() == false);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(CompileTime2D)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 2;
  std::vector<std::optional<double>> lower{-2.0, {}};
  std::vector<std::optional<double>> upper{{}, 1.0};
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto bad                          = time::Sample::zero(d, 1000);
  bad.values(bad.values.size() - 2) = -10;
  BOOST_TEST(mesh::validateDataBounds(data, bad).value_or(-1) == 999);
  bad.setZero();
  bad.values(bad.values.size() - 1) = 10;
  BOOST_TEST(mesh::validateDataBounds(data, bad).value_or(-1) == 999);

  auto good = time::Sample::zero(d, 1000);
  BOOST_TEST(mesh::validateDataBounds(data, good).has_value() == false);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(HigherDim)
{
  PRECICE_TEST();
  using namespace precice;
  int                                d = 27;
  std::vector<std::optional<double>> lower(d, -1.0);
  std::vector<std::optional<double>> upper(d, 1.0);
  mesh::Data                         data{"test", 0, d, d, 1, lower, upper};

  auto bad                          = time::Sample::zero(d, 1000);
  bad.values(bad.values.size() - 2) = -10;
  BOOST_TEST(mesh::validateDataBounds(data, bad).value_or(-1) == 999);
  bad.setZero();
  bad.values(bad.values.size() - 1) = 10;
  BOOST_TEST(mesh::validateDataBounds(data, bad).value_or(-1) == 999);

  auto good = time::Sample::zero(d, 1000);
  BOOST_TEST(mesh::validateDataBounds(data, good).has_value() == false);
}

BOOST_AUTO_TEST_SUITE_END();
BOOST_AUTO_TEST_SUITE_END();
