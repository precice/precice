#include <Eigen/Core>
#include <stdexcept>
#include <string>
#include "testing/TestContext.hpp"
#include "testing/Testing.hpp"
#include "xml/ValueParser.hpp"

using namespace precice;
using namespace precice::xml;

BOOST_AUTO_TEST_SUITE(XML)
BOOST_AUTO_TEST_SUITE(ValueParser)

BOOST_AUTO_TEST_SUITE(RejectEmpty)

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(Double)
{
  PRECICE_TEST();
  double value = -1.0;
  BOOST_CHECK_THROW(readValueSpecific("", value), std::runtime_error);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(Int)
{
  PRECICE_TEST();
  int value = -1.0;
  BOOST_CHECK_THROW(readValueSpecific("", value), std::runtime_error);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(Vector)
{
  PRECICE_TEST();
  Eigen::VectorXd value{};
  BOOST_CHECK_THROW(readValueSpecific("", value), std::runtime_error);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(RejectWhitespace)

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(Double)
{
  PRECICE_TEST();
  double value = -1.0;
  BOOST_CHECK_THROW(readValueSpecific(" ", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("  ", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("\t", value), std::runtime_error);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(Int)
{
  PRECICE_TEST();
  int value = -1.0;
  BOOST_CHECK_THROW(readValueSpecific(" ", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("  ", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("\t", value), std::runtime_error);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(Vector)
{
  PRECICE_TEST();
  Eigen::VectorXd value{};
  BOOST_CHECK_THROW(readValueSpecific(" ", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("  ", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("\t", value), std::runtime_error);
}

BOOST_AUTO_TEST_SUITE_END()

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(ParseDouble)
{
  PRECICE_TEST();
  double value = -1.0;

  readValueSpecific("1.0", value);
  BOOST_TEST(value == 1.0);
  readValueSpecific(" 1.1", value);
  BOOST_TEST(value == 1.1);
  readValueSpecific("1.2 ", value);
  BOOST_TEST(value == 1.2);
  readValueSpecific(" 1.3 ", value);
  BOOST_TEST(value == 1.3);
  readValueSpecific("3", value);
  BOOST_TEST(value == 3.0);
  readValueSpecific("-2.5", value);
  BOOST_TEST(value == -2.5);
  readValueSpecific("1e3", value);
  BOOST_TEST(value == 1000.0);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(ParseDoubleRejectsMalformed)
{
  PRECICE_TEST();
  double value = -1.0;

  BOOST_CHECK_THROW(readValueSpecific("abc", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("1.0foo", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("1 2", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("1,2", value), std::runtime_error);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(RejectCommas)
{
  PRECICE_TEST();
  double doubleValue = -1.0;
  // A grouping locale would read these as 1, 1500 and 100000.
  BOOST_CHECK_THROW(readValueSpecific("0,001", doubleValue), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("1,500", doubleValue), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("100,000", doubleValue), std::runtime_error);
  BOOST_TEST(doubleValue == -1.0);

  int intValue = -1;
  BOOST_CHECK_THROW(readValueSpecific("1,500", intValue), std::runtime_error);
  BOOST_TEST(intValue == -1);

  Eigen::VectorXd vectorValue;
  BOOST_CHECK_THROW(readValueSpecific("1;0,001", vectorValue), std::runtime_error);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(ParseDoubleWithExponent)
{
  PRECICE_TEST();
  double value = -1.0;
  readValueSpecific("1e-3", value);
  BOOST_TEST(value == 1e-3);
  readValueSpecific("2.5E+2", value);
  BOOST_TEST(value == 250.0);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(ParseInt)
{
  PRECICE_TEST();
  int value = -1;

  readValueSpecific("42", value);
  BOOST_TEST(value == 42);
  readValueSpecific("43 ", value);
  BOOST_TEST(value == 43);
  readValueSpecific("-7", value);
  BOOST_TEST(value == -7);
  readValueSpecific(" 10 ", value);
  BOOST_TEST(value == 10);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(ParseIntRejectsMalformed)
{
  PRECICE_TEST();
  int value = -1;
  BOOST_CHECK_THROW(readValueSpecific("abc", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("1.5", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("1 5", value), std::runtime_error);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(ParseVector)
{
  PRECICE_TEST();
  Eigen::VectorXd value;

  readValueSpecific("3;2;1", value);
  BOOST_TEST(value.size() == 3);
  BOOST_TEST(value(0) == 3.0);
  BOOST_TEST(value(1) == 2.0);
  BOOST_TEST(value(2) == 1.0);

  readValueSpecific("4 ; 5 ; 6", value);
  BOOST_TEST(value.size() == 3);
  BOOST_TEST(value(0) == 4.0);
  BOOST_TEST(value(1) == 5.0);
  BOOST_TEST(value(2) == 6.0);
}

PRECICE_TEST_SETUP(1_rank)
BOOST_AUTO_TEST_CASE(ParseVectorRejectsMalformedComponent)
{
  PRECICE_TEST();
  Eigen::VectorXd value;

  BOOST_CHECK_THROW(readValueSpecific("1;abc", value), std::runtime_error);
  BOOST_CHECK_THROW(readValueSpecific("1; ;2", value), std::runtime_error);
}

BOOST_AUTO_TEST_SUITE_END()
BOOST_AUTO_TEST_SUITE_END()
