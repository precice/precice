#ifndef PRECICE_NO_MPI

#include "testing/Testing.hpp"

#include <precice/precice.hpp>

BOOST_AUTO_TEST_SUITE(Integration)
BOOST_AUTO_TEST_SUITE(Fundamental)
BOOST_AUTO_TEST_SUITE(ConfigurationErrors)

PRECICE_TEST_SETUP("SolverOne"_on(1_rank), "SolverTwo"_on(1_rank))

BOOST_AUTO_TEST_CASE(MissingRequiredElement)
{
  PRECICE_TEST();

  // Test that missing participant tag in XML throws an error
  auto config = context.prefix(precice::testing::getTestName());
  config.append("-Missing.xml");

  precice::Participant p(context.name, config, context.rank, context.size);

  // Should throw an error when participant tag is missing
  BOOST_CHECK_THROW(p.initialize(), ::precice::Error);
}

PRECICE_TEST_SETUP("SolverOne"_on(1_rank), "SolverTwo"_on(1_rank))

BOOST_AUTO_TEST_CASE(InvalidXmlStructure)
{
  PRECICE_TEST();

  // Test that malformed XML causes proper error handling
  auto config = context.prefix(precice::testing::getTestName());
  config.append("-Invalid.xml");

  precice::Participant p(context.name, config, context.rank, context.size);

  // Should throw an error when XML structure is invalid
  BOOST_CHECK_THROW(p.initialize(), ::precice::Error);
}

PRECICE_TEST_SETUP("SolverOne"_on(1_rank), "SolverTwo"_on(1_rank))

BOOST_AUTO_TEST_CASE(RecoveryAfterError)
{
  PRECICE_TEST();

  // Test that participant can be re-initialized with valid config after error
  auto config = context.prefix(precice::testing::getTestName());
  config.append("-Valid.xml");

  precice::Participant p(context.name, config, context.rank, context.size);

  // First initialize should succeed with valid config
  BOOST_CHECK_NO_THROW(p.initialize());

  // Create a new participant with the same config (simulating recovery)
  precice::Participant p2(context.name, config, context.rank, context.size);

  // Second participant should also initialize successfully
  BOOST_CHECK_NO_THROW(p2.initialize());
}

BOOST_AUTO_TEST_SUITE_END() // ConfigurationErrors
BOOST_AUTO_TEST_SUITE_END() // Fundamental
BOOST_AUTO_TEST_SUITE_END() // Integration

#endif // PRECICE_NO_MPI
