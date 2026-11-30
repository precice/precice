# precice_test_config_invalid( <PATH> <EXPECTED EXPRESSION> [Solver] [Ranks])
# precice_test_config_valid( <PATH> [Solver] [Ranks])

precice_test_config_invalid(missing.xml "unable to open configuration file")
precice_test_config_invalid(empty.xml "Tag <precice-configuration> on lines 2-3 expected one subtag <mesh> but it was not found")

precice_test_config_valid(solverdummies.xml)
precice_test_config_valid(solverdummies.xml SolverTwo)
precice_test_config_valid(solverdummies.xml SolverTwo 3)
precice_test_config_valid(solverdummies.xml SolverOne)

precice_test_config_valid(unidirectional.xml Fluid 1)
precice_test_config_invalid(unidirectional.xml "only the mapping combinations read-consistent and write-conservative" Fluid 2)
precice_test_config_valid(unidirectional.xml Transport 1)
precice_test_config_valid(unidirectional.xml Transport 2)

precice_test_config_invalid(no-termination-condition.xml "At least one termination condition is required")

precice_test_config_valid(exporter-all.xml)
precice_test_config_valid(exporter-empty.xml)
precice_test_config_valid(exporter-provided.xml)
precice_test_config_valid(exporter-received.xml)
precice_test_config_invalid(exporter-unavailable.xml "is not known to this participant")

if (NOT PRECICE_FEATURE_PETSC_MAPPING)
  precice_test_config_valid(issue-2588-repro.xml Participant-Two)
  precice_test_config_invalid(issue-2588-repro.xml "global-iterative RBF solver on a CPU requires a preCICE build with PETSc enabled" Participant-One)
endif()
