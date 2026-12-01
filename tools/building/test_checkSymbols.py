#!/usr/bin/env python3
import importlib.machinery
import importlib.util
import pathlib
import unittest

_LOADER = importlib.machinery.SourceFileLoader("checkSymbols", str(pathlib.Path(__file__).parent / "checkSymbols"))
_SPEC = importlib.util.spec_from_loader("checkSymbols", _LOADER)
_mod = importlib.util.module_from_spec(_SPEC)
_LOADER.exec_module(_mod)
to_cpp = _mod.to_cpp


class ToCppTest(unittest.TestCase):
    def test_simple_symbol(self):
        self.assertEqual(to_cpp("precicec_createParticipant"), "createParticipant")

    def test_two_parts(self):
        self.assertEqual(to_cpp("precicec_isCouplingOngoing"), "isCouplingOngoing")

    def test_fortran_symbol(self):
        self.assertEqual(to_cpp("precicef_createParticipant"), "createParticipant")

    def test_camel_case_part_is_preserved(self):
        # Regression: str.capitalize() would lowercase the trailing "ommunicator".
        self.assertEqual(
            to_cpp("precicec_createParticipant_withCommunicator"),
            "createParticipantWithCommunicator",
        )

    def test_already_camel_part_stays_intact(self):
        self.assertEqual(to_cpp("precicec_action_writeVectorData"), "actionWriteVectorData")


if __name__ == "__main__":
    unittest.main()