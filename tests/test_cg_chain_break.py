"""Residues missing from an experimental structure leave a chain break, not a bond across the gap.

martinize2 ends the molecule at the gap and restarts the residue numbering there, but after CG
equilibration the two unbonded ends can lie within the 6 A that CG2AT used to join BB beads.
CG2AT then built one chain and bonded the residues either side of the gap (7AKY: the retinal
lysine 204 is missing and SER 203 C was bonded to ASN 205 N). No GROMACS needed.

Run from the repository root with:  python -m unittest discover tests
"""

import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TMP = tempfile.mkdtemp(prefix='cg2at_break_')

GRO = '''gap
    5
  201VAL     BB    1   0.000   0.000   0.000
  202SER     BB    2   0.350   0.000   0.000
    1ASN     BB    3   0.830   0.000   0.000
    2ILE     BB    4   1.180   0.000   0.000
    1W        W    5   2.000   2.000   2.000
   3.00000   3.00000   3.00000
'''
CG_INPUT = '''CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1           1
ATOM      1  BB  VAL     0       0.000   0.000   0.000  1.00  0.00
ATOM      2  BB  SER     1       3.500   0.000   0.000  1.00  0.00
ATOM      3  BB  ASN     2       8.300   0.000   0.000  1.00  0.00
ATOM      4  BB  ILE     3      11.800   0.000   0.000  1.00  0.00
ATOM      5  W    W      4      20.000  20.000  20.000  1.00  0.00
'''


def tearDownModule():
    shutil.rmtree(TMP, ignore_errors=True)


class TestCGChainBreak(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # g_var reads the command line when it is first imported
        os.chdir(TMP)
        sys.argv = ['cg2at', '-c', 'cg.gro', '-fg', 'martini_3-0_charmm36']
        sys.path.insert(0, os.path.join(ROOT, 'src'))
        from cg2at_lite.bin import at_mod, g_var, read_in
        cls.at_mod, cls.g_var, cls.read_in = at_mod, g_var, read_in

    @classmethod
    def tearDownClass(cls):
        # drop the package so another test module importing it reads its own command line
        for name in [m for m in sys.modules if m == 'cg2at_lite' or m.startswith('cg2at_lite.')]:
            del sys.modules[name]
        os.chdir(ROOT)

    def setUp(self):
        self.saved = dict(self.g_var.cg_input_resid)
        self.saved_dir = self.g_var.input_directory

    def tearDown(self):
        self.g_var.cg_input_resid = self.saved
        self.g_var.input_directory = self.saved_dir

    def brk(self, resids, distance):
        self.g_var.cg_input_resid = dict(enumerate(resids))
        return self.at_mod.cg_chain_break(0, 1, np.zeros(3), np.array([distance, 0.0, 0.0]))

    def test_restart_at_gap_breaks(self):
        # martinize2 restarts the numbering of the next molecule; ends 4.9 A apart (7AKY)
        self.assertTrue(self.brk([202, 1], 4.86))

    def test_jump_at_gap_breaks(self):
        # author numbering kept (-resid input): 203 -> 205 across a missing residue
        self.assertTrue(self.brk([203, 205], 5.2))

    def test_consecutive_stays_joined(self):
        self.assertFalse(self.brk([202, 203], 4.04))
        self.assertFalse(self.brk([202, 203], 5.5))

    def test_bonded_jump_stays_joined(self):
        # fusion protein numbered with a jump (receptor 230 -> BRIL 1001) is still bonded
        self.assertFalse(self.brk([230, 1001], 3.6))

    def test_number_wrap_stays_joined(self):
        self.assertFalse(self.brk([9999, 0], 3.5))
        self.assertFalse(self.brk([99999, 0], 3.5))

    def test_unknown_numbers_leave_distance_rule(self):
        self.g_var.cg_input_resid = {}
        self.assertFalse(self.at_mod.cg_chain_break(0, 1, np.zeros(3), np.array([5.0, 0.0, 0.0])))

    def test_input_numbers_read_from_original_file(self):
        d = tempfile.mkdtemp(dir=TMP)
        with open(os.path.join(d, 'cg.gro'), 'w') as f:
            f.write(GRO)
        self.g_var.input_directory = d + os.sep
        numbers = self.read_in.input_residue_numbers(CG_INPUT.splitlines(True))
        self.assertEqual(numbers, [201, 202, 1, 2, 1])
        # a file that does not match atom for atom is ignored
        self.assertIsNone(self.read_in.input_residue_numbers(CG_INPUT.splitlines(True)[:-1]))


if __name__ == '__main__':
    unittest.main()
