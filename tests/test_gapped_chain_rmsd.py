"""A protein chain with a gap in the atomistic input is still checked against the whole CG chain.

read_in_atomistic starts a new chain at any C-N gap over 3.5 A. The aligned system keeps the input's
gap, so reading CG2AT's own output back split one CG chain in two and the RMSD check stopped the run
("CG residues: 222, AT residues: 202"). The pieces are now merged back by residue count. No GROMACS needed.

Run from the repository root with:  python -m unittest discover tests
"""

import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TMP = tempfile.mkdtemp(prefix='cg2at_gap_')


def tearDownModule():
    shutil.rmtree(TMP, ignore_errors=True)


def residues(first, n, offset=0.0):
    """n ALA residues with a single CA, 3.8 A apart along x, numbered from first."""
    return {first + i: {first + i: {'coord': np.array([offset + 3.8 * i, 0.0, 0.0]), 'atom': 'CA',
                                    'res_type': 'ALA', 'frag_mass': 1, 'resid': first + i}}
            for i in range(n)}


class TestGappedChainRMSD(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # g_var reads the command line when it is first imported
        os.chdir(TMP)
        sys.argv = ['cg2at', '-c', 'x.gro', '-fg', 'martini_3-0_charmm36']
        sys.path.insert(0, os.path.join(ROOT, 'src'))
        from cg2at_lite.bin import at_mod_p, g_var
        from cg2at_lite.bin.exceptions import InputError
        cls.at_mod_p, cls.g_var, cls.InputError = at_mod_p, g_var, InputError

    @classmethod
    def tearDownClass(cls):
        # drop the package so another test module importing it reads its own command line
        for name in [m for m in sys.modules if m == 'cg2at_lite' or m.startswith('cg2at_lite.')]:
            del sys.modules[name]
        os.chdir(ROOT)

    def test_pieces_merged_into_cg_chains(self):
        # CG chain 0 (5 residues) read back as 3 + 2, then CG chain 1 (4 residues) whole
        read = {0: residues(1, 3), 1: residues(4, 2), 2: residues(1, 4)}
        out = self.at_mod_p.regroup_by_cg_chains(read, [5, 4])
        self.assertEqual(sorted(out), [0, 1])
        self.assertEqual(list(out[0]), [1, 2, 3, 4, 5])
        self.assertEqual(list(out[1]), [1, 2, 3, 4])

    def test_matching_chains_unchanged(self):
        read = {0: residues(1, 5), 1: residues(1, 4)}
        self.assertIs(self.at_mod_p.regroup_by_cg_chains(read, [5, 4]), read)

    def test_different_residue_count_unchanged(self):
        # a real mismatch is left for the caller to report
        read = {0: residues(1, 3), 1: residues(4, 1)}
        self.assertIs(self.at_mod_p.regroup_by_cg_chains(read, [5]), read)

    def test_repeated_residue_key_unchanged(self):
        # merging must not drop residues that share a number
        read = {0: residues(1, 3), 1: residues(3, 2)}
        self.assertIs(self.at_mod_p.regroup_by_cg_chains(read, [5]), read)

    def test_de_novo_rmsd_of_gapped_chain(self):
        g_var = self.g_var
        saved = (g_var.system, g_var.backbone_coords, g_var.res_top)
        try:
            g_var.system = {'PROTEIN': 1}
            g_var.res_top = {'ALA': {'ATOMS': ['CA']}}
            # 7 residues with a 6 A gap after the fourth
            whole = {**residues(1, 4), **residues(5, 3, offset=3.8 * 3 + 6.0)}
            g_var.backbone_coords = {0: [list(r[k]['coord']) for r in whole.values() for k in r]}
            split = {0: residues(1, 4), 1: residues(5, 3, offset=3.8 * 3 + 6.0)}
            rmsd = self.at_mod_p.RMSD_measure_de_novo(split)
            self.assertAlmostEqual(rmsd[0], 0.0, places=3)
            # a chain genuinely short of residues still stops the run
            with self.assertRaises(self.InputError):
                self.at_mod_p.RMSD_measure_de_novo({0: residues(1, 4)})
        finally:
            g_var.system, g_var.backbone_coords, g_var.res_top = saved


if __name__ == '__main__':
    unittest.main()
