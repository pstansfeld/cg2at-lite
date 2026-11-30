"""
The minimised merged system is written with every molecule whole: minimisation writes its coordinates wrapped
atom by atom, which left a long molecule such as LT20 split across the box edges in
MIN/merged_cg2at_de_novo_minimised.pdb (the file the ring check, the NVT and the final structure read).
mdrun now writes a .gro and trjconv -pbc mol writes the .pdb from it. A peptidoglycan layer is bonded across the
box (periodic-molecules = yes) and has no whole form, so that system is still written directly by mdrun.
GROMACS is not run: the commands are recorded. No GROMACS needed.

Run from the repository root with:  python -m unittest discover tests
"""

import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TMP = tempfile.mkdtemp(prefix='cg2at_minpbc_')


def tearDownModule():
    shutil.rmtree(TMP, ignore_errors=True)


class TestMergedMinimisePBC(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # g_var reads the command line when it is first imported
        os.chdir(TMP)
        sys.argv = ['cg2at', '-c', 'x.gro', '-fg', 'martini_3-0_charmm36']
        sys.path.insert(0, os.path.join(ROOT, 'src'))
        from cg2at_lite.bin import gro, g_var
        cls.gro, cls.g_var = gro, g_var
        os.makedirs(os.path.join(TMP, 'MERGED', 'MIN'), exist_ok=True)

    @classmethod
    def tearDownClass(cls):
        # drop the package so another test module importing it reads its own command line
        for name in [m for m in sys.modules if m == 'cg2at_lite' or m.startswith('cg2at_lite.')]:
            del sys.modules[name]
        os.chdir(ROOT)

    def run_minimise(self, pg_residues):
        commands = []
        self.g_var.working_dir = TMP + '/'
        self.g_var.args.gmx = 'gmx'
        with patch.object(self.g_var, 'pg_residues', pg_residues, create=True), \
             patch.object(self.gro, 'gromacs', side_effect=lambda gro: commands.append(gro[0]) or (0, False)), \
             patch.object(self.gro, 'require_output'):
            self.gro.minimise_merged_pdbs('_de_novo')
        os.chdir(TMP)
        return [self.gro._split_gromacs_command(command) for command in commands]

    def test_molecules_made_whole_after_minimisation(self):
        commands = self.run_minimise([])
        self.assertEqual([args[1] for args, _ in commands], ['grompp', 'mdrun', 'trjconv'])
        mdrun, _ = commands[1]
        self.assertEqual(mdrun[mdrun.index('-c') + 1], 'merged_cg2at_de_novo_minimised.gro')
        trjconv, stdin = commands[2]
        self.assertEqual(trjconv[trjconv.index('-s') + 1], 'merged_cg2at_de_novo_minimised.tpr')
        self.assertEqual(trjconv[trjconv.index('-f') + 1], 'merged_cg2at_de_novo_minimised.gro')
        self.assertEqual(trjconv[trjconv.index('-pbc') + 1], 'mol')
        self.assertEqual(trjconv[trjconv.index('-o') + 1], 'merged_cg2at_de_novo_minimised.pdb')
        # the whole system is written
        self.assertEqual(stdin, '0')

    def test_periodic_peptidoglycan_written_as_minimised(self):
        commands = self.run_minimise(['PGL'])
        self.assertEqual([args[1] for args, _ in commands], ['grompp', 'mdrun'])
        mdrun, _ = commands[1]
        self.assertEqual(mdrun[mdrun.index('-c') + 1], 'merged_cg2at_de_novo_minimised.pdb')


if __name__ == '__main__':
    unittest.main()
