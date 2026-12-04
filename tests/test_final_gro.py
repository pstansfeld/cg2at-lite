"""
The final structures are written as .gro as well as .pdb (FINAL/final_cg2at_de_novo.gro, final_cg2at_aligned.gro):
GROMACS writes residue names of at most four characters to a PDB file (TOCL2 becomes TOCL), while a .gro holds five.
trjconv takes the names from the merged minimisation's run input and the coordinates from the final PDB.
The command test needs no GROMACS; the end-to-end test runs gmx and is skipped without it.

Run from the repository root with:  python -m unittest discover tests
"""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TMP = tempfile.mkdtemp(prefix='cg2at_finalgro_')
GMX = shutil.which('gmx')

TOPOLOGY = '''[ defaults ]
1 1 no 1.0 1.0
[ atomtypes ]
X 12.0 0.0 A 0.3 0.1
[ moleculetype ]
TOCL2 1
[ atoms ]
1 X 1 TOCL2 P1 1 0.0
2 X 1 TOCL2 P2 1 0.0
[ bonds ]
1 2 1 0.3 1000
[ system ]
test
[ molecules ]
TOCL2 2
'''

GRO = '''test
    4
    1TOCL2   P1    1   1.000   1.000   1.000
    1TOCL2   P2    2   1.300   1.000   1.000
    2TOCL2   P1    3   2.000   2.000   2.000
    2TOCL2   P2    4   2.300   2.000   2.000
   4.00000   4.00000   4.00000
'''


def tearDownModule():
    shutil.rmtree(TMP, ignore_errors=True)


class TestFinalGro(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # g_var reads the command line when it is first imported
        os.chdir(TMP)
        sys.argv = ['cg2at', '-c', 'x.gro', '-fg', 'martini_3-0_charmm36']
        sys.path.insert(0, os.path.join(ROOT, 'src'))
        from cg2at_lite.bin import gro, g_var
        cls.gro, cls.g_var = gro, g_var

    @classmethod
    def tearDownClass(cls):
        # drop the package so another test module importing it reads its own command line
        for name in [m for m in sys.modules if m == 'cg2at_lite' or m.startswith('cg2at_lite.')]:
            del sys.modules[name]
        os.chdir(ROOT)

    def setUp(self):
        self.dir = tempfile.mkdtemp(dir=TMP)
        os.makedirs(os.path.join(self.dir, 'MERGED', 'MIN'))
        os.makedirs(os.path.join(self.dir, 'FINAL'))
        self.g_var.merged_directory = os.path.join(self.dir, 'MERGED', '')
        self.g_var.final_dir = os.path.join(self.dir, 'FINAL', '')
        self.tpr = self.g_var.merged_directory+'MIN/merged_cg2at_de_novo_minimised.tpr'
        self.pdb = self.g_var.final_dir+'final_cg2at_de_novo.pdb'
        os.chdir(self.dir)

    def test_trjconv_names_from_minimisation_run_input(self):
        open(self.tpr, 'w').close()
        open(self.pdb, 'w').close()
        commands = []
        self.g_var.args.gmx = 'gmx'
        with patch.object(self.gro, 'gromacs', side_effect=lambda gro: commands.append(gro) or (0, False)):
            self.gro.write_final_gro(self.pdb)
        self.assertEqual(len(commands), 1)
        (args, stdin), output = self.gro._split_gromacs_command(commands[0][0]), commands[0][1]
        self.assertEqual(args[1], 'trjconv')
        self.assertEqual(args[args.index('-s') + 1], self.tpr)
        self.assertEqual(args[args.index('-f') + 1], self.pdb)
        self.assertEqual(args[args.index('-o') + 1], self.g_var.final_dir+'final_cg2at_de_novo.gro')
        self.assertEqual(output, self.g_var.final_dir+'final_cg2at_de_novo.gro')
        self.assertEqual(stdin, '0')
        self.assertFalse(self.g_var.gromacs_may_fail)

    def test_nothing_without_run_input(self):
        open(self.pdb, 'w').close()
        with patch.object(self.gro, 'gromacs') as gromacs:
            self.assertIsNone(self.gro.write_final_gro(self.pdb))
        gromacs.assert_not_called()

    @unittest.skipIf(GMX is None, 'GROMACS (gmx) is not installed')
    def test_five_character_residue_names_kept(self):
        self.g_var.args.gmx = GMX
        with open('topol.top', 'w') as f:
            f.write(TOPOLOGY)
        with open('conf.gro', 'w') as f:
            f.write(GRO)
        with open('em.mdp', 'w') as f:
            f.write('integrator = steep\nnsteps = 0\ncutoff-scheme = Verlet\nrcoulomb = 1.0\nrvdw = 1.0\n')
        run = lambda *args: subprocess.run([GMX, *args], capture_output=True, check=True)
        run('grompp', '-f', 'em.mdp', '-c', 'conf.gro', '-p', 'topol.top', '-o', self.tpr, '-maxwarn', '5')
        run('editconf', '-f', 'conf.gro', '-o', self.pdb)
        with open(self.pdb) as f:
            # GROMACS cuts the residue name to four characters in the PDB file
            self.assertEqual({line[17:21].strip() for line in f if line.startswith('ATOM')}, {'TOCL'})

        final_gro = self.gro.write_final_gro(self.pdb)

        with open(final_gro) as f:
            lines = f.read().splitlines()
        atoms = lines[2:-1]
        self.assertEqual([line[5:10] for line in atoms], ['TOCL2']*4)
        self.assertEqual([line[10:15].strip() for line in atoms], ['P1', 'P2', 'P1', 'P2'])
        self.assertEqual([float(line[20:28]) for line in atoms], [1.0, 1.3, 2.0, 2.3])
        self.assertEqual(lines[-1].split(), ['4.00000', '4.00000', '4.00000'])


if __name__ == '__main__':
    unittest.main()
