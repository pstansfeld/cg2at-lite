"""CG2AT's own protein files are divided into chains as the CG protein is, not by distance.

final_cg2at_aligned.pdb (and _de_novo, PROTEIN_aligned_merged.pdb) carry no chain IDs or TER records. Reading them
found chains by C-N distance (> 3.5 A), but the two ends at a chain break can end up closer than that after
fitting: 7AKY (gap after residue 202, ends 4.0 A apart in the input) was read as one chain in one run of three,
and write_RMSD stopped with KeyError: 1. No GROMACS needed.

Run from the repository root with:  python -m unittest discover tests
"""

import os
import shutil
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TMP = tempfile.mkdtemp(prefix='cg2at_chains_')

BACKBONE = (('N', -1.2, 0.5), ('CA', 0.0, 0.0), ('C', 1.2, 0.5), ('O', 1.2, 1.7))


def pdb(residues):
    """residues: [(number, x of CA)] written as ALA backbones in one file, CG2AT style (no chain ID, no TER)."""
    lines, n = [], 0
    for number, x in residues:
        for name, dx, y in BACKBONE:
            n += 1
            lines.append('ATOM  {:5d} {:<4} ALA  {:4d}    {:8.3f}{:8.3f}{:8.3f}  1.00  0.00\n'.format(
                n, name if len(name) == 4 else ' ' + name, number, x + dx, y, 0.0))
    return ''.join(lines) + 'END\n'


def chain(numbers, start):
    """consecutive residues 3.8 A apart (C of one to N of the next: 1.4 A)"""
    return [(r, start + 3.8 * i) for i, r in enumerate(numbers)]


class TestReadChainsFromCG(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # g_var reads the command line when it is first imported
        os.chdir(TMP)
        sys.argv = ['cg2at', '-c', 'x.gro', '-fg', 'martini_3-0_charmm36']
        sys.path.insert(0, os.path.join(ROOT, 'src'))
        from cg2at_lite.bin import g_var, read_in
        from cg2at_lite.bin.exceptions import InputError
        cls.g_var, cls.read_in, cls.InputError = g_var, read_in, InputError
        cls.saved = (dict(g_var.res_top), list(g_var.p_residues))
        g_var.res_top['ALA'] = {'CONNECT': {'atoms': {'N': -1, 'C': 1}}, 'ATOMS': ['N', 'CA', 'C', 'O'],
                                'atom_masses': {'N': 14.0, 'CA': 12.0, 'C': 12.0, 'O': 16.0}}
        if 'ALA' not in g_var.p_residues:
            g_var.p_residues.append('ALA')
        cls.saved_box = getattr(g_var, 'r_b_vec', None)
        # read_in_atomistic works from g_var.start_dir: another module's import may have left its own (removed) one
        cls.saved_start = g_var.start_dir
        g_var.start_dir = TMP + os.sep
        g_var.r_b_vec = [[100.0, 0.0, 0.0], [0.0, 100.0, 0.0], [0.0, 0.0, 100.0]]   # PBC check of far atoms

    @classmethod
    def tearDownClass(cls):
        cls.g_var.res_top.clear()
        cls.g_var.res_top.update(cls.saved[0])
        cls.g_var.p_residues[:] = cls.saved[1]
        cls.g_var.start_dir = cls.saved_start
        if cls.saved_box is None:
            del cls.g_var.r_b_vec
        else:
            cls.g_var.r_b_vec = cls.saved_box
        # drop the package so another test module importing it reads its own command line
        for name in [m for m in sys.modules if m == 'cg2at_lite' or m.startswith('cg2at_lite.')]:
            del sys.modules[name]
        os.chdir(ROOT)
        shutil.rmtree(TMP, ignore_errors=True)

    def read(self, residues, lengths=None):
        path = os.path.join(TMP, 'protein.pdb')
        with open(path, 'w') as f:
            f.write(pdb(residues))
        atoms, count = self.read_in.read_in_atomistic(path, lengths)
        return [list(atoms[c]) for c in sorted(atoms)], count

    def test_close_ends_are_two_chains_by_cg(self):
        # numbering restarts at the gap (martinize2); the ends 3.0 A apart after fitting (C at x+1.2, N at x-1.2)
        first = chain([201, 202, 203], 0.0)
        second = chain([1, 2], first[-1][1] + 1.2 + 3.0 + 1.2)
        self.assertEqual(self.read(first + second)[1], 1)           # by distance: one chain (the crash)
        residues, count = self.read(first + second, [3, 2])
        self.assertEqual(count, 2)
        self.assertEqual(residues, [[201, 202, 203], [1, 2]])

    def test_same_numbers_either_side_are_not_merged(self):
        # both chains numbered from 1: by distance their residues would share keys
        first = chain([1, 2, 3], 0.0)
        second = chain([1, 2, 3], first[-1][1] + 5.4)
        self.assertEqual(self.read(first + second, [3, 3])[0], [[1, 2, 3], [1, 2, 3]])

    def test_far_ends_agree_either_way(self):
        first = chain([201, 202], 0.0)
        second = chain([1, 2, 3], first[-1][1] + 9.0)
        self.assertEqual(self.read(first + second)[0], self.read(first + second, [2, 3])[0])

    def test_single_chain(self):
        self.assertEqual(self.read(chain([5, 6, 7, 8], 0.0), [4]), ([[5, 6, 7, 8]], 1))

    def test_residue_count_mismatch_is_an_input_error(self):
        residues = chain([201, 202, 203], 0.0) + chain([1, 2], 20.0)
        with self.assertRaises(self.InputError):
            self.read(residues, [3, 3])
        with self.assertRaises(self.InputError):
            self.read(residues, [2, 2])


if __name__ == '__main__':
    unittest.main()
