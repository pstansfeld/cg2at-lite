"""An atomistic input divided into chains differently from the CG protein is still used in full.

Input chains are found by C-N distance (> 3.5 A), CG chains by the CG beads. Where the two ends at missing residues are
close, the input has one chain and the CG two: 'Cannot find a match for user supplied chain: 0', then KeyError in
apply_rotations_to_chains, since the chain groups were numbered by the input's chains (22RE, 10VS, 22QX, 35FC and
others). The unmatched chain's cysteine pairs were also asked about at the terminal, for ever without one.
No GROMACS needed.

Run from the repository root with:  python -m unittest discover tests
"""

import contextlib
import io
import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TMP = tempfile.mkdtemp(prefix='cg2at_divide_')
NAMES = {'A': 'ALA', 'G': 'GLY', 'L': 'LEU', 'K': 'LYS', 'S': 'SER', 'C': 'CYS', 'V': 'VAL', 'E': 'GLU'}


def helix(i):
    return np.array([2.3 * np.cos(np.radians(100 * i)), 2.3 * np.sin(np.radians(100 * i)), 1.5 * i])


def residues(sequence, first=1, numbers=None, offset=0, sg=None):
    """raw input chain: {residue number: {atom number: atom}}, a backbone atom per residue and SG for cysteines"""
    chain, n = {}, 0
    for i, letter in enumerate(sequence):
        number = numbers[i] if numbers else first + i
        atoms = [('CA', helix(offset + i), 12.0)]
        if letter == 'C':
            atoms.append(('SG', np.array((sg or {}).get(i, helix(offset + i) + 1.8)), 0))
        chain[number] = {}
        for name, coord, mass in atoms:
            n += 1
            chain[number][n] = {'coord': np.array(coord, dtype=float), 'atom': name, 'res_type': NAMES[letter],
                                'frag_mass': mass, 'resid': number}
    return chain


class TestInputChainDivision(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        os.chdir(TMP)
        sys.argv = ['cg2at', '-c', 'x.gro', '-fg', 'martini_3-0_charmm36']
        sys.path.insert(0, os.path.join(ROOT, 'src'))
        from cg2at_lite.bin import at_mod_p, g_var
        from cg2at_lite.bin.exceptions import InputError
        cls.p, cls.g, cls.InputError = at_mod_p, g_var, InputError

    @classmethod
    def tearDownClass(cls):
        for name in [m for m in sys.modules if m == 'cg2at_lite' or m.startswith('cg2at_lite.')]:
            del sys.modules[name]
        os.chdir(ROOT)
        shutil.rmtree(TMP, ignore_errors=True)

    def load(self, raw, cg, groups=None):
        g = self.g
        g.atomistic_protein_input_raw = dict(enumerate(raw))
        g.chain_count = len(raw)
        g.atomistic_protein_input_aligned, g.cg_chain_group, g.skip_disul, g.user_cys_bond = {}, {}, {}, {}
        g.seq_cg = {'PROTEIN': {i: list(s) for i, s in enumerate(cg)}}
        g.seq_at = {}
        g.group_chains = groups
        g.user_at_input = True
        for name in NAMES.values():
            g.res_top.setdefault(name, {}).setdefault('ATOMS', ['N', 'CA', 'C', 'O'])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.p.check_sequence()
            self.p.align_chain_sequence('PROTEIN')
        return out.getvalue()

    def parts(self):
        return {c: list(v) for c, v in self.g.atomistic_protein_input_aligned.items()}

    def test_joined_chain_is_divided_as_the_cg(self):
        # numbering jumps from 5 to 9 but the ends are close, so the input has one chain
        out = self.load([residues('AGLKSVVEKLG', numbers=[1, 2, 3, 4, 5, 9, 10, 11, 12, 13, 14]), residues('KKLSA')],
                        ['AGLKS', 'VVEKLG', 'KKLSA'])
        self.assertEqual(self.parts(), {0: ['0:5'], 1: ['0:6'], 2: ['0:5']})
        self.assertNotIn('Cannot find a match', out)
        self.assertEqual(list(self.g.atomistic_protein_input_raw[1]), [9, 10, 11, 12, 13, 14])

    def test_copies_keep_their_own_chains(self):
        # the first copy is joined, the second is not: each piece goes to its own copy
        self.load([residues('AGLKSVVEKLG', offset=0), residues('AGLKS', offset=50), residues('VVEKLG', offset=60)],
                  ['AGLKS', 'VVEKLG', 'AGLKS', 'VVEKLG'])
        aligned = self.g.atomistic_protein_input_aligned
        z = [next(iter(aligned[c][p].values()))for c in range(4) for p in aligned[c]]
        self.assertEqual([round(next(iter(r.values()))['coord'][2], 1) for r in z], [0.0, 7.5, 75.0, 90.0])

    def test_input_divisions_inside_a_cg_chain_are_kept(self):
        self.load([residues('AGLKSVVEKLG'), residues('KKL'), residues('SAGE')], ['AGLKS', 'VVEKLG', 'KKLSAGE'])
        self.assertEqual(self.parts(), {0: ['0:5'], 1: ['0:6'], 2: ['0:3', '3:7']})

    def test_part_of_the_protein_is_divided_at_its_numbering(self):
        # the input lacks a chain, so it is not the CG's residues in order
        self.load([residues('AGLKSVVEKLG', numbers=[1, 2, 3, 4, 5, 9, 10, 11, 12, 13, 14])], ['KKLSA', 'AGLKS', 'VVEKLG'])
        self.assertEqual(self.parts(), {1: ['0:5'], 2: ['0:6']})

    def test_a_chain_that_is_not_in_the_cg_is_still_reported(self):
        out = self.load([residues('AGLKS'), residues('EEEEEE')], ['AGLKS', 'VVEKLG'])
        self.assertIn('Cannot find a match for user supplied chain: 1', out)
        self.assertEqual(self.parts(), {0: ['0:5']})

    def test_matching_input_is_untouched(self):
        raw = [residues('AGLKS'), residues('VVEKLG')]
        out = self.load(raw, ['AGLKS', 'VVEKLG'])
        self.assertIs(self.g.atomistic_protein_input_raw[0], raw[0])
        self.assertNotIn('divided', out)

    def align(self):
        """align_user_chains' steps on CG backbones that are the input turned and moved"""
        g, turn = self.g, np.array([[0., -1, 0], [1, 0, 0], [0, 0, 1]])
        move = lambda x: turn.dot(x) + np.array([5., 6, 7])
        g.backbone_coords, novo = {}, {}
        for chain in g.seq_cg['PROTEIN']:
            parts = g.atomistic_protein_input_aligned.get(chain, {})
            atoms = {r: res for part in parts.values() for r, res in part.items()}
            g.backbone_coords[chain], novo[chain] = [], {}
            for i, letter in enumerate(g.seq_cg['PROTEIN'][chain]):
                x = move(next(iter(atoms[i].values()))['coord']) if i in atoms else helix(i) + 100
                g.backbone_coords[chain].append(np.append(x, 1))
                novo[chain][i] = {1: {'coord': x.copy(), 'atom': 'CA', 'res_type': NAMES[letter], 'frag_mass': 12.0}}
        centered, com = self.p.center_atomistic()
        at, cg = self.p.rotate_protein_monomers(centered, novo, com)
        done = self.p.apply_rotations_to_chains(novo, centered, at, cg, com)
        return max(np.linalg.norm(done[c][r][min(done[c][r])]['coord'] - novo[c][r][1]['coord']) for c in novo for r in novo[c])

    def test_fewer_input_chains_than_cg_chains(self):
        # the last CG chain had no group: KeyError
        for groups in (None, 'all'):
            self.load([residues('VVEKLG')], ['AGLKS', 'VVEKLG'], groups)
            self.assertLess(self.align(), 0.01, groups)

    def test_chain_left_out_of_the_given_groups(self):
        # chain 1 is in no group, and 1 is also the number of the second group
        chains = ['AGLKS', 'VVEKLG', 'KKLSA', 'GEVAL']
        self.load([residues(s, offset=20 * i) for i, s in enumerate(chains)], chains, {0: 0, 2: 1, 3: 1})
        self.assertEqual(len(set(self.g.group_chains.values())), 3)
        self.assertEqual(self.g.group_chains[2], self.g.group_chains[3])
        self.assertLess(self.align(), 0.01)

    def test_given_groups(self):
        # -group 0,2 1: always stopped with 'Failed to parse chain sorting'
        chains = ['AGLKS', 'VVEKLG', 'KKLSA']
        self.load([residues(s, offset=20 * i) for i, s in enumerate(chains)], chains, {0: 0, 2: 0, 1: 1})
        self.assertEqual(self.g.group_chains, {0: 0, 2: 0, 1: 1})
        self.assertLess(self.align(), 0.01)
        # the group numbers need not be chain numbers
        self.load([residues(s, offset=20 * i) for i, s in enumerate(chains)], chains, {0: 7, 2: 7, 1: 9})
        self.assertLess(self.align(), 0.01)
        with self.assertRaises(self.InputError):
            self.load([residues('AGLKS')], ['AGLKS'], {0: 0, 4: 0})

    def test_group_chain_is_a_group_per_cg_chain(self):
        # chain 0 has a gap, so input chains 0 and 1 are both in it: chain 1 was put in chain 0's group
        self.load([residues('KKL'), residues('AGE', offset=5), residues('VVEKLG', offset=20)], ['KKLSAGE', 'VVEKLG'], 'chain')
        self.assertEqual(self.g.group_chains, {0: 0, 1: 1})

    def test_sequence_summary_with_an_unmatched_chain(self):
        from cg2at_lite.bin import gen
        self.load([residues('AGLKS'), residues('EEEEEE')], ['AGLKS', 'VVEKLG'])
        self.assertIn('AT chain: 1 -> not in the CG protein', gen.print_sequence_info('PROTEIN'))

    def test_disulphides_come_from_the_input(self):
        s = 'AGCLKSVVECKLG'
        for distance, bonded in ((2.03, True), (3.6, False)):
            self.load([residues(s, sg={2: (0, 0, 0), 9: (distance, 0, 0)})], [s])
            with contextlib.redirect_stdout(io.StringIO()), mock.patch('builtins.input', side_effect=AssertionError('asked')):
                self.assertIs(self.p.ask_if_disulphide(0, 2, 9), bonded)

    def test_no_terminal_is_an_error_not_a_loop(self):
        self.load([residues('AGLKS')], ['AGLKS', 'AGCLKSVVECKLG'])
        with mock.patch('builtins.input', side_effect=EOFError), self.assertRaises(self.InputError):
            self.p.ask_if_disulphide(1, 2, 9)


if __name__ == '__main__':
    unittest.main()
