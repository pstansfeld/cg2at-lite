"""
A bond of one molecule type built through a six-membered ring of another (a phospholipid head group through the
anchor glucose of a lipoteichoic acid) is moved out past the ring's edge in the merged system. Molecule types are
fitted and minimised on their own, so unthread_rings, which looks within one type, cannot see it, and no
minimisation pulls it out. No GROMACS needed.

Run from the repository root with:  python -m unittest discover tests
"""

import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TMP = tempfile.mkdtemp(prefix='cg2at_foreign_ring_')
FRAG = os.path.join(ROOT, 'src', 'cg2at_lite', 'fragments', 'martini_3-0_charmm36', 'non_protein')
RING = ('C36', 'C37', 'C38', 'C39', 'C41', 'O5')      # LT05 anchor glucose (beads S1A, S1B, S1C)
BOND = ('C11', 'O12')                                   # POPE ethanolamine C - phosphate O


def tearDownModule():
    shutil.rmtree(TMP, ignore_errors=True)


def read_fragment(resname):
    atoms = []
    with open(os.path.join(FRAG, resname, resname + '.pdb')) as f:
        for line in f:
            if line.startswith(('ATOM', 'HETATM')):
                atoms.append((line[12:16].strip(), np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    return atoms


def write_pdb(path, molecules, box=80.0):
    with open(path, 'w') as f:
        f.write('CRYST1%9.3f%9.3f%9.3f  90.00  90.00  90.00 P 1           1\n' % (box, box, box))
        n = 1
        for resid, (resname, atoms) in enumerate(molecules, start=1):
            for name, x in atoms:
                f.write('ATOM  %5d %-4s %-4s %4d    %8.3f%8.3f%8.3f  1.00  0.00\n' % (n, name, resname, resid, x[0], x[1], x[2]))
                n += 1
        f.write('END\n')


def read_pdb(path):
    out = {}
    with open(path) as f:
        for line in f:
            if line.startswith(('ATOM', 'HETATM')):
                out[(line[17:21].strip(), line[12:16].strip())] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return out


def rotation_onto(u, v):
    u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
    w, c = np.cross(u, v), np.dot(u, v)
    if np.linalg.norm(w) < 1e-9:
        return np.eye(3) if c > 0 else -np.eye(3)
    k = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    return np.eye(3) + k + k.dot(k) / (1 + c)


class TestForeignRingThreading(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # g_var reads the command line when it is first imported
        os.chdir(TMP)
        sys.argv = ['cg2at', '-c', 'x.gro', '-fg', 'martini_3-0_charmm36']
        sys.path.insert(0, os.path.join(ROOT, 'src'))
        from cg2at_lite.bin import gen, at_mod, g_var
        cls.at_mod = at_mod
        g_var.np_directories = [[FRAG + '/']]
        g_var.np_residues = ['LT05', 'POPE']
        for res in g_var.np_residues:
            gen.get_fragment_topology(res, gen.fragment_location(res), ring_groups=True)
            g_var.res_top[res].setdefault('atom_masses', {})

        # LT05 in the middle of the box; POPE turned so its C11-O12 bond runs along the ring normal through the
        # ring centre
        lta = read_fragment('LT05')
        centre_shift = np.array([40.0, 40.0, 40.0]) - np.mean([x for _, x in lta], axis=0)
        lta = [(n, x + centre_shift) for n, x in lta]
        P = np.array([dict(lta)[n] for n in RING])
        cls.centre = P.mean(axis=0)
        cls.normal = np.linalg.svd(P - cls.centre)[2][2]
        pope = read_fragment('POPE')
        pos = dict(pope)
        rot = rotation_onto(pos[BOND[1]] - pos[BOND[0]], cls.normal)
        mid = (pos[BOND[0]] + pos[BOND[1]]) / 2
        pope = [(n, (x - mid).dot(rot.T) + cls.centre) for n, x in pope]
        cls.pdb = os.path.join(TMP, 'merged.pdb')
        write_pdb(cls.pdb, [('LT05', lta), ('POPE', pope)])
        cls.before = read_pdb(cls.pdb)
        cls.found = at_mod.unthread_foreign_rings(cls.pdb)
        cls.after = read_pdb(cls.pdb)

    @classmethod
    def tearDownClass(cls):
        # drop the package so another test module importing it reads its own command line
        for name in [m for m in sys.modules if m == 'cg2at_lite' or m.startswith('cg2at_lite.')]:
            del sys.modules[name]
        os.chdir(ROOT)

    def test_threaded_bond_found(self):
        self.assertGreaterEqual(self.found, 1)

    def test_bond_now_clear_of_ring(self):
        P = np.array([self.after[('LT05', n)] for n in RING])
        A, B = self.after[('POPE', BOND[0])], self.after[('POPE', BOND[1])]
        self.assertIsNone(self.at_mod.ring_crossing(P, A, B))
        self.assertEqual(self.at_mod.unthread_foreign_rings(self.pdb), 0)

    def test_ring_and_rest_of_lipid_stay(self):
        for key, x in self.before.items():
            if key[0] == 'LT05':
                np.testing.assert_allclose(self.after[key], x, atol=1e-3)
        moved = [key for key, x in self.before.items() if np.linalg.norm(self.after[key] - x) > 1e-3]
        self.assertLess(len(moved), 20)

    def test_clear_bond_is_left_alone(self):
        P = np.array([self.before[('LT05', n)] for n in RING])
        far = self.centre + 5.0 * np.cross(self.normal, [1.0, 0, 0])
        self.assertIsNone(self.at_mod.ring_crossing(P, far, far + self.normal * 1.5))


if __name__ == '__main__':
    unittest.main()
