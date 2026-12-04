"""
CG virtual sites have no weight in the rigid fit of a fragment group. A fragment bead holding only
hydrogens stands for a virtual site (the sugar ring centres of KLA, the S1V/S2V/NVnn of LTA); its atoms are
not where the virtual site is, so the group's translation and rotation come from its real beads alone and
the virtual-site bead may be anywhere, or absent from the CG input. Here each ring group of KLA, at its
fragment geometry moved to a new place and orientation, is fitted to its real beads' centres with its
virtual site moved 5 A off or left out; the atoms must come back exactly where the moved fragment has them.
A fragment may also give the virtual site an empty [ bead ] section (its hydrogen listed under a real bead).
No GROMACS needed.

Run from the repository root with:  python -m unittest discover tests
"""

import copy
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TMP = tempfile.mkdtemp(prefix='cg2at_vsite_')
RES = 'KLA'


def tearDownModule():
    shutil.rmtree(TMP, ignore_errors=True)


class TestVirtualSiteFit(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # g_var reads the command line when it is first imported
        os.chdir(TMP)
        sys.argv = ['cg2at', '-c', 'x.gro', '-fg', 'martini_3-0_charmm36']
        sys.path.insert(0, os.path.join(ROOT, 'src'))
        from cg2at_lite.bin import gen, at_mod, g_var
        cls.at_mod, cls.g_var = at_mod, g_var
        g_var.np_directories = [[os.path.join(ROOT, 'src', 'cg2at_lite', 'fragments', 'martini_3-0_charmm36',
                                              'non_protein') + '/']]
        location = gen.fragment_location(RES)
        gen.get_fragment_topology(RES, location, ring_groups=True)
        g_var.res_top[RES].setdefault('atom_masses', {})
        cls.frag, cls.mass = at_mod.get_atomistic(location, RES)
        cls.virtual = at_mod.virtual_beads(RES)
        cls.ring_groups = [g for g, beads in cls.frag.items()
                           if any(b in cls.virtual for b in beads)
                           and sum(1 for b in beads if b not in cls.virtual) >= 3]

    @classmethod
    def tearDownClass(cls):
        # drop the package so another test module importing it reads its own command line
        for name in [m for m in sys.modules if m == 'cg2at_lite' or m.startswith('cg2at_lite.')]:
            del sys.modules[name]
        os.chdir(ROOT)

    def moved(self):
        # a rigid move of the whole fragment: rotation about a skew axis and a translation
        rot = self.at_mod.rotation_about_axis(np.array([1.0, 2.0, -0.5]), 1.1)
        shift = np.array([40.0, -12.0, 7.0])
        return lambda xyz: np.array(xyz, dtype=float).dot(rot) + shift

    def fit_group(self, group, move, vsite, frag=None, mass=None):
        at_mod = self.at_mod
        frag, mass = frag or self.frag, mass or self.mass
        beads = copy.deepcopy(frag[group])
        cg = {}
        for bead, atoms in beads.items():
            if bead in self.virtual:
                if vsite == 'off':
                    centre = np.mean([b['coord'] for a in beads.values() for b in a.values()], axis=0)
                    cg[bead] = {'coord': move(centre) + np.array([5.0, 0.0, 0.0]), 'residue_name': RES}
            else:
                cg[bead] = {'coord': move(at_mod.COM(mass[bead], bead)), 'residue_name': RES}
        center, at_c, cg_c, fit = at_mod.rigid_fit(beads, mass, 0, cg)
        self.assertFalse(set(at_c) & self.virtual)
        at_connect, cg_connect = at_mod.connectivity(cg, at_c, cg_c, fit, group)
        rot = at_mod.get_rotation(cg_connect, at_connect, center, RES, group, 0)
        placed = at_mod.apply_rotations({0: {}}, 0, fit, center, rot)[0]
        want = {n: move(a['coord']) for atoms in frag[group].values() for n, a in atoms.items()}
        return max(np.linalg.norm(placed[n]['coord'] - want[n]) for n in want)

    def test_kla_has_ring_groups_with_virtual_sites(self):
        self.assertTrue(self.virtual)
        self.assertTrue(self.ring_groups)

    def test_virtual_site_off_its_place_has_no_weight(self):
        move = self.moved()
        for group in self.ring_groups:
            self.assertLess(self.fit_group(group, move, 'off'), 1e-3, group)

    def test_virtual_site_missing_from_input(self):
        move = self.moved()
        for group in self.ring_groups:
            self.assertLess(self.fit_group(group, move, 'missing'), 1e-3, group)

    def test_empty_virtual_site_section(self):
        # the virtual site's hydrogen moved under a real bead of its ring, leaving [ VSn ] with no atoms
        at_mod, move = self.at_mod, self.moved()
        frag, mass = copy.deepcopy(self.frag), copy.deepcopy(self.mass)
        for group in self.ring_groups:
            real = [b for b in frag[group] if b not in self.virtual][0]
            for bead in [b for b in frag[group] if b in self.virtual]:
                frag[group][real].update(frag[group][bead])
                mass[real] += mass[bead]
                frag[group][bead], mass[bead] = {}, []
                self.assertTrue(at_mod.virtual_bead(frag[group][bead]))
            for vsite in ('off', 'missing'):
                self.assertLess(self.fit_group(group, move, vsite, frag, mass), 1e-3, group)

    def test_missing_virtual_site_passes_sanity_check(self):
        beads = sorted(b for g in self.frag.values() for b in g)
        without = [b for b in beads if b not in self.virtual]
        self.assertEqual(self.at_mod.present_beads(beads, without, RES), sorted(without))
        # a real bead missing is still reported (it stays in the expected list)
        self.assertNotEqual(self.at_mod.present_beads(beads, without[1:], RES), sorted(without[1:]))


if __name__ == '__main__':
    unittest.main()
