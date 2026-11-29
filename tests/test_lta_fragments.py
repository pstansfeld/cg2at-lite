"""LTA (LT05, LT10, LT15, LT20) fragments: complete, consistent with the Martini 3 bead names, rings grouped.

B. subtilis type I LTA: Glc2-DAG anchor + n glycerol-phosphate units, D-Ala on odd units, GlcNAc on even units.
"""
import os
import re

import pytest

FRAG = os.path.join(os.path.dirname(__file__), '..', 'src', 'cg2at_lite', 'fragments')
LIBS = ['martini_3-0_charmm36', 'martini_3-1_new_lipidome_charmm36']
CHARGES = {'LT05': -2, 'LT10': -5, 'LT15': -7, 'LT20': -10}
CASES = [(lib, res) for lib in LIBS for res in CHARGES]


def martini_beads(n):
    """Bead names of LTn as written by Insane4MemPrO and the Martini 3 topology (virtual sites last)."""
    beads = 'GL1 GL2 C1A C2A C3A C4A C1B C2B C3B C4B S1A S1B S1C S2A S2B S2C'.split()
    for u in range(1, n + 1):
        beads += ['PO%02d' % u, 'GR%02d' % u] + (['AL%02d' % u] if u % 2 else ['NA%02d' % u, 'ND%02d' % u, 'NB%02d' % u, 'NC%02d' % u])
    return beads + ['NV%02d' % u for u in range(2, n + 1, 2)] + ['S2V', 'S1V']


def read_fragment(lib, res):
    beads, atoms = [], []
    with open(os.path.join(FRAG, lib, 'non_protein', res, res + '.pdb')) as f:
        for line in f:
            m = re.match(r'\[\s*(\S+)\s*\]', line)
            if m:
                beads.append(m.group(1))
            elif line.startswith(('ATOM', 'HETATM')):
                atoms.append(line[12:16].strip())
    return beads, atoms


def read_itp(lib, res):
    names, charge, sec = [], 0.0, None
    with open(os.path.join(FRAG, lib, 'non_protein', res, res + '.itp')) as f:
        for line in f:
            s = line.split(';')[0].strip()
            m = re.match(r'\[\s*(\w+)\s*\]', s)
            if m:
                sec = m.group(1)
            elif sec == 'atoms' and s:
                p = s.split()
                names.append(p[4])
                charge += float(p[6])
    return names, charge


@pytest.mark.parametrize('lib,res', CASES)
def test_every_itp_atom_in_fragment_once(lib, res):
    _, atoms = read_fragment(lib, res)
    names, _ = read_itp(lib, res)
    assert sorted(atoms) == sorted(names)
    assert len(set(names)) == len(names)
    assert max(len(a) for a in names) <= 4


@pytest.mark.parametrize('lib,res', CASES)
def test_bead_sections_match_martini_names(lib, res):
    beads, _ = read_fragment(lib, res)
    assert sorted(beads) == sorted(martini_beads(int(res[2:])))


@pytest.mark.parametrize('lib,res', CASES)
def test_rings_grouped_with_virtual_sites(lib, res):
    with open(os.path.join(FRAG, lib, 'non_protein', res, res + '.top')) as f:
        text = f.read()
    groups = [line.split() for line in text.split('[ GROUPS ]')[1].strip().splitlines() if line.strip() and not line.startswith(('#', '['))]
    n = int(res[2:])
    expect = [['S1A', 'S1B', 'S1C', 'S1V'], ['S2A', 'S2B', 'S2C', 'S2V']]
    expect += [['NA%02d' % u, 'ND%02d' % u, 'NB%02d' % u, 'NC%02d' % u, 'NV%02d' % u] for u in range(2, n + 1, 2)]
    for g in expect:
        assert g in groups, g


@pytest.mark.parametrize('lib,res', CASES)
def test_net_charge(lib, res):
    _, charge = read_itp(lib, res)
    assert charge == pytest.approx(CHARGES[res], abs=1e-3)
