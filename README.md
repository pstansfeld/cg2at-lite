# CG2AT2 — Lite Version

<p>
  <img src="assets/logo.svg" alt="CG2AT-lite logo" width="365">
</p>

> **Citation:** Vickery ON, Stansfeld PJ. *CG2AT2: an Enhanced Fragment-Based Approach for Serial Multi-scale Molecular Dynamics Simulations.* J Chem Theory Comput. 2021;17(10):6472–6482. [doi:10.1021/acs.jctc.1c00295](https://doi.org/10.1021/acs.jctc.1c00295)

---

## Table of Contents

1. [Overview](#overview)
2. [Installation](#installation)
3. [Requirements](#requirements)
4. [Quick Start](#quick-start)
5. [Flags Reference](#flags-reference)
6. [How It Works](#how-it-works)
7. [Input](#input)
8. [Output Structure](#output-structure)
9. [Output Conversion Modes](#output-conversion-modes)
10. [Detailed Flag Guide](#detailed-flag-guide)
11. [Trajectory-Guided Dihedral Restraints](#trajectory-guided-dihedral-restraints)
12. [Peptidoglycan Layers](#peptidoglycan-layers)
13. [Lipoteichoic Acid](#lipoteichoic-acid)
14. [Database Structure](#database-structure)
15. [Adding Fragments to the Database](#adding-fragments-to-the-database)

---

## Overview

CG2AT2 converts Coarse-Grained (CG) molecular systems (e.g. Martini) back to atomistic resolution using a **fragment-based fitting** approach. It is designed to require minimal input from the user — in most cases only the CG coordinate file and the original atomistic protein structure are needed, and CG2AT2 produces all files required to run further atomistic simulations.

<p align="center">
  <img width="500" src="src/cg2at_lite/bin/images/workflow_short.jpg" alt="CG2AT2 workflow">
</p>

---

## Installation

Install with `pip` from a clone of this repository:

```bash
git clone https://github.com/pstansfeld/cg2at-lite.git
cd cg2at-lite
pip install .              # core back-mapping only
pip install ".[refine]"    # also installs MDAnalysis + matplotlib for -refine
```

This provides three commands:

| Command | Purpose |
|---|---|
| `cg2at_lite` | CG → atomistic conversion (the main program) |
| `cg2at_refine` | Standalone version of `-refine`, applied to an existing CG2AT output folder |
| `traj_dih_guide` | Standalone φ/ψ analysis and dihedral restraint generation from a CG trajectory |

`cg2at_refine` and `traj_dih_guide` need the `[refine]` extras.

The scripts can also be run in place without installing, e.g. `python src/cg2at_lite/bin/cg2at.py ...`.

---

## Requirements

| Category | Requirement |
|---|---|
| Python | v3.9 or higher (required by NumPy 1.26.4) |
| GROMACS | v5 or higher (2020+ for `-refine`) |
| NumPy | v1.26.4 or higher |
| SciPy | any recent version |
| MDAnalysis | v2.0 or higher — `-refine` only |
| Matplotlib | any recent version — `-refine` only |

All other dependencies (`argparse`, `copy`, `glob`, `math`, `multiprocessing`, `os`, `pathlib`, `re`, `shutil`, `subprocess`, `sys`, `time`, etc.) are included in the Python standard library.

> **Note:** `distutils` is no longer required as of this release.

---

## Quick Start

**Minimal run** (CG structure only):
```bash
cg2at_lite -c cg_input.gro
```

**Recommended run** (with original atomistic structure for improved quality):
```bash
cg2at_lite -c cg_input.gro -a atomistic_input.gro
```

**Fully automated run** (no interactive prompts):
```bash
cg2at_lite -c cg_input.gro -a atomistic_input.gro \
    -w tip3p -fg martini_2-2_charmm36 -ff charmm36-cg2at
```

---

## Flags Reference

### Required

| Flag | Type | Description |
|---|---|---|
| `-c` | `pdb/gro/tpr` | Coarse-grained input coordinates |

### Optional

| Flag | Type | Default | Description |
|---|---|---|---|
| `-a` | `pdb/gro/tpr` | — | Atomistic input coordinates |
| `-pgl` | `itp/top` | — | CG topology of a MemPrO/Insane [peptidoglycan layer](#peptidoglycan-layers) (`PGL.itp`, or the `topol.top` that includes it) |
| `-d` | `0:2 1:3` | — | Duplicate atomistic chains (chain:copies) |
| `-loc` | `str` | `CG2AT_<timestamp>` | Output folder (relative or absolute path) |
| `-o` | `all/align/de_novo/none` | `all` | Output conversion mode |
| `-group` | `0,1 2,3 / all / chain` | — | Rigid-body fitting groups |
| `-mod` | flag | off | Treat fragments individually (disable grouping) |
| `-sf` | `float` | `0.9` | Fragment scale factor before fitting |
| `-cys` | `float` | `7.0` | Disulphide bond search cutoff (Å) |
| `-ter` | flag | off | Interactively choose terminal species |
| `-nt` | flag | off | Neutral N-terminus on all chains |
| `-ct` | flag | off | Neutral C-terminus on all chains |
| `-vs` | flag | off | Apply virtual sites to protein |
| `-swap` | `str` | — | Swap residues or beads during conversion |
| `-box` | `float float float` | — | New box dimensions in Å (0 = keep original) |
| `-w` | `str` | — | Water model (e.g. `tip3p`, `spce`) |
| `-ff` | `str` | — | Force field (`charmm36-cg2at`; earlier CHARMM36 names such as `charmm36-jul2022` are accepted as aliases) |
| `-fg` | `str` | — | Fragment library, or several in priority order (e.g. `martini_2-2_charmm36`) |
| `-gmx` | `str` | `gmx` | GROMACS executable name |
| `-messy` | flag | off | Keep all temporary files |
| `-silent` | flag | off | Auto-accept disulphide bond suggestions |
| `-disre` | flag | off | Apply backbone distance restraint matrix during the de novo NVT (requires `-a`) |
| `-ov` | `float` | `0.3` | Minimum allowed atom overlap (Å) |
| `-posre` | `str` | — | Generate position restraint file for a residue |
| `-compare` | `str` | — | Compare an `.itp` file against the database |
| `-info` | flag | off | Print available force fields and fragments |
| `-version` | flag | off | Print CG2AT2 version |
| `-v` | flag (stackable) | off | Increase output verbosity (up to `-vvv`) |
| `-refine` | `xtc` | — | CG trajectory for [trajectory-guided dihedral restraints](#trajectory-guided-dihedral-restraints) (`-refine_*` flags tune it) |
| `-h` | flag | — | Show help and exit |

---

## How It Works

CG2AT2 uses a **fragment-based fitting** workflow. Each fragment is placed and rotated independently with no knowledge of neighbouring beads:

<p align="center">
  <img width="500" src="src/cg2at_lite/bin/images/Fragment.png" alt="Fragment fitting diagram">
</p>

1. **Centre** each fragment at the centre of mass (COM) of its heavy atoms.
2. **Rotate** the fragment to minimise the distance between atoms that connect to adjacent beads.
3. **Minimise** each residue individually.
4. **Merge** all residues and minimise the complete system.
5. **Check** for threaded lipids (bonds > 0.2 nm) and correct them.
6. **Run NVT** equilibration (where applicable).
7. **Morph** the protein to the user-supplied atomistic structure via steered MD (where applicable).

### Threaded Lipid Correction

Lipid tails can accidentally thread through aromatic residues during CG-to-AT conversion. CG2AT2 detects this by checking all bond lengths in the minimised system. Any bond exceeding 0.2 nm is treated as a threading event — the offending atoms are corrected and the system is re-minimised.

<p align="center">
  <img width="500" src="src/cg2at_lite/bin/images/threaded.png" alt="Threaded lipid correction">
</p>

---

## Input

CG2AT2 supports two rebuilding strategies:

- **De novo:** Fragments are fitted to the CG bead positions from scratch.
- **Flexible fitting:** A user-supplied atomistic structure is sequence-aligned to the CG system and then morphed into place via steered MD. This produces the highest quality output and should be used whenever the original atomistic structure is available.

If only a partial atomistic structure is supplied (e.g. the main protein but not a flexible linker), CG2AT2 uses the de novo method to build in the missing regions and seamlessly combines the two.

<p align="center">
  <img width="500" src="src/cg2at_lite/bin/images/hybrid.png" alt="Hybrid de novo + flexible fitting">
</p>

Multiple atomistic input files are accepted:
```bash
cg2at_lite -c cg_input.gro -a chain_A.pdb chain_B.pdb
```

---

## Output Structure

```
CG2AT_<timestamp>/
├── INPUT/
│   ├── CG_INPUT.pdb          # CG structure converted to PDB
│   ├── AT_INPUT_X.pdb        # Supplied atomistic structure(s) as PDB
│   └── script_inputs.dat     # All flags used, saved for reproducibility
│
├── <RESIDUE_TYPE>/           # One folder per residue type (e.g. PROTEIN, POPE)
│   ├── *.pdb                 # Individually converted residues
│   ├── *.top / *.itp         # Residue topologies
│   ├── *.mdp                 # Minimisation run files
│   ├── gromacs_outputs       # Full GROMACS log
│   └── MIN/                  # Minimised residue PDBs
│
├── MERGED/
│   ├── merged_cg2at_*.pdb    # All residue types merged into one PDB
│   ├── *.top / *.itp         # Combined topology
│   ├── MIN/                  # Merged minimisation files
│   ├── NVT/                  # NVT equilibration files
│   └── STEER/                # Steered MD alignment files
│
└── FINAL/
    ├── <forcefield>.ff/      # Force field directory
    ├── *.top / *.itp         # Final topology files
    ├── final_cg2at_de_novo.pdb/.gro   # De novo output
    ├── final_cg2at_aligned.pdb/.gro   # Aligned output (if applicable)
    ├── script_timings.dat    # Per-stage runtime breakdown
    └── RMSD data             # RMSD between CG and atomistic output
```

---

## Output Conversion Modes

Select the output mode with `-o`. The default is `all`.

| Mode | NVT | Steered MD | Output file(s) |
|---|:---:|:---:|---|
| `none` | ✗ | ✗ | `final_cg2at_de_novo.pdb` |
| `de_novo` | ✓ (5 ps) | ✗ | `final_cg2at_de_novo.pdb` |
| `align` | ✗ | ✓ | `final_cg2at_aligned.pdb` |
| `all` | ✓ (5 ps) | ✓ | both of the above |

All modes start with fragment fitting, minimisation, and threaded-lipid correction.

Each final structure is written as a `.gro` as well as a `.pdb`, with the same coordinates. A PDB file holds residue names of at most four characters, so GROMACS cuts longer ones (`TOCL2` becomes `TOCL`); the `.gro` keeps the full names from the topology, which `grompp` then matches without warnings.

---

## Detailed Flag Guide

### Disulphide Bonds

CG2AT2 searches for disulphide bonds in both the user atomistic structure (S–S < 2.1 Å) and the CG representation (SC1–SC1 < 7 Å, more than 4 residues apart). When a bond is found only in the CG structure it will prompt for confirmation.

```bash
-silent          # Auto-accept all disulphide suggestions without prompting
-cys 10.0        # Expand search radius to 10 Å for stretched martini bonds
```

If you see a topology/atom-count mismatch that is off by exactly 2, it is almost always an undetected disulphide bond — try increasing `-cys`.

---

### Residue and Bead Swapping

The `-swap` flag allows simple mutations or residue substitutions during conversion, without editing the input file. The general syntax is:

```
-swap FROM_residue,bead:TO_residue,bead:resid_range
```

| Use case | Example |
|---|---|
| Swap all ASP to ASN | `-swap ASP:ASN` |
| Swap ASP to ASN in resid range 0–10 and 30–40 | `-swap ASP:ASN:0-10,30-40` |
| Swap residues with different bead names | `-swap POPC,NC3:POPG,GL0` |
| Swap beads within the same residue | `-swap POPG,D2B:POPG,C2B` |
| Skip a bead | `-swap GLU,SC2:ASP,skip` |
| Skip an entire residue | `-swap POPG:skip` |
| Multiple swaps at once | `-swap POPE,NH3:POPG,GL0 POPG,GL0:POPE,NH3` |
| Skip specific NA+ ions by resid | `-swap NA+:skip:4000-4100` |

**Correcting residue name truncation:** PDB and GRO formats truncate residue names to four characters, which causes ambiguity with closely related residues such as phosphoinositides. CG2AT2 internally supports longer names. For example, the three PI headgroup variants are stored as `POPI1_3`, `POPI1_4`, and `POPI1_5`, and a four-character `POPI` bead in the input can be redirected:

```bash
-swap POPI:POPI1_4
```

---

### Protein Chain Fitting

For multimeric proteins, CG2AT2 offers several rigid-body fitting strategies:

```bash
# Default: fit each atomistic chain to its CG counterpart independently
cg2at_lite -c cg.gro -a protein.pdb

# Fit by CG chain (one group per CG chain)
cg2at_lite -c cg.gro -a protein.pdb -group chain

# Fit the entire atomistic structure as a single rigid body
cg2at_lite -c cg.gro -a protein.pdb -group all

# Fit specific chains as groups (chains 0+2 together, chains 1+3 together; numbered as the CG chains, from 0)
cg2at_lite -c cg.gro -a protein.pdb -group 0,2 1,3
```

---

### Chain Duplication

For homomeric complexes only one chain needs to be supplied; the `-d` flag copies it:

```bash
# Use 3 copies of chain 0 and 2 copies of chain 1
cg2at_lite -c cg.gro -a monomer.pdb -d 0:3 1:2
```

---

### Terminal Residues

CG2AT2 uses charged termini by default (most force fields require this). Override with:

```bash
-nt       # Neutral N-terminus on all chains
-ct       # Neutral C-terminus on all chains
-ter      # Interactive selection per chain
```

---

### Fragment Scale Factor

Fragments are shrunk to 90% of their original size before fitting, reducing atom clashes. Decrease further if minimisation fails:

```bash
-sf 0.8   # Shrink to 80%
```

---

### Fragment Grouping

By default, adjacent beads within a residue are fitted as a group, improving geometry (especially for sugars). To disable:

```bash
-mod      # Treat every bead fragment independently
```

<p align="center">
  <img width="500" src="src/cg2at_lite/bin/images/group_vs_mod.png" alt="Grouping vs modular fitting">
</p>

---

### PBC Box Resizing

Box resizing is currently supported for **cubic boxes only**. Dimensions are in Ångströms; use `0` to preserve the original value on a given axis:

```bash
-box 100 100 100    # Set all axes to 100 Å
-box 0 0 100        # Shrink only the Z-axis to 100 Å
```

---

### Distance Restraint Matrix

When an atomistic structure is supplied, CG2AT2 generates a backbone hydrogen-bond distance restraint matrix. This refines backbone atom orientations with minimal effect on overall structure. It is off by default; apply it during the de novo NVT with:

```bash
-disre
```

---

### Atom Overlap Checker

Atoms closer than 0.3 Å will cause minimisation to fail. Increase the cutoff if needed:

```bash
-ov 0.5   # Allow up to 0.5 Å overlap
```

---

### Resuming a Failed Run

CG2AT2 skips any step for which output files already exist, so a failed run can be resumed after fixing the error simply by re-running the same command with the same `-loc` directory:

```bash
-loc CG2AT   # Use a fixed directory name instead of a timestamp
-loc /full/path/CG2AT   # Absolute paths are also accepted
```

---

### Miscellaneous

```bash
-gmx gmx_mod     # Use a specific GROMACS binary
-messy           # Keep all temporary files
-vs              # Apply virtual sites to protein hydrogen atoms
-v / -vv / -vvv  # Increase verbosity
-info            # List available force fields and fragment libraries
-info -fg martini_2-2_charmm36   # List residues in a specific library
-posre POPE      # Generate a position restraint file for POPE
-compare martini_v3.itp   # Compare an itp against the database
```

---

## Trajectory-Guided Dihedral Restraints

`-refine` improves the backbone (Ramachandran) quality of back-mapped proteins built with the Martini 3 explicit-backbone (N/CA/C/O) fragment library `martini_3-2_nextgen_protein_charmm36`. It reads the φ/ψ distributions from the CG trajectory and applies them as backbone dihedral restraints during the de novo NVT, without biasing towards any reference structure. Requires `pip install ".[refine]"`.

For each φ and ψ a **Trajectory Dihedral Confidence (TDC)** score is computed from its circular spread across the trajectory. Narrow distributions give a high TDC and a strong restraint; broad or bimodal distributions are left unrestrained:

```
TDC = 100 × (1 − σ / σ_max)
k   = k_max × exp(−σ / σ_inflection)
```

```bash
cg2at_lite -c cg_lastframe.gro -a reference.pdb \
    -fg martini_3-2_nextgen_protein_charmm36 -ff charmm36-cg2at -w tip3p \
    -refine cg_traj.xtc -refine_top cg.tpr
```

How it fits into the pipeline:

1. After the protein is built, the trajectory backbone is split into the same chains as the CG input and TDC is scored per chain (`PROTEIN/TDC_scores.dat`). No dihedrals are taken across chain breaks.
2. After `pdb2gmx`, a `PROTEIN_<chain>_dihre.itp` is written for each chain, numbered within that chain's molecule. Each `PROTEIN_<chain>.itp` includes it under `#ifdef DIHEDRALPOSRES`, in the same way as the position restraint files.
3. The merged system is minimised as normal, then the de novo NVT runs with `-DDIHEDRALPOSRES` (alongside the usual CA position restraints) for `-refine_nvt` steps (default 50 ps instead of 5 ps). The aligned (`-a`) output is unaffected.
4. Ramachandran quality before (minimised) and after (restrained NVT) is reported.

| Flag | Default | Description |
|---|---|---|
| `-refine` | — | CG trajectory (e.g. `.xtc`) |
| `-refine_top` | `-c` file | Topology for the trajectory (`.tpr`/`.gro`/`.pdb`) if `-c` does not match it |
| `-refine_step` / `-refine_b` / `-refine_e` | `10` / `0` / end | Frame stride and time window (ps) |
| `-refine_kmax` / `-refine_sigma` / `-refine_tdc` | `500` / `30` / `40` | Max force constant (kJ/mol/rad²), decay scale (°), minimum TDC to restrain |
| `-refine_dphi` | adaptive | Fixed restraint tolerance (°) |
| `-refine_nvt` | `50000` | Restrained NVT length (1 fs steps) |

`-refine` requires `-o all` or `-o de_novo`. Additional outputs in `FINAL/`: `final_cg2at_de_novo_TDC.pdb` (TDC in the B-factor column), `structure_quality_restrained.dat`, `ramachandran_restrained.png` and `ramachandran_gly_pro_restrained.png`. The `PROTEIN_<chain>_dihre.itp` files are copied to `FINAL/` too, so the restraints can be switched on in later simulations with `define = -DDIHEDRALPOSRES`. Ramachandran contours use the rama500 data of Lovell *et al.* (2003), bundled in `src/cg2at_lite/bin/rama_data/`.

The standalone `cg2at_refine` command applies the same restraints as a separate minimisation + NVT to an existing CG2AT output folder (`cg2at_refine -cg2at CG2AT_<timestamp> -tpr cg.tpr -xtc cg_traj.xtc`).

Worked examples (1UBQ, 2LZM, 3D4S, 3X29, 6TIQ) with inputs, commands and reference outputs are in [`example/`](example/) (the CG trajectories are not included). `example/4QWP_oldM3/` is a CG input built with the old Martini 3 backbone beads, for checking backward compatibility.

---

## Peptidoglycan Layers

Peptidoglycan (PG) layers built by MemPrO's Insane (Martini 3: residues `NAG`, `NAM`, `SPEP`, `UPEP`,
`UUPEP` in one `PGL` molecule bonded across the periodic box) are converted to CHARMM36 with the
`martini_3-0_charmm36` or `martini_3-1_new_lipidome_charmm36` libraries:

```bash
cg2at_lite -c relaxed.gro -pgl topol.top -ff charmm36-cg2at -fg martini_3-0_charmm36 -w tip3p
```

- **Chemistry.** β-GlcNAc and β-MurNAc (CHARMM36 carbohydrate types), the L-Ala-D-iGlu-mDAP-D-Ala-D-Ala
  stem (CHARMM36 protein types, D-centres `CTD1`), β1,4 glycosidic bonds (14bb charges), the MurNAc
  lactyl amide to the stem, and 3-4 (D-Ala4) and 3-3 (mDAP L-centre) cross-links to the acceptor's
  mDAP D-centre amine. Each residue is fitted from its fragment (the free state); the links are applied
  as patches and one `PGL` moleculetype is written, with angles, dihedrals, pairs, impropers and CMAP
  generated from the bond graph.
- **Links.** Read from the CG topology given with `-pgl`. Without it they are inferred from bead
  distances (minimum image), which is less safe. MemPrO before 0.5.0 closed a periodic strand with a
  first-sugar B1 - last-sugar B4 bond; it is built as the last sugar's C1 - first sugar's O4 link, but
  those beads were not held together in the CG model, so rebuild such layers with a newer MemPrO.
- **Relax the CG system first.** A freshly built Insane layer has its sugar beads at about half their
  bond lengths and is refused; minimise it and run a short CG MD (`periodic-molecules = yes`).
- **Periodic molecule.** Every minimisation and NVT run gets `periodic-molecules = yes`; use it in your
  own runs too. Stereocentre inversions, sugar ring puckers and the bead RMSD to the CG input are
  printed for the PG layer.
- **Charge.** MemPrO 0.5.0 and later give each CG residue its all-atom charge: a cross-link
  acceptor's bead 7 and the bead 8 of a tetrapeptide that donates no link (a free D-Ala4 carboxylate)
  are Q5n, −1. With a CG topology from an older MemPrO, such a tetrapeptide is −2 in the CG model but
  −3 all-atom; CG2AT compares every residue with the CG topology and reports the net charge offset,
  which then needs extra counter-ions before production MD.
- **Reports.** The bead RMSD printed for the final structure follows CG2AT's short NVT (thermal motion of
  the stems, about 3 Å); the value after the PGL minimisation (about 1 Å) measures the fit to the CG beads.
- **Test.** `python -m unittest discover tests` checks links, charges and the PGL topology (grompp) on a
  small relaxed layer in a few seconds (needs GROMACS: `gmx` on the `PATH`, or `CG2AT_GMX`).

---

## Lipoteichoic Acid

*B. subtilis* type I lipoteichoic acid (residues `LT05`, `LT10`, `LT15`, `LT20`: a Glc2-DAG anchor and
5–20 glycerol-phosphate units, D-Ala on the odd units and GlcNAc on the even units) as built by
MemPrO's Insane (`-u LT20:1`) is converted with the `martini_3-0_charmm36` or
`martini_3-1_new_lipidome_charmm36` libraries like any other lipid, with no extra flags:

```bash
cg2at_lite -c CG.gro -ff charmm36-cg2at -fg martini_3-0_charmm36 -w tip3p
```

- **Topology.** Each fragment's `.itp` is self-contained CHARMM36/CGenFF with every bonded parameter
  written out, so no extra force-field files are needed. Net charges −2, −5, −7, −10. LT05–LT15 are
  LT20 cut after unit n, with the terminal glycerol capped as CH2–OH.
- **Virtual sites.** Each sugar ring is fitted as one rigid group with its virtual site (`[ GROUPS ]` in
  the `.top`), but the virtual site has no weight in the fit: the ring is placed from its three real
  beads, so the virtual sites may be left out of the CG input. In a fragment, a virtual site's
  `[ bead ]` section may hold only hydrogens or be left empty (its atoms listed under real beads).
- **Threaded rings.** Each molecule type is fitted on its own, so a neighbouring lipid's head group can be
  built through an LTA sugar ring (in an unminimised Insane build the anchor glucose overlaps the
  neighbours' head groups). In the merged system, any bond of a non-protein molecule passing through, or
  ending inside, a six-membered ring of another molecule is moved out past the ring's edge before the
  merged minimisation. Minimising the CG system first (and MemPrO 0.9.1 or later, which keeps lipids clear
  of the LTA anchor) avoids most of them.
- **Tested.** A POPG/POPE membrane with 16 each of LT05–LT20 after 500 ps of CG MD converted with a
  median bead RMSD of 1.7–2.4 Å; after minimisation and NVT no LTA bond was longer than 1.10× its
  equilibrium length and no stereocentre was inverted.
- **Provisional CG model.** The Martini 3 bonded terms are provisional (stable at 5 fs, not 10 fs) and
  are being refitted against atomistic MD.

---

## Database Structure

```
src/cg2at_lite/
├── forcefields/
│   └── charmm36-cg2at.ff/    # Standard GROMACS force field directory
│
└── fragments/
    └── <forcefield_type>/    # e.g. martini_2-2_charmm36
        ├── protein/
        │   └── <AA>/         # e.g. ASP, PHE
        │       ├── <AA>.pdb  # Fragment (bead sections)
        │       └── <AA>.top  # Topology (optional)
        ├── protein_modified/
        │   └── <residue>/    # e.g. CYSD
        ├── non_protein/
        │   └── <residue>/    # e.g. POPC
        │       ├── <RES>.pdb
        │       ├── <RES>.itp
        │       └── <RES>.top (optional)
        ├── solvent/
        │   └── <bead>/       # e.g. W
        │       └── TIP3P.pdb, SPCE.pdb, ...
        ├── ions/
        │   └── <ion>/        # e.g. NA+
        └── other/
            └── <residue>/    # e.g. DA (DNA)
```

> **Tip:** Prefix any file or folder name with `_` to prevent CG2AT2 from reading it.

The bundled fragment libraries are `martini_2-0_charmm36`, `martini_2-2_charmm36`, `martini_3-0_charmm36`, `martini_3-1_new_lipidome_charmm36` and `martini_3-2_nextgen_protein_charmm36`. The last is for the Martini 3 explicit-backbone (N/CA/C/O) protein model and contains protein fragments only, so combine it with another library for the rest of the system, e.g. `-fg martini_3-2_nextgen_protein_charmm36 martini_3-1_new_lipidome_charmm36`.

---

## Adding Fragments to the Database

### Fragment PDB Format

Each fragment PDB uses `[ bead_name ]` section headers followed by standard `ATOM` records:

```pdb
[ BB ]
ATOM      1  N   PHE     1      42.030  16.760  10.920  2.00  0.00           N
ATOM      2  CA  PHE     1      42.770  17.920  11.410  3.00  1.00           C
ATOM     10  C   PHE     1      44.240  17.600  11.550  2.00  0.00           C
ATOM     11  O   PHE     1      44.640  16.530  12.080  6.00  0.00           O
[ SC1 ]
ATOM      3  CB  PHE     1      42.220  18.360  12.800  1.00  1.00           C
...
```

- **Protein amino acids** should *not* include adjustable hydrogens — these are added automatically by `pdb2gmx`.
- **Modified protein and non-protein** fragments *should* include all hydrogens, as they are not processed by `pdb2gmx`.
- **Occupancy and B-factor columns** are not read by CG2AT2: the atoms joining one bead to the next are found from the bonds in the fragment's `.itp`. In the non-protein fragments the B-factor column documents them — the heavy atoms at the two ends of each bond that crosses from one bead to another share a number (atoms joined through several crossings share one), and every other atom is 0. After remapping a fragment, regenerate it with `python tools/fragment_link_column.py --write` (without `--write` it only reports fragments that are out of date); `tests/test_fragment_link_column.py` checks the bundled libraries.

### Optional Topology File

A `.top` file of the same name can provide connectivity, grouping, chirality, and hydration information:

```
[ CONNECT ]
# bead_1  atom_1  bead_2  direction
   BB       N      BB        -1
   BB       C      BB         1

[ GROUPS ]
SC1 SC2 SC3

[ CHIRAL ]
# central  move  atom1  atom2  atom3
   CA       HA    CB     N      C

[ HYDRATION ]
W
```

### Solvent Fragments

Each solvent model is a separate PDB file inside the bead folder (e.g. `solvent/W/TIP3P.pdb`). A single CG water bead can expand to multiple atomistic molecules:

```pdb
[ TIP3P ]
ATOM      1  OW  SOL     1      20.910  21.130  75.300  1.00  0.00
ATOM      2  HW1 SOL     1      20.580  21.660  76.020  1.00  0.00
ATOM      3  HW2 SOL     1      21.640  21.640  74.940  1.00  0.00
ATOM      4  OW  SOL     2      21.000  22.960  77.110  1.00  0.00
...
```

### Ion Fragments

Each ion is stored as a single-atom fragment. The `[ HYDRATION ]` topology entry controls which solvent bead is overlaid to model the first hydration shell:

```pdb
[ NA+ ]
ATOM      1  NA   NA     1      21.863  22.075  76.118  1.00  0.00
```

```
[ HYDRATION ]
W
```

### Generating Position Restraint Files

CG2AT2 can generate a position restraint `.itp` for any non-protein residue in the database:

```bash
cg2at_lite -posre POPE -fg martini_2-2_charmm36
```

This creates `POPE_posre.itp` and adds the corresponding `#ifdef NP` block to the residue's `.itp` file.
