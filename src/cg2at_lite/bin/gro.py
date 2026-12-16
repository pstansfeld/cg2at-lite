#!/usr/bin/env python3

import os, sys
import shlex
import re
import numpy as np
import subprocess 
from shutil import rmtree
from scipy.spatial import cKDTree
import time
from cg2at_lite.bin import gen, g_var, at_mod, read_in, at_mod_p
from cg2at_lite.bin.exceptions import CG2ATError, InputError, TopologyError, GromacsError

terminal_PTMs = ['CYST', 'GLYM']


#### collects input structures and creates initial folders
def collect_input():
    if os.path.exists(g_var.args.c):
        print('You have selected the following coarse-grained input file: ', g_var.args.c)
    else:
        raise InputError('Cannot find CG input file: '+g_var.args.c)
    gen.mkdir_directory(g_var.working_dir)
    gen.mkdir_directory(g_var.final_dir)
    gen.mkdir_directory(g_var.input_directory)
    gen.mkdir_directory(g_var.merged_directory)
#### collates all input files in input directory
    if g_var.args.a != None:
        print('You have selected the following atomistic input files:') 
        for file_num, file_name in enumerate(g_var.args.a):
            if os.path.exists(file_name):
                print( file_name )
            else:
                raise InputError('cannot find atomistic input file: '+file_name)
            gen.file_copy_and_check(file_name, g_var.input_directory+gen.path_leaf(file_name)[1])
            os.chdir(g_var.input_directory)
            gromacs([g_var.args.gmx+' editconf -f '+gen.path_leaf(file_name)[1]+' -resnr 0 -o '+g_var.input_directory+'AT_INPUT_'+str(file_num)+'.pdb', g_var.input_directory+'AT_INPUT_'+str(file_num)+'.pdb'])
            if not os.path.exists(g_var.input_directory+'AT_INPUT_'+str(file_num)+'.pdb'):
                raise GromacsError('Failed to process atomistic input file. Check gromacs outputs in '+g_var.input_directory)
            else:
                g_var.user_at_input = True
            os.chdir(g_var.start_dir)

    if g_var.args.pgl is not None:
        if not os.path.exists(g_var.args.pgl):
            raise InputError('Cannot find the PG layer topology: '+g_var.args.pgl)
        gen.file_copy_and_check(g_var.args.pgl, g_var.input_directory+gen.path_leaf(g_var.args.pgl)[1])
#### a topol.top is read with the files it includes, which are copied alongside
        if g_var.args.pgl.endswith('.top'):
            with open(g_var.args.pgl) as top:
                for line in top:
                    if line.strip().startswith('#include') and '"' in line:
                        include = os.path.join(os.path.dirname(os.path.abspath(g_var.args.pgl)), line.split('"')[1])
                        if os.path.exists(include) and not os.path.isabs(line.split('"')[1]):
                            gen.file_copy_and_check(include, g_var.input_directory+gen.path_leaf(include)[1])
    gen.file_copy_and_check(g_var.args.c, g_var.input_directory+gen.path_leaf(g_var.args.c)[1])
    os.chdir(g_var.input_directory)
    if not hasattr(g_var, 'gmx_version'):
        gromacs([g_var.args.gmx+' -version', 'version.txt'])
    gromacs([g_var.args.gmx+' editconf -f '+gen.path_leaf(g_var.args.c)[1]+' -resnr 0 -c -o '+g_var.input_directory+'CG_INPUT.pdb', g_var.input_directory+'CG_INPUT.pdb'])
    if not os.path.exists(g_var.input_directory+'CG_INPUT.pdb'):
        raise GromacsError('Failed to process coarse-grained input file')      

#### gromacs parser
def _split_gromacs_command(cmd):
#### preserve the << EOF convention used by pdb2gmx by passing its selections on stdin
    match = re.search(r'\s<<\s*EOF\b', cmd, flags=re.IGNORECASE)
    stdin = None
    if match:
        stdin = cmd[match.end():].strip()
        if stdin.upper().endswith('EOF'):
            stdin = stdin[:-3].rstrip()
        cmd = cmd[:match.start()]
    return shlex.split(cmd), stdin


def gromacs(gro):
    possible_errors = ['File input/output error:','Error in user input:', 'did not converge to Fmax ', 
                        'but did not reach the requested Fmax ', 'Segmentation fault', 'Fatal error:', 'Cannot read from input', 'threads is only supported with thread-MPI']
    cmd,output = gro[0], gro[1]
    error = False
    if os.path.exists(output):
        pass
    else:
    #### residue types minimised side by side (run_parallel_minimise) share the cores: each mdrun gets its
    #### share of OpenMP threads and is not pinned, so the jobs do not all land on the same cores
    #### OMP_NUM_THREADS is set to match: mdrun stops with a fatal error when the two differ, and HPC
    #### schedulers (e.g. SLURM) often set OMP_NUM_THREADS
        ntomp = getattr(g_var, 'mdrun_ntomp', None)
        env = None
        args, stdin = _split_gromacs_command(cmd)
        if ntomp and len(args) > 1 and args[1] == 'mdrun':
            if '-pin' in args:
                args[args.index('-pin') + 1] = 'off'
            else:
                args.extend(['-pin', 'off'])
            args.extend(['-ntomp', str(ntomp)])
            env = dict(os.environ, OMP_NUM_THREADS=str(ntomp))
    #### if the flag gromacs is used every gromacs command will be printed to the terminal 
        if g_var.args.v >= 3:
            print('\nrunning gromacs: \n '+cmd+'\n')
        output = subprocess.Popen(
            args,
            stdin=subprocess.PIPE if stdin is not None else None,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            env=env,
        )
        stdout, stderr = output.communicate(stdin.encode('utf-8') if stdin is not None else None)
        out = stderr.decode("utf-8")
        if not hasattr(g_var, 'gmx_version'):
            check_gromacs_version(out, stdout)
    #### all gromacs outputs will be saved into gromacs_outputs within the folder it is run
        with open('gromacs_outputs', 'a') as checks:
            checks.write(out)
    #### standard catch for failed gromacs commands; a command the caller retries if it fails (g_var.gromacs_may_fail,
    #### e.g. MD at 2 fs before a 1 fs rerun) is recorded in gromacs_outputs and returned as failed, but not announced
            loud = not getattr(g_var, 'gromacs_may_fail', False)
            for err in possible_errors:
                if err in out:
    #### steepest descents stopping short of emtol is returned as a failure but not announced: every caller checks
    #### convergence or its output and carries on (a repair pass, the structure from before, MD from the result)
                    if loud and err not in ('did not converge to Fmax ', 'but did not reach the requested Fmax '):
                        print('\n\nThere was an error with the following command:\n'+cmd+'\nThe exact error can be read in: '+os.getcwd()+'/gromacs_outputs\n')
                    if 'residue naming needs to be fixed' in out and 'PROTEIN_aligned' in out:
                        print('\n\n###  The supplied protein structure contains incorrectly named or missing atoms  ###\n\n')
                    error = True
#                if err == 'threads is only supported with thread-MPI':
#                    g_var.ntmpi = False
    #### a command killed from outside (e.g. by the out-of-memory killer or a scheduler's memory limit)
    #### leaves no GROMACS error in its output, only a non-zero exit code: it is a failure all the same
            if output.returncode != 0 and not error:
                code = output.returncode
                signal = code - 128 if code > 128 else (-code if code < 0 else None)
                note = (' (killed by signal '+str(signal)+(', e.g. out of memory' if signal == 9 else '')+')') if signal else ''
                if loud:
                    print('\n\nThere was an error with the following command:\n'+cmd+'\nIt exited with code '+str(code)+note+
                          '; its output is in: '+os.getcwd()+'/gromacs_outputs\n')
                checks.write('\n# exited with code '+str(code)+note+'\n')
                error = True
            if 'number of atoms in the topology (' in out:
                print('\n'+out+'\n\n')
                print('{0:^90}\n\n{1:^90}\n'.format('***NOTE***','If it is only out by multiples of two, check cysteine distances and increase -cys cutoff'))
                print('{0:^90}\n\n'.format('A lot of Martini v2-2 disulphide bonds can be up to 10 A (current search cutoff is '+str(g_var.args.cys)+' A)')) 
                error = True
    if len(gro) == 4: 
        gro[3].put(gro[2])
        return gro[2], error 
    return 0, error

def check_gromacs_version(output, err):
    err = err.decode("utf-8")
    for line in err.split('\n') :
        if line.startswith('GROMACS') and 'version' in line:
            if '-' in line.split()[-1].split('.')[0]:
                version = line.split()[-1].split('.')[0].split('-')[0]
                if version > 6:
                    g_var.gmx_version = True
            elif float(line.split()[-1].split('.')[0]) > 6:
                g_var.gmx_version = True
            else:
                g_var.gmx_version = False
                print('GROMACS version < 2016 detected therefore distance restraints will not be applied')


def make_min(residue):#, fragments):
#### makes minimisation folder
    gen.mkdir_directory('MIN')
#### makes em.mdp file for each residue
    if not os.path.exists('em_'+residue+'.mdp'):
        with open('em_'+residue+'.mdp','w') as em:
#### CISRES only where a topology can use it (non-protein residues and the merged system):
#### GROMACS warns about defined macros that the topology never uses
            define = '-DCISRES' if residue in g_var.np_residues or residue in ['merged_cg2at', 'PGL'] else ''
            em.write('define = '+define+'\n integrator = steep\nnsteps = 20000\nemtol = 750\nemstep = 0.001\ncutoff-scheme = Verlet\n')
#### a peptidoglycan layer is one molecule bonded across the periodic box
            if residue in ['merged_cg2at', 'PGL'] and g_var.pg_residues:
                em.write('periodic-molecules = yes\n')

#### Double-bond restraints. Placing rigid fragments on CG beads leaves the bonds between
#### beads stretched or compressed, and minimising that away can rotate C=C double bonds
#### through their barrier (cis lipid tails come out trans), can flip ring chairs and can invert
#### stereocentres whose substituents lie in different beads (glycerol C2, sterol C13). Each
#### double bond in a non-protein fragment, each saturated six-membered ring that is a chair in
#### the fragment, and each sp3 stereocentre is therefore held at its fragment dihedrals by
#### dihedral restraints (CISRES) during the per-residue minimisation and the merged
#### minimisation and NVT.

def cisres_itp_name(residue_type):
    return gen.swap_to_solvent(residue_type)+'_cisres.itp'

def write_cisres(residue_type, itp_file):
#### writes <residue>_cisres.itp in the residue directory; returns True if it has restraints
    restraints = cisres_restraints(residue_type, itp_file)
    if not restraints:
        return False
    write_cisres_file(g_var.working_dir+residue_type+'/'+cisres_itp_name(residue_type), restraints)
    return True

def cisres_restraints(residue_type, itp_file):
#### the CISRES dihedral restraints of one molecule of a fragment, as [ai, aj, ak, al, phi, dphi, kfac]
#### with itp atom indices
    names, in_atoms, molecules = {}, False, 0
    with open(itp_file, 'r') as itp_input:
        for line in itp_input:
            line_sep = line.split(';')[0].split()
            if not line_sep:
                continue
            if line_sep[0] == '[':
                in_atoms = line_sep[1] == 'atoms'
                molecules += line_sep[1] == 'moleculetype'
                continue
            if in_atoms and molecules == 1 and line_sep[0].isdigit():
                names.setdefault(line_sep[4], []).append(int(line_sep[0]))
    frag_template, _ = at_mod.get_atomistic(gen.fragment_location(residue_type), residue_type)
    coords, bonded = at_mod.fragment_template(residue_type, frag_template)
    atom_names, hydrogens, h_numbers = {}, [], []
    for group in frag_template.values():
        for bead in group.values():
            for number, atom in bead.items():
                atom_names[number] = atom['atom']
                if gen.is_hydrogen(atom['atom']):
                    hydrogens.append(np.array(atom['coord'], dtype=float))
                    h_numbers.append(number)
#### fragment atom -> itp index: by name when every itp name is unique, otherwise (itps that reuse
#### names, e.g. multi-unit glycans) the fragment atom number is the itp index
    unique = all(len(index) == 1 for index in names.values())
    def itp_index(number):
        if unique:
            return names[atom_names[number]][0] if atom_names[number] in names else None
        return number
    def indices(quartet):
        index = [itp_index(x) for x in quartet]
        return None if None in index else index
#### a carbon with three neighbours (hydrogens included) is sp2; two bonded sp2 carbons form a
#### C=C (or aromatic) bond, while an ester carbonyl carbon is bonded to an sp3 carbon
    h_tree = cKDTree(np.array(hydrogens)) if hydrogens else None
    def neighbours(number):
        count = len(bonded[number])
        if h_tree is not None:
            count += len(h_tree.query_ball_point(coords[number], 1.25 * g_var.sf))
        return count
    sp2 = {number for number in coords if atom_names[number].startswith('C') and neighbours(number) == 3}
    restraints = []
    for a in coords:
        for b in bonded[a]:
            if b <= a or a not in sp2 or b not in sp2:
                continue
            for i in bonded[a] - {b}:
                for l in bonded[b] - {a}:
                    index = indices((i, a, b, l))
                    if index:
                        phi = np.degrees(at_mod.dihedral(*[coords[x] for x in (i, a, b, l)]))
                        restraints.append(index + [phi, 10.0, 1000.0])
#### amide and ester bonds (a carbonyl carbon bonded to an N or O that has a second heavy neighbour):
#### the carbonyl and its N/O substituent usually sit in different beads, so nothing in the placement
#### fixes the torsion about the C(=O)-N/O bond and minimisation leaves it cis or twisted. Each is held
#### at its fragment (trans) geometry like a C=C bond
        if a not in sp2:
            continue
        for b in bonded[a]:
            if atom_names[b][0] not in 'NO' or len(bonded[b]) != 2:
                continue
            for i in bonded[a] - {b}:
                for l in bonded[b] - {a}:
                    index = indices((i, a, b, l))
                    if index:
                        phi = np.degrees(at_mod.dihedral(*[coords[x] for x in (i, a, b, l)]))
                        restraints.append(index + [phi, 15.0, 1000.0])
#### saturated six-membered rings (sugars, inositol, steroid rings) that are chairs in the
#### fragment: their ring torsions are held too, so the chair (and which chair) survives
    for ring in at_mod.six_membered_rings(bonded):
        if any(atom in sp2 or (atom_names[atom].startswith('C') and neighbours(atom) != 4) for atom in ring):
            continue
        theta, amplitude = at_mod.ring_pucker_theta([coords[atom] for atom in ring])
        if amplitude < 0.3 * g_var.sf or 25 < theta < 155:
            continue
        for k in range(6):
            quartet = [ring[(k + m) % 6] for m in range(4)]
            index = indices(quartet)
            if index:
                phi = np.degrees(at_mod.dihedral(*[coords[x] for x in quartet]))
                restraints.append(index + [phi, 15.0, 1000.0])
#### sp3 stereocentres (a carbon with three or four heavy neighbours and at most one hydrogen): the
#### improper of its first three heavy neighbours and itself keeps the fragment's sign, so a centre
#### whose substituents sit in different beads cannot come out inverted. Its force constant is far
#### higher than the others: the stretched bonds between freshly placed beads pull hard enough to drag
#### a substituent through to the wrong side against a weaker restraint. Its window (+-15 deg about the
#### fragment's ~35 deg improper) also keeps the centre from being flattened
    for c in coords:
        if not atom_names[c].startswith('C') or len(bonded[c]) < 3 or neighbours(c) != 4:
            continue
        heavy = sorted(bonded[c], key=lambda x: (itp_index(x) is None, itp_index(x) or 0))[:3]
        index = indices(heavy + [c])
        if not index:
            continue
        phi = np.degrees(at_mod.dihedral(*[coords[x] for x in heavy + [c]]))
        if abs(phi) >= 10:
            restraints.append(index + [phi, 15.0, 'CHIRAL_K'])
#### a methine hydrogen is held on its side of the same three heavy neighbours: with only the carbon
#### restrained, the heavy atoms can splay flat and push the hydrogen through to their face. It only
#### guards the side, so it takes the ordinary force constant: at CHIRAL_K it fights the carbon's own
#### restraint on a flattened centre and the minimisation stalls
            if h_tree is not None and len(bonded[c]) == 3:
                h = [h_numbers[k] for k in h_tree.query_ball_point(coords[c], 1.25 * g_var.sf)]
                h_index = indices(heavy + h[:1]) if len(h) == 1 else None
                if h_index:
                    h_phi = np.degrees(at_mod.dihedral(*[coords[x] for x in heavy] + [hydrogens[h_numbers.index(h[0])]]))
                    restraints.append(h_index + [h_phi, 15.0, 1000.0])
    return restraints

def write_cisres_file(file_name, restraints):
    with open(file_name, 'w') as cisres:
        cisres.write('; holds double bonds, chair rings and stereocentres at the fragment geometry during CG2AT minimisation/NVT\n')
#### the stereocentre force constant is a macro: the first, soft pass of the per-residue minimisation
#### sets it low (see minimise_merged); everywhere else it takes this default
        cisres.write('#ifndef CHIRAL_K\n#define CHIRAL_K 20000.0\n#endif\n')
        cisres.write('[ dihedral_restraints ]\n; ai   aj   ak   al  type     phi  dphi   kfac\n')
        for ai, aj, ak, al, phi, dphi, kfac in restraints:
            kfac = kfac if isinstance(kfac, str) else '{:7.1f}'.format(kfac)
#### space-separated: fixed 5-wide columns ran together above atom 9999 (a large PGL molecule)
            cisres.write('{:5d} {:5d} {:5d} {:5d}    1 {:8.2f}  {:4.1f}  {}\n'.format(ai, aj, ak, al, phi, dphi, kfac))

#### referenced when a topology has no restraints, so the CISRES define is never reported as unused
CISRES_UNUSED = '#ifdef CISRES\n; no double-bond, ring or stereocentre restraints\n#endif\n'

def cisres_include(residue_type):
    return '#ifdef CISRES\n#include \"'+cisres_itp_name(residue_type)+'\"\n#endif\n'

def pdb2gmx_minimise(chain, pdb2gmx_selections, res_type, q=None):
    os.chdir(g_var.working_dir+'/'+res_type)
    if not os.path.exists(res_type+'_de_novo_'+str(chain)+'_gmx.pdb'):
        pdb2gmx_chain(chain, 'de_novo_', res_type, ' << EOF \n1\n'+str(pdb2gmx_selections[chain][0])+'\n'+str(pdb2gmx_selections[chain][1]))
    if not os.path.exists(res_type+'_de_novo_'+str(chain)+'_gmx_checked.pdb'):
        at_mod.check_overlap_chain(chain, 'de_novo_', res_type)
    if g_var.user_at_input and not os.path.exists(res_type+'_aligned_'+str(chain)+'_gmx_checked.pdb') and res_type == 'PROTEIN':
        pdb2gmx_selections[chain] = histidine_protonation(chain, 'de_novo_', pdb2gmx_selections[chain])
        pdb2gmx_chain(chain, 'aligned_', res_type, pdb2gmx_selections[chain])
        at_mod.check_overlap_chain(chain, 'aligned_', res_type)
    minimise_protein_chain(chain, 'de_novo_', res_type)
    if g_var.user_at_input and res_type == 'PROTEIN':
        minimise_protein_chain(chain, 'aligned_', res_type)
    if q is not None:
        q.put(chain)
    return chain


def histidine_protonation(chain, input, chain_ter):
#### reads protonation state of histidine from itp file
    histidines=[]
    with open('PROTEIN_'+input+str(chain)+'.top', 'r') as top_input:
        for line in top_input.readlines():
            if line.startswith('; residue'):
                if line.split()[5] in ['HSD','HID', 'HISD']:
                    histidines.append(0)
                elif line.split()[5] in ['HSE', 'HIE', 'HISE']:
                    histidines.append(1)
                elif line.split()[5] in ['HSP','HIS1', 'HISP']:
                    histidines.append(2)
    pdb2gmx_selections='-his << EOF \n1'
    for his in histidines:
        pdb2gmx_selections+='\n'+str(his)
    pdb2gmx_selections+='\n'+str(chain_ter[0])+'\n'+str(chain_ter[1])
    return pdb2gmx_selections


### interactive terminal residue selection
def ask_ter_question(residue, options, chain):
    print('\n please select species for '+residue+' residue in chain '+str(chain))
    print('\nPlease select an option from below:\n')
    print('{0:^20}{1:^30}'.format('Selection','termini'))
    print('{0:^20}{1:^30}'.format('---------','----------'))
    sel=[]
    for selection, ter in enumerate(options):
        sel.append(ter)
        print('{0:^20}{1:^30}'.format(selection,ter))
    while True:
        try:
            number = int(input('\nPlease select an option: '))
            if number < len(options):
                return number
        except KeyboardInterrupt:
            raise KeyboardInterrupt
        except BaseException:
            print("Oops! That was an invalid choice.")

def ask_terminal(sys_info, residue_type):
    system_ter=[]
    for chain in range(g_var.system[residue_type]):
        chain_ter=[]
        ter_name=['n','c']
        for ter_val,  ter_residue in enumerate(sys_info[chain]):
            if g_var.args.ter:
                chain_ter.append(ask_ter_question(g_var.res_top[ter_residue]['RESIDUE'][0], g_var.termini_selections[ter_name[ter_val]][g_var.res_top[ter_residue]['RESIDUE'][0]], chain))
            elif ter_residue in terminal_PTMs and ter_val == 0:
                # PTM with no modification
                chain_ter.extend(['6', '0'])
            elif len(chain_ter)!=2:
                chain_ter.append('0')
        system_ter.append(chain_ter)
    return system_ter

def run_parallel_pdb2gmx_min(res_type: str, sys_info: dict) -> None:
    """Run pdb2gmx and minimisation for every chain of res_type sequentially.

pdb2gmx and minimisation are run serially — GROMACS uses its own internal
    threading, so a process pool would oversubscribe CPUs and cause failures.
    """
    os.chdir(g_var.working_dir + res_type)
    make_min(res_type)
    gen.folder_copy_and_check(
        g_var.forcefield_location + g_var.forcefield,
        g_var.working_dir + res_type + '/' + g_var.forcefield + '/.',
    )
    gen.file_copy_and_check(
        g_var.forcefield_location + g_var.forcefield + '/residuetypes.dat',
        g_var.working_dir + res_type + '/residuetypes.dat',
    )
    pdb2gmx_selections = ask_terminal(sys_info, res_type)
    total = g_var.system[res_type]
    for chain in range(total):
        gen.print_progress(f'pdb2gmx/minimisation ({res_type})', chain + 1, total)
        pdb2gmx_minimise(chain, pdb2gmx_selections, res_type, None)
    gen.finish_progress(f'pdb2gmx/minimisation ({res_type})', total)
    print('pdb2gmx/minimisation completed on residue type: ' + res_type + '\n')

def pdb2gmx_chain(chain, input,res_type, pdb2gmx_selections):
#### pdb2gmx on on protein chain, creates the topologies
    ter = ' -ter '
    gromacs([g_var.args.gmx+' pdb2gmx -f '+res_type+'_'+input+str(chain)+'.pdb -o '+res_type+'_'+input+str(chain)+'_gmx.pdb -water none \
    -p '+res_type+'_'+input+str(chain)+'.top  -i '+res_type+'_'+str(chain)+'_posre.itp '+g_var.vs+ter+pdb2gmx_selections+'\nEOF', ''+res_type+'_'+input+str(chain)+'_gmx.pdb']) #### single chains
#### converts the topology file and processes it into a itp file
    convert_topology(res_type+'_'+input, chain, res_type)
#### writes topology overview for each chain 
    write_topol(res_type+'_'+input, 1, str(chain))
#### writes restraints file for each chain
    if res_type == 'PROTEIN':
        write_posres(chain)

def minimise_protein_chain(chain, input, res_type):
    #### grompps each protein chain
    gromacs([g_var.args.gmx+' grompp '+
                '-f em_'+res_type+'.mdp '+
                '-p topol_'+res_type+'_'+input+str(chain)+'.top '+
                '-c '+res_type+'_'+input+str(chain)+'_gmx_checked.pdb '+
                '-o MIN/'+res_type+'_'+input+str(chain)+' '+
                '-maxwarn 1 ', 'MIN/'+res_type+'_'+input+str(chain)+'.tpr'])
#### minimises chain
    os.chdir('MIN')
    # removed flag -nt 1
    gromacs([g_var.args.gmx+' mdrun -ntmpi 1 -v -deffnm '+res_type+'_'+input+str(chain)+' -c '+res_type+'_'+input+str(chain)+'.pdb', res_type+'_'+input+str(chain)+'.pdb'])
    os.chdir('..')  


def posres_header(file_write):
        posres_output = open(file_write, 'w')
        posres_output.write('[ position_restraints ]\n; atom  type      fx      fy      fz\n')
        return posres_output

def write_posres(chain):
#### if not posres file exist create one
    very_low_posres = posres_header(g_var.working_dir+'PROTEIN/PROTEIN_'+str(chain)+'_very_low_posre.itp')
    low_posres = posres_header(g_var.working_dir+'PROTEIN/PROTEIN_'+str(chain)+'_low_posre.itp')
    mid_posres = posres_header(g_var.working_dir+'PROTEIN/PROTEIN_'+str(chain)+'_mid_posre.itp')
    high_posres = posres_header(g_var.working_dir+'PROTEIN/PROTEIN_'+str(chain)+'_high_posre.itp')
    very_high_posres = posres_header(g_var.working_dir+'PROTEIN/PROTEIN_'+str(chain)+'_very_high_posre.itp')
    ultra_posres = posres_header(g_var.working_dir+'PROTEIN/PROTEIN_'+str(chain)+'_ultra_posre.itp')
    ca_posres = posres_header(g_var.working_dir+'PROTEIN/PROTEIN_'+str(chain)+'_ca_posre.itp')
    #### read in each chain from after pdb2gmx 
    with open(g_var.working_dir+'PROTEIN/PROTEIN_de_novo_'+str(chain)+'_gmx.pdb', 'r') as pdb_input:
        at_counter=0
        for line in pdb_input.readlines():
            if line.startswith('ATOM'):
                line_sep = gen.pdbatom(line)
                at_counter+=1
            #### if atom is in the restraint list for that residue add to position restraint file
                if line_sep['atom_name'] == 'CA':
                    ca_posres.write(str(at_counter)+'     1  1000  1000  1000\n')
                if not gen.is_hydrogen(line_sep['atom_name']):
                    very_low_posres.write(str(at_counter)+'     1  200  200  200\n')
                    low_posres.write(str(at_counter)+'     1  750  750  750\n')
                    mid_posres.write(str(at_counter)+'     1  1500  1500  1500\n')
                    high_posres.write(str(at_counter)+'     1  3000  3000  3000\n')
                    very_high_posres.write(str(at_counter)+'     1  6000  6000  6000\n')
                    ultra_posres.write(str(at_counter)+'     1  10000  10000  10000\n')

def convert_topology(topol, protein_number, res_type):
#### reads in topology 
    if os.path.exists(topol+str(protein_number)+'.top'):
        read=False
        mol_type=False
        if not os.path.exists(topol+str(protein_number)+'.itp'):
            if g_var.args.v >= 1:
                print(f'Generating {res_type} chain {protein_number} itp from topology')
            with open(topol+str(protein_number)+'.itp', 'w') as itp_write:

                for line in open(topol+str(protein_number)+'.top', 'r').readlines():
                    # print(line)
                #### copies between moleculetype and position restraint section
                    if len(line.split()) > 1: 
                        if read == False and line.split()[1] == 'moleculetype':
                            read = True
                        if line.split()[0]== '[' and line.split()[1] == 'moleculetype' and read:
                            mol_type = True
                        elif line.split()[0]== '[' and line.split()[1] == 'atoms' and read:
                            mol_type = False
                        elif mol_type:
                            if not line.startswith(';'):
                                line = '{0}       {1:20}'.format(res_type.lower()+'_'+str(protein_number), line.split()[1])
                        if read == True and line.split()[1] == 'POSRES':
                            read = False
                #### writes to itp file copied section          
                    if read:
                        # print(line)
                        itp_write.write(line)
                if res_type in ['PROTEIN']:
                #### adds position restraint section to end of itp file         
                    itp_write.write('#ifdef POSRES\n#include \"'+res_type+'_'+str(protein_number)+'_posre.itp\"\n#endif\n') 
                    itp_write.write('#ifdef POSRESCA\n#include \"'+res_type+'_'+str(protein_number)+'_ca_posre.itp\"\n#endif\n') 
                    itp_write.write('#ifdef VERY_LOWPOSRES\n#include \"'+res_type+'_'+str(protein_number)+'_very_low_posre.itp\"\n#endif\n')
                    itp_write.write('#ifdef LOWPOSRES\n#include \"'+res_type+'_'+str(protein_number)+'_low_posre.itp\"\n#endif\n')
                    itp_write.write('#ifdef MIDPOSRES\n#include \"'+res_type+'_'+str(protein_number)+'_mid_posre.itp\"\n#endif\n')
                    itp_write.write('#ifdef HIGHPOSRES\n#include \"'+res_type+'_'+str(protein_number)+'_high_posre.itp\"\n#endif\n')
                    itp_write.write('#ifdef VERY_HIGHPOSRES\n#include \"'+res_type+'_'+str(protein_number)+'_very_high_posre.itp\"\n#endif\n')
                    itp_write.write('#ifdef ULTRAPOSRES\n#include \"'+res_type+'_'+str(protein_number)+'_ultra_posre.itp\"\n#endif\n')
                    if g_var.args.refine is not None:
                        itp_write.write('#ifdef DIHEDRALPOSRES\n#include \"'+res_type+'_'+str(protein_number)+'_dihre.itp\"\n#endif\n')
    else:
        raise InputError('cannot find: '+topol+str(protein_number)+'.top')

def write_topol(residue_type, residue_number, chain):
#### open topology file
    found=False
    with open('topol_'+residue_type+chain+'.top', 'w') as topol_write:
    #### add standard headers may need to be changed dependant on forcefield
        topol_write.write('; Include force field parameters\n#include \"../FINAL/'+g_var.forcefield+'/forcefield.itp\"\n')
    #### add location of residue topology file absolute file locations
        if residue_type in g_var.sol_residues+g_var.ion_residues+g_var.np_residues:
            for directory in g_var.sol_directories+g_var.ion_directories+g_var.np_directories:
                if os.path.exists(directory[0]+residue_type+'/'+gen.swap_to_solvent(residue_type)+'.itp'):
                    itp_file = directory[0]+residue_type+'/'+gen.swap_to_solvent(residue_type)+'.itp'
                    topol_write.write('#include \"'+itp_file+'\"')
                    if residue_type in g_var.np_residues:
                        if write_cisres(residue_type, itp_file):
                            topol_write.write('\n'+cisres_include(residue_type))
                        else:
                            topol_write.write('\n'+CISRES_UNUSED)
                    found=True
                    break
            if not found:
                raise InputError('cannot find itp: '+residue_type+'/'+gen.swap_to_solvent(residue_type)+'.itp')
        elif os.path.exists(g_var.working_dir+'/'+residue_type.split('_')[0]+'/'+residue_type+chain+'.itp'):
            topol_write.write('#include \"'+residue_type+chain+'.itp\"\n')
        else:
            raise InputError('cannot find itp: '+residue_type+'/'+residue_type+chain)
    #### topology section headers
        topol_write.write('\n\n[ system ]\n; Name\nSomething clever....\n\n[ molecules ]\n; Compound        #mols\n')
    #### individual number of residues
        if residue_type.split('_')[0] in ['PROTEIN', 'OTHER']:
             residue_type=residue_type.split('_')[0]+'_'
        residue_type = gen.swap_to_solvent(residue_type)
        topol_write.write(residue_type+chain+'    '+str(residue_number))


#################################################################   Non protein

def report_complete(func, size, resid):
    if np.round((size/resid)*100,2).is_integer():
        print('Running '+func+' on '+str(resid)+' molecules. Percentage complete: ',np.round((size/resid)*100,2),'%', end='\r')
    time.sleep(0.1)

def minimise_merged(residue_type, input_file):
#### write topology for merged system    
    os.chdir(g_var.working_dir+residue_type)
    make_min(residue_type)
    write_topol(residue_type, g_var.system[residue_type], '')
#### stereocentre restraints strong enough to stop inversions stall steepest descent while the bonds
#### between freshly placed beads are still badly stretched, so a non-protein residue is first
#### minimised with them soft, any centre that came out inverted is mended on the relaxed structure,
#### and the strong restraints are applied from there
    restrained = residue_type in g_var.np_residues and os.path.exists(cisres_itp_name(residue_type))
    if restrained:
#### a chain fitted through a neighbour's ring (e.g. a sugar of a packed glycolipid) cannot be pulled
#### out by minimisation: the ring stretches around it and steepest descent stalls. Those few bonds are
#### moved out past the ring's edge first
        unthreaded = residue_type+'_all_unthreaded.pdb'
        if not os.path.exists(unthreaded):
            threaded = at_mod.unthread_rings(residue_type, input_file, unthreaded)
            if threaded:
                print('\n'+residue_type+': '+str(threaded)+' bonds placed through a ring were moved out before minimisation')
        input_file = unthreaded
        soft_input = soft_minimise(residue_type, input_file)
        if soft_input:
            input_file = soft_input
    success, converged = strong_minimise(residue_type, input_file, 'min')
#### a soft pass can converge with a centre dragged through by a substituent placed on the wrong side;
#### mended by reflection, that centre is left splayed flat and the strong pass stalls on it. Or the strong
#### pass converges with a ring held open by its own restraints. The few molecules caught like that
#### (at_mod.trapped) go back to their own fit to the CG beads, among their now relaxed neighbours, and
#### the soft and strong passes are repeated from there (once). No molecule is replaced by a whole-
#### fragment fit, which would throw away the conformation built from the CG beads
    source = residue_type+'_merged.pdb' if converged else input_file
    if restrained and os.path.exists(source):
        mended = at_mod.replace_trapped_molecules(residue_type, source, unthreaded, residue_type+'_merged_mended.pdb')
        if mended:
            print('\n'+residue_type+': '+str(mended)+' molecules trapped in the minimisation were put back to their CG fit and minimised again')
            soft_pdb, soft_converged = em_pass(residue_type, 'em_'+residue_type+'_soft.mdp', '-DCISRES -DCHIRAL_K=1000.0',
                                               residue_type+'_merged_mended.pdb', 'mended_soft')
#### if the minimisation from the mended structure does not converge, the structure from before is kept
            rescued = False
            if soft_pdb and soft_converged:
                at_mod.correct_minimised_residue(residue_type, soft_pdb, residue_type+'_merged_mended_soft_fixed.pdb')
#### gromacs() skips a command whose output exists, so the stalled structure is moved aside first
                if os.path.exists(residue_type+'_merged.pdb'):
                    os.rename(residue_type+'_merged.pdb', residue_type+'_merged_min_stalled.pdb')
                rescue_success, rescued = strong_minimise(residue_type, residue_type+'_merged_mended_soft_fixed.pdb', 'mended_min')
                if rescued:
                    success, converged = rescue_success, rescued
                elif os.path.exists(residue_type+'_merged_min_stalled.pdb'):
                    if os.path.exists(residue_type+'_merged.pdb'):
                        os.replace(residue_type+'_merged.pdb', residue_type+'_merged_mended_failed.pdb')
                    os.replace(residue_type+'_merged_min_stalled.pdb', residue_type+'_merged.pdb')
            if not rescued:
                print('\n'+residue_type+': re-minimising '+str(mended)+' trapped molecules from their CG fit did not converge '
                      '(see '+g_var.working_dir+residue_type+'/MIN); the minimised structure from before is kept')
#### a molecule still trapped (e.g. one that walked back into the same trap from its bead fit) has its
#### rigid groups restored where they sit (at_mod.restore_trapped_groups) and the strong pass is run once
#### more; that result is kept if it leaves fewer molecules trapped
    if restrained and os.path.exists(residue_type+'_merged.pdb') and not os.path.exists(residue_type+'_merged_restored.pdb'):
        before = at_mod.count_trapped(residue_type, residue_type+'_merged.pdb')
        if before:
            at_mod.restore_trapped_groups(residue_type, residue_type+'_merged.pdb', residue_type+'_merged_restored.pdb')
            os.rename(residue_type+'_merged.pdb', residue_type+'_merged_before_restore.pdb')
            restore_success, restore_converged = strong_minimise(residue_type, residue_type+'_merged_restored.pdb', 'restored_min')
            after = at_mod.count_trapped(residue_type, residue_type+'_merged.pdb') if os.path.exists(residue_type+'_merged.pdb') else before
            if after < before:
                success, converged = restore_success, restore_converged
                print('\n'+residue_type+': '+str(before)+' molecules still trapped had their rigid groups restored in place; '+str(after)+' left')
            else:
                if os.path.exists(residue_type+'_merged.pdb'):
                    os.replace(residue_type+'_merged.pdb', residue_type+'_merged_restore_failed.pdb')
                os.replace(residue_type+'_merged_before_restore.pdb', residue_type+'_merged.pdb')
#### a molecule still trapped is replaced by the library molecule steered onto it (steer_molecule): every
#### stereocentre comes from the fragment, the conformation from the trapped molecule. Kept if it leaves
#### fewer molecules trapped after the strong minimisation with the neighbours
#### Repeated (up to STEER_ROUNDS) while it helps: the strong minimisation after a round can leave a molecule
#### trapped that was not before (pushed by a replaced neighbour), and the next round steers that one
    if restrained and os.path.exists(residue_type+'_merged.pdb') and not os.path.exists(residue_type+'_merged_steered_1.pdb'):
        after = at_mod.count_trapped(residue_type, residue_type+'_merged.pdb')
        for round_number in range(1, STEER_ROUNDS + 1):
            before = after
            if not before:
                break
            tag = str(round_number)
            steered = steer_trapped_molecules(residue_type, residue_type+'_merged.pdb', residue_type+'_merged_steered_'+tag+'.pdb',
                                              'r'+tag+'_')
            if not steered:
                break
            at_mod.unthread_rings(residue_type, residue_type+'_merged_steered_'+tag+'.pdb', residue_type+'_merged_steered_'+tag+'.pdb')
            os.rename(residue_type+'_merged.pdb', residue_type+'_merged_before_steer_'+tag+'.pdb')
            steer_success, steer_converged = strong_minimise(residue_type, residue_type+'_merged_steered_'+tag+'.pdb', 'steered_min_'+tag)
            after = at_mod.count_trapped(residue_type, residue_type+'_merged.pdb') if os.path.exists(residue_type+'_merged.pdb') else before
            if after < before:
                success, converged = steer_success, steer_converged
                print('\n'+residue_type+': steering round '+tag+': '+str(steered)+' of '+str(before)+' molecules still trapped were '
                      'replaced by the library molecule steered onto them; '+str(after)+' left')
            else:
                if os.path.exists(residue_type+'_merged.pdb'):
                    os.replace(residue_type+'_merged.pdb', residue_type+'_merged_steer_failed_'+tag+'.pdb')
                os.replace(residue_type+'_merged_before_steer_'+tag+'.pdb', residue_type+'_merged.pdb')
                after = before
                break
        if restrained and after:
                print('\nWarning: '+residue_type+': '+str(after)+' molecules are still trapped (a ring held open or a centre squashed '
                      'or inverted; see '+g_var.working_dir+residue_type+'/'+residue_type+'_merged.pdb)')
#### how far each molecule has moved from the CG beads it was built from
    if residue_type in g_var.np_residues and os.path.exists(residue_type+'_merged.pdb'):
        report_cg_fidelity(residue_type, residue_type+'_merged.pdb')
#### CISRES holds each C=C at its fragment dihedral; one that still came out trans (e.g. placed across
#### the barrier) is reported, not mended
    if restrained and os.path.exists(residue_type+'_merged.pdb'):
        turned, checked, molecules = at_mod.trans_double_bonds(residue_type, residue_type+'_merged.pdb')
        if turned:
            print('\nWarning: '+residue_type+': '+str(turned)+' of '+str(checked)+' cis double-bond dihedrals came out trans, in '
                  +str(molecules)+' molecules ('+g_var.working_dir+residue_type+'/'+residue_type+'_merged.pdb)')
    os.chdir(g_var.working_dir)
    return success

#### (force constant kJ/mol/nm2, MD steps at 1 fs; 0 steps = steepest descents) for steering a trapped molecule
STEER_STAGES = [(1000, 0), (1000, 6000), (5000, 4000), (20000, 0)]   # MD at 0.5 fs (1 fs blew up in the
                                                                     # step from 1000 to 5000 kJ/mol/nm2)
STEER_TIMEOUT = 300   # s for any one steering grompp/mdrun: a run that has gone to NaN can hang in its pair search
STEER_ROUNDS = 3

#### then, with its neighbours frozen around it: (force constant, MD steps at 0.5 fs; 0 steps = steepest descents)
STEER_ENV_STAGES = [(20000, 0), (20000, 2000), (20000, 0)]

def steer_mdp(name, k, steps, frozen=False, dt=0.001):
    with open(name, 'w') as mdp:
        if frozen:
            mdp.write('freezegrps = Environment\nfreezedim = Y Y Y\n')
        mdp.write('define = -DCISRES -DSTEERPOSRE -DSTEER_K='+str(k)+'\n')
        if steps:
            mdp.write('integrator = md\ndt = '+str(dt)+'\nnsteps = '+str(steps)+'\ntcoupl = v-rescale\ntc-grps = System\n'
                      'tau-t = 0.1\nref-t = 300\ngen-vel = yes\ngen-temp = 300\nconstraints = h-bonds\n')
        else:
            mdp.write('integrator = steep\nnsteps = 2000\nemtol = 100\nemstep = 0.001\n')
#### one molecule in a large box: reaction field screened as in water (epsilon-r 80) so its own charged
#### groups (e.g. the phosphates and carboxylates of LPS) do not pull it out of shape in vacuum
        mdp.write('cutoff-scheme = Verlet\ncoulombtype = reaction-field\nepsilon-r = 80\nepsilon-rf = 0\n'
                  'rcoulomb = 1.2\nrvdw = 1.2\npbc = xyz\nrefcoord-scaling = no\n')

def write_steer_gro(name, coords, names, residue_type, box):
    with open(name, 'w') as gro:
        gro.write('steer\n'+str(len(names))+'\n')
        for p, (atom, xyz) in enumerate(zip(names, coords)):
            gro.write('{:5d}{:<5s}{:>5s}{:5d}{:8.3f}{:8.3f}{:8.3f}\n'.format(1, residue_type[:5], atom[:5], (p + 1) % 100000,
                                                                     *(xyz / 10.0)))
        gro.write('{:10.5f}{:10.5f}{:10.5f}\n'.format(box, box, box))

def read_steer_gro(name, n_atoms):
    with open(name) as gro:
        rows = gro.readlines()[2:2 + n_atoms]
    return np.array([[float(r[20:28]), float(r[28:36]), float(r[36:44])] for r in rows]) * 10.0

def run_steer_stages(prefix, stages, start, topology, frozen=False, dt=0.001):
#### grompp + mdrun for each (force constant, steps) stage from the gro file start, restrained to target.gro;
#### returns the last stage's gro file, or None if a stage failed
    previous = start
    env = dict(os.environ, OMP_NUM_THREADS='1')
    for k, (force, steps) in enumerate(stages):
        stage = prefix+str(k)
        steer_mdp(stage+'.mdp', force, steps, frozen=frozen, dt=dt)
        command = [g_var.args.gmx, 'grompp', '-f', stage+'.mdp', '-c', previous, '-r', prefix+'target.gro', '-p', topology,
                   '-o', stage, '-po', stage+'_out.mdp', '-maxwarn', '3'] + (['-n', 'steer.ndx'] if frozen else [])
        with open('gromacs_outputs', 'a') as log:
            try:
                subprocess.run(command, stdout=log, stderr=log, env=env, timeout=STEER_TIMEOUT)
                subprocess.run([g_var.args.gmx, 'mdrun', '-deffnm', stage, '-ntmpi', '1', '-ntomp', '1', '-nb', 'cpu', '-pin', 'off'],
                               stdout=log, stderr=log, env=env, timeout=STEER_TIMEOUT)
            except subprocess.TimeoutExpired:
                log.write('\n# stopped after '+str(STEER_TIMEOUT)+' s (a run gone to NaN can hang)\n')
                return None
        if not os.path.exists(stage+'.gro'):
            return None
        previous = stage+'.gro'
    return previous

def _steer_once(residue_type, residue, frag_template, sites, folder, environment=(), depth=1):
#### steers the library molecule onto one trapped molecule: the whole-molecule fragment (every
#### stereocentre right by construction) is superposed on the trapped molecule's heavy atoms away from
#### the defect, then minimised and run briefly on its own with position restraints (rising force
#### constants) to the trapped molecule's coordinates on every heavy atom except the defect site, and with
#### the CISRES restraints that hold its stereocentres, rings and double bonds. It takes the trapped
#### molecule's conformation, from its CG beads, without its defect. The result is then relaxed among its
#### neighbouring molecules (environment: whole, in its periodic image, itp order), frozen, so the defect
#### site, which is not restrained, is not left inside a neighbour. Returns the new residue, or None
    position, names = at_mod.molecule_itp_order(residue_type, frag_template)
    n_atoms = len(names)
    frag_xyz = {number: np.array(atom['coord'], dtype=float) / g_var.sf
                for group in frag_template.values() for bead in group.values() for number, atom in bead.items()}
    by_position = {p: number for number, p in position.items() if p}
    if sorted(by_position) != list(range(1, n_atoms + 1)) or any(by_position[p] not in residue for p in by_position):
        return None
    heavy = [n for n in residue if n in frag_xyz and not gen.is_hydrogen(at_mod.frag_atom_name(frag_template, n))]
#### the unrestrained region reaches one bond further than the defect site and takes in any six-membered ring it
#### touches: restraining the atoms just beyond the site to the trapped coordinates (e.g. the rest of a sugar
#### ring folded the wrong way) rebuilds the same defect in the library molecule
    _, bonded = at_mod.fragment_template(residue_type, frag_template)
    free = set(sites)
    for _ in range(depth):
        free.update([x for atom in free for x in bonded.get(atom, ())])
    for ring in at_mod.six_membered_rings(bonded):
        if free.intersection(ring):
            free.update(ring)
    fit = [n for n in heavy if n not in free]
    if len(fit) < 3:
        return None
    P = np.array([frag_xyz[n] for n in fit])
    Q = np.array([residue[n]['coord'] for n in fit], dtype=float)
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    rot = at_mod.kabsch_rotate(P - pc, Q - qc)
    start = np.array([(frag_xyz[by_position[p]] - pc).dot(rot) + qc for p in range(1, n_atoms + 1)])
    target = np.array([np.array(residue[by_position[p]]['coord'], dtype=float) for p in range(1, n_atoms + 1)])
    environment = [np.asarray(m, dtype=float) for m in environment]
    env_xyz = np.vstack(environment) if environment else np.zeros((0, 3))
    box = float(np.ptp(np.vstack([target, env_xyz]), axis=0).max()) / 10.0 + 4.0
    offset = np.full(3, box * 5.0) - target.mean(axis=0)
    os.makedirs(folder, exist_ok=True)
    here = os.getcwd()
    with open('topol_'+residue_type+'.top') as top:
        header = top.read().split('[ system ]')[0]
    header = header.replace('#include "../FINAL/', '#include "'+os.path.abspath('../FINAL')+'/')
    header = header.replace('#include "'+cisres_itp_name(residue_type)+'"', '#include "'+os.path.abspath(cisres_itp_name(residue_type))+'"')
    molecule = gen.swap_to_solvent(residue_type)
    os.chdir(folder)
    try:
        for name, count in (('topol.top', 1), ('topol_env.top', 1 + len(environment))):
            with open(name, 'w') as top:
                top.write(header+'#ifdef STEERPOSRE\n#include "steer_posre.itp"\n#endif\n\n[ system ]\nsteer\n\n[ molecules ]\n'
                          +molecule+'    '+str(count)+'\n')
        with open('steer_posre.itp', 'w') as posre:
            posre.write('[ position_restraints ]\n')
            for p in range(1, n_atoms + 1):
                if by_position[p] in fit:
                    posre.write('{:6d}     1  STEER_K  STEER_K  STEER_K\n'.format(p))
#### 1. on its own
        write_steer_gro('start.gro', start + offset, names, residue_type, box)
        write_steer_gro('steer_target.gro', target + offset, names, residue_type, box)
        result = run_steer_stages('steer_', STEER_STAGES, 'start.gro', 'topol.top', dt=0.0005)
        if result is None:
            return None
        xyz = read_steer_gro(result, n_atoms)
#### 2. among its frozen neighbours (index groups 15 numbers to a line, as GROMACS writes them: it reads a
#### long line in pieces and can split a number); if this fails the result on its own is kept
        if environment:
            def group(name, numbers):
                numbers = [str(i) for i in numbers]
                return '[ '+name+' ]\n'+''.join(' '.join(numbers[k:k + 15])+'\n' for k in range(0, len(numbers), 15))
            total = n_atoms * (1 + len(environment))
            with open('steer.ndx', 'w') as ndx:
                ndx.write(group('System', range(1, total + 1)))
                ndx.write(group('Environment', range(n_atoms + 1, total + 1)))
            all_names = names * (1 + len(environment))
            write_steer_gro('env_start.gro', np.vstack([xyz, env_xyz + offset]), all_names, residue_type, box)
            write_steer_gro('env_target.gro', np.vstack([target, env_xyz]) + offset, all_names, residue_type, box)
            result = run_steer_stages('env_', STEER_ENV_STAGES, 'env_start.gro', 'topol_env.top', frozen=True, dt=0.0005)
            if result is not None:
                relaxed = read_steer_gro(result, n_atoms)
                if np.isfinite(relaxed).all():
                    xyz = relaxed
        xyz = xyz - offset
    finally:
        os.chdir(here)
    if not np.isfinite(xyz).all():
        return None
    steered = {number: {'coord': xyz[p - 1]} for p, number in by_position.items()}
    for number in residue:
        if number not in steered:
            steered[number] = residue[number]
    return None if at_mod.trapped(steered, residue_type, frag_template) else steered

STEER_DEPTHS = (1, 3, 6)   # bonds beyond the defect site left unrestrained, tried in turn

def steer_molecule(residue_type, residue, frag_template, sites, folder, environment=()):
#### _steer_once with the unrestrained region widened step by step (STEER_DEPTHS) while the result is still
#### trapped: e.g. an acyl chain placed where a methine hydrogen belongs holds its nitrogen on the wrong side
#### of the ring unless the chain is free to move too. Returns the first result that is not trapped, or None
    for k, depth in enumerate(STEER_DEPTHS):
        result = _steer_once(residue_type, residue, frag_template, sites, folder+('' if k == 0 else '_d'+str(depth)),
                             environment, depth)
        if result is not None:
            return result
    return None

STEER_NEIGHBOURS = 12.0   # A: molecules this close to a trapped one are frozen around it while it is steered

def steer_trapped_molecules(residue_type, pdb_in, pdb_out, tag=''):
#### steer_molecule on every molecule of a per-residue structure that is trapped; returns the number replaced
    steered, count, index = [0], [0], [-1]
    with open(pdb_in) as pdb_input:
        lines = pdb_input.readlines()
    box = at_mod.pdb_box(lines)
    lengths = np.diag(box) if box is not None else None
    atoms = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines if l.startswith('ATOM')])
    def fix(residue, frag_template):
        index[0] += 1
        sites = at_mod.trap_sites(residue, residue_type, frag_template)
        if not sites:
            return residue
        count[0] += 1
        position, names = at_mod.molecule_itp_order(residue_type, frag_template)
        n_atoms = len(names)
        own = np.array([np.array(atom['coord'], dtype=float) for atom in residue.values()])
        centre = own.mean(axis=0)
        environment = []
        for m in range(len(atoms) // n_atoms):
            if m == index[0]:
                continue
            xyz = atoms[m * n_atoms:(m + 1) * n_atoms].copy()
            if lengths is not None:
                xyz -= lengths * np.round((xyz - xyz[0]) / lengths)
                xyz -= lengths * np.round((xyz.mean(axis=0) - centre) / lengths)
            if np.linalg.norm(xyz.mean(axis=0) - centre) > 60.0:
                continue
            if cKDTree(own).query(xyz, distance_upper_bound=STEER_NEIGHBOURS)[0].min() < STEER_NEIGHBOURS:
                environment.append(xyz)
        new = steer_molecule(residue_type, residue, frag_template, sites, 'STEER_TRAPPED/'+tag+str(count[0]), environment)
        if new is None:
            return residue
        steered[0] += 1
        return new
    at_mod.apply_per_molecule(residue_type, pdb_in, pdb_out, fix)
    return steered[0]

CG_FIDELITY_WARN = 3.0

def report_cg_fidelity(residue_type, pdb):
#### per-molecule RMSD of the all-atom bead centres to the CG beads; molecules beyond CG_FIDELITY_WARN (A)
#### are named in <residue>_cg_fidelity.dat and reported
    rmsd = at_mod.np_bead_rmsd(residue_type, pdb)
    if not rmsd:
        return rmsd
    far = [(k + 1, r) for k, r in enumerate(rmsd) if r > CG_FIDELITY_WARN]
    with open(residue_type+'_cg_fidelity.dat', 'w') as out:
        out.write('# molecule  bead RMSD to CG (A)\n')
        for k, r in enumerate(rmsd):
            out.write('{:8d}  {:6.2f}\n'.format(k + 1, r))
    print('\n'+residue_type+': bead RMSD to CG per molecule: median {:.2f} A, max {:.2f} A'.format(float(np.median(rmsd)), max(rmsd)))
    if far:
        print('Warning: '+residue_type+': '+str(len(far))+' of '+str(len(rmsd))+' molecules are more than '+str(CG_FIDELITY_WARN)+
              ' A from their CG beads (see '+g_var.working_dir+residue_type+'/'+residue_type+'_cg_fidelity.dat)')
    return rmsd

def _minimise_job(job):
    residue_type, input_file = job
    return residue_type, minimise_merged(residue_type, input_file)

def run_parallel_minimise(jobs):
#### minimises each non-protein residue type (its own folder and GROMACS runs) as a separate process,
#### largest first, with the cores split between them; returns {residue type: error flag}.
#### Forked, so each process starts from this one's state (g_var); one job, or a platform without
#### fork, runs in this process as before
    import multiprocessing as mp
    size = lambda job: os.path.getsize(job[1]) if os.path.exists(job[1]) else 0
    jobs = sorted(jobs, key=size, reverse=True)
#### the CPUs this process may run on (a SLURM or taskset allocation), not every core in the node
    cores = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else (os.cpu_count() or 1)
#### at most 3 at a time: a residue type's minimisation barely speeds up with more threads, so the
#### slowest type sets the floor, and beyond 3 side by side each job slows down (EptA in POPE/POPG/CARD
#### on 10 cores: 24 s one at a time, 13 s two, 10 s three, 13 s five, 17 s seven)
#### solvent and ions run first, one at a time with every core: water is by far the largest system (and
#### the most memory) yet takes seconds, so running it beside the lipids only adds contention (on a
#### memory-limited node its mdrun was killed part-way, and the build failed at the merge)
    solvent = [job for job in jobs if job[0] in g_var.sol_residues + g_var.ion_residues]
    jobs = [job for job in jobs if job not in solvent]
    results = dict(_minimise_job(job) for job in solvent)
    os.chdir(g_var.working_dir)
    workers = min(len(jobs), 3, max(1, cores // 2))
    if workers < 2 or 'fork' not in mp.get_all_start_methods():
        results.update(dict(_minimise_job(job) for job in jobs))
        os.chdir(g_var.working_dir)
        return results
    g_var.mdrun_ntomp = max(1, cores // workers)
    print('Minimising '+', '.join(job[0] for job in jobs)+' side by side ('+str(workers)+' at a time, '
          +str(g_var.mdrun_ntomp)+' threads each)\n')
    sys.stdout.flush()
    try:
        with mp.get_context('fork').Pool(workers, maxtasksperchild=1) as pool:
            results.update(dict(pool.imap_unordered(_minimise_job, jobs)))
    finally:
        g_var.mdrun_ntomp = None
        os.chdir(g_var.working_dir)
#### a residue type left without its minimised structure (its mdrun killed or failed) is run again
#### here, on its own with every core, before the merge needs it
    for job in jobs:
        if not os.path.exists(g_var.working_dir+job[0]+'/'+job[0]+'_merged.pdb'):
            print('\n'+job[0]+': no minimised structure from the side-by-side run; minimising it again on its own\n')
            results[job[0]] = _minimise_job(job)[1]
            os.chdir(g_var.working_dir)
    return results

def strong_minimise(residue_type, input_file, name):
#### the final minimisation of a residue type (full stereocentre restraints) into <residue>_merged.pdb;
#### returns gromacs' success flag and whether steepest descents reached emtol
    os.chdir(g_var.working_dir+residue_type)
    gromacs([g_var.args.gmx+' grompp '+
            '-po md_out-'+residue_type+' '+
            '-f em_'+residue_type+'.mdp '+
            '-p topol_'+residue_type+'.top '+
            '-c '+input_file+' '+
            '-o '+g_var.working_dir+residue_type+'/MIN/'+residue_type+'_merged_'+name+' -maxwarn 1', g_var.working_dir+residue_type+'/MIN/'+residue_type+'_merged_'+name+'.tpr'])
#### change to min directory and minimise
    os.chdir('MIN')
    # removed flag -nt '+str(g_var.args.ncpus)+'
    complete, success = gromacs([g_var.args.gmx+' mdrun -ntmpi 1 -v -pin on -deffnm '+residue_type+'_merged_'+name+' -c ../'+residue_type+'_merged.pdb', '../'+residue_type+'_merged.pdb'])
    converged = False
    if os.path.exists(residue_type+'_merged_'+name+'.log'):
        with open(residue_type+'_merged_'+name+'.log') as log_input:
            converged = any('converged to Fmax' in line for line in log_input)
    os.chdir('..')
    return success, converged

def em_pass(residue_type, mdp, define, input_file, name):
#### one minimisation of a residue type with the given define; returns the output pdb (or None)
#### and whether steepest descents reached emtol
    if not os.path.exists(mdp):
        with open('em_'+residue_type+'.mdp') as em, open(mdp, 'w') as out:
            for line in em:
                out.write('define = '+define+'\n' if line.startswith('define') else line)
    output = residue_type+'_merged_'+name+'.pdb'
    if not os.path.exists(output):
        gromacs([g_var.args.gmx+' grompp '+
                '-po md_out-'+residue_type+'_'+name+' '+
                '-f '+mdp+' '+
                '-p topol_'+residue_type+'.top '+
                '-c '+input_file+' '+
                '-o MIN/'+residue_type+'_merged_'+name+' -maxwarn 1', 'MIN/'+residue_type+'_merged_'+name+'.tpr'])
        os.chdir('MIN')
#### the callers check whether steepest descents converged and fall back if not (an unrestrained pass, the
#### strong pass, the structure from before), so a pass that stops short is not announced as an error
        g_var.gromacs_may_fail = True
        try:
            gromacs([g_var.args.gmx+' mdrun -ntmpi 1 -v -pin on -deffnm '+residue_type+'_merged_'+name+' -c ../'+output, '../'+output])
        finally:
            g_var.gromacs_may_fail = False
        os.chdir('..')
    converged = False
    log = 'MIN/'+residue_type+'_merged_'+name+'.log'
    if os.path.exists(log):
        with open(log) as log_input:
            converged = any('converged to Fmax' in line for line in log_input)
    return (output if os.path.exists(output) else None), converged

def soft_minimise(residue_type, input_file):
#### first pass: CISRES with the stereocentre force constant at 1000; returns the corrected structure.
#### A badly tangled start (e.g. a large glycolipid) can stall even that pass: it is then untangled
#### by one unrestrained minimisation, its stereocentres mended, and the soft pass run from there
    fixed_pdb = residue_type+'_merged_soft_fixed.pdb'
    if os.path.exists(fixed_pdb):
        return fixed_pdb
    soft_pdb, converged = em_pass(residue_type, 'em_'+residue_type+'_soft.mdp', '-DCISRES -DCHIRAL_K=1000.0', input_file, 'soft')
    if not converged:
        free_pdb, _ = em_pass(residue_type, 'em_'+residue_type+'_free.mdp', '', input_file, 'free')
        if free_pdb:
            at_mod.correct_minimised_residue(residue_type, free_pdb, residue_type+'_merged_free_fixed.pdb')
            os.rename(soft_pdb, residue_type+'_merged_soft_stalled.pdb') if soft_pdb else None
            soft_pdb, _ = em_pass(residue_type, 'em_'+residue_type+'_soft.mdp', '-DCISRES -DCHIRAL_K=1000.0',
                                  residue_type+'_merged_free_fixed.pdb', 'soft')
    if not soft_pdb:
        return None
    at_mod.correct_minimised_residue(residue_type, soft_pdb, fixed_pdb)
    return fixed_pdb

################################################################ Gromacs for merged system

def check_atom_type(line, a_line, atomtypes_itp_lines):
    line_sep=line.split() 
    name = int(np.where(line_sep[0]==a_line[:,0])[0])  
    bond = int(np.where(line_sep[1]==a_line[:,1])[0]) 
    if name == bond: 
        if float(line_sep[5]) != float(a_line[name][5]) or float(line_sep[6]) != float(a_line[name][6]): 
            raise TopologyError('There are duplicate atomtypes in your molecules: '+line) 

def strip_atomtypes(itp_file): 
    with open(itp_file, 'r') as itp_input: 
        itp_lines = itp_input.read().splitlines() 
    if '[ atomtypes ]' in itp_lines: 
        a_lines_sep = []
        if not os.path.exists('extra_atomtypes.itp'): 
            atomtypes_output = open('extra_atomtypes.itp', 'w') 
            atomtypes_output.write('[ atomtypes ]\n') 
        else: 
            atomtypes_output = open('extra_atomtypes.itp', 'a') 
            with open('extra_atomtypes.itp', 'r') as atomtypes_itp_r: 
                atomtypes_itp_lines = atomtypes_itp_r.read().splitlines() 
            for a_line in atomtypes_itp_lines[1:]: 
                if not a_line.startswith(';'):  
                    a_lines_sep.append(a_line.split()) 
            a_lines_sep = np.array(a_lines_sep) 
        atom = itp_lines.index('[ atomtypes ]')+1 
        mol = itp_lines.index('[ moleculetype ]') 
        for line in itp_lines[atom:mol]: 
            if not line.startswith(';'): 
                line_sep = line.split() 
                if len(line_sep) > 4: 
                    if len(a_lines_sep) > 2:
                        if line_sep[0] not in a_lines_sep[:,0] and line_sep[1] not in a_lines_sep[:,1]: 
                            atomtypes_output.write(line+'\n') 
                        else: 
                            check_atom_type(line, a_lines_sep, atomtypes_itp_lines) 
                    else:
                        atomtypes_output.write(line+'\n')
        with open(itp_file, 'w') as itp_output: 
            for line in itp_lines[mol:]: 
                itp_output.write(line+'\n')



def write_merged_topol():
    os.chdir(g_var.working_dir+'MERGED')
    # if not os.path.exists('topol_final.top'):
    with open('topol_final.top', 'w') as topol_write:
        topologies_to_include=[]
    #### runs through residue types and copies to MERGED directory and simplifies the names
        for residue_type in g_var.system:
            #### copies 1st itp file it comes across 
            for directory in g_var.np_directories+g_var.sol_directories+g_var.ion_directories:
                residue_type_name = gen.swap_to_solvent(residue_type)
                if os.path.exists(directory[0]+residue_type+'/'+residue_type_name+'.itp'):  
                    if not any(residue_type_name+'.itp' in s for s in topologies_to_include):
                        topologies_to_include.append('#include \"'+residue_type_name+'.itp\"\n')
                        gen.file_copy_and_check(directory[0]+residue_type+'/'+residue_type_name+'.itp', residue_type_name+'.itp')
                        gen.file_copy_and_check(directory[0]+residue_type+'/'+residue_type_name+'_posre.itp', residue_type_name+'_posre.itp')
                        strip_atomtypes(residue_type_name+'.itp')
                        cisres = g_var.working_dir+residue_type+'/'+cisres_itp_name(residue_type)
                        if os.path.exists(cisres):
                            gen.file_copy_and_check(cisres, cisres_itp_name(residue_type))
                            topologies_to_include.append(cisres_include(residue_type))
                    break
        #### the peptidoglycan layer topology written by at_mod_pg
            if residue_type == 'PGL':
                topologies_to_include.append('#include \"PGL.itp\"\n')
                gen.file_copy_and_check(g_var.working_dir+'PGL/PGL.itp', 'PGL.itp')
                gen.file_copy_and_check(g_var.working_dir+'PGL/'+cisres_itp_name('PGL'), cisres_itp_name('PGL'))
                topologies_to_include.append(cisres_include('PGL'))
        #### copies across protein itp files and simplifies the names 
            if residue_type in ['PROTEIN', 'OTHER']:
                for unit in range(g_var.system[residue_type]): 
                    topologies_to_include.append('#include \"'+residue_type+'_'+str(unit)+'.itp\"\n')
                    gen.file_copy_and_check(g_var.working_dir+residue_type+'/'+residue_type+'_de_novo_'+str(unit)+'.itp', residue_type+'_'+str(unit)+'.itp')
                    if residue_type in ['PROTEIN']:
                        for posres_type in ['_very_low_posre.itp','_low_posre.itp','_mid_posre.itp','_high_posre.itp','_very_high_posre.itp','_ultra_posre.itp','_ca_posre.itp','_posre.itp','_dihre.itp']:
                            gen.file_copy_and_check(g_var.working_dir+'PROTEIN/PROTEIN_'+str(unit)+posres_type, 'PROTEIN_'+str(unit)+posres_type)
                        gen.file_copy_and_check(g_var.working_dir+'PROTEIN/PROTEIN_disres.itp', 'PROTEIN_disres.itp')  
        if os.path.exists('extra_atomtypes.itp'):
            topol_write.write('; Include force field parameters\n#include \"../FINAL/'+g_var.forcefield+'/forcefield.itp\"\n')
            topol_write.write('#include \"extra_atomtypes.itp\"\n')
        else:
            topol_write.write('; Include force field parameters\n#include \"../FINAL/'+g_var.forcefield+'/forcefield.itp\"\n')
        for line in topologies_to_include:
            topol_write.write(line)
        if not any('CISRES' in line for line in topologies_to_include):
            topol_write.write(CISRES_UNUSED)

        topol_write.write('[ system ]\n; Name\nSomething clever....\n\n[ molecules ]\n; Compound        #mols\n')
    #### adds number of residues to the topology
        for residue_type in g_var.system:
            if residue_type not in  ['PROTEIN', 'OTHER']:
                topol_write.write(gen.swap_to_solvent(residue_type)+'    '+str(g_var.system[residue_type])+'\n')   
        #### adds monomers separately
            else:
                for unit in range(g_var.system[residue_type]):
                    topol_write.write(residue_type+'_'+str(unit)+'    1\n')    
        topol_write.write('\n#ifdef DISRES\n#include \"PROTEIN_disres.itp\"\n#endif')


def write_final_gro(final_pdb):
#### the final structure as a .gro beside final_pdb (FINAL/final_cg2at_*.gro). GROMACS writes residue names of at most
#### four characters to a PDB file (TOCL2 becomes TOCL); a .gro holds five, and trjconv takes the names from the run
#### input and the coordinates from the PDB. Every merged run uses topol_final.top, so the merged minimisation's run
#### input names the atoms of every final structure (de novo and aligned)
    tpr = g_var.merged_directory+'MIN/merged_cg2at_de_novo_minimised.tpr'
    final_gro = final_pdb[:-len('.pdb')]+'.gro'
    if not os.path.exists(final_pdb) or not os.path.exists(tpr):
        return None
#### the PDB is the result already written: a .gro that cannot be written is reported, and the run carries on
    g_var.gromacs_may_fail = True
    try:
        gromacs([g_var.args.gmx+' trjconv -s '+shlex.quote(tpr)+' -f '+shlex.quote(final_pdb)+' -o '+shlex.quote(final_gro)+
                 ' << EOF\n0\nEOF', final_gro])
    finally:
        g_var.gromacs_may_fail = False
    if not os.path.exists(final_gro):
        print('\nWARNING: '+os.path.basename(final_gro)+' could not be written (see '+os.path.join(os.getcwd(), 'gromacs_outputs')+
              '); '+os.path.basename(final_pdb)+' is complete, with residue names cut to four characters')
        return None
    return final_gro

def require_output(output, step, log):
#### a GROMACS step that later stages depend on must have written its output; otherwise stop
#### with the log to read rather than carrying on and reporting success
    if not os.path.exists(output):
        raise GromacsError(step+' failed: GROMACS did not write '+output+'.\n'
                           'See '+os.path.join(os.getcwd(), log)+' and '+os.path.join(os.getcwd(), 'gromacs_outputs'))

def minimise_merged_pdbs(protein):
    print('\nMinimising merged atomistic files : '+protein[1:])
    os.chdir(g_var.working_dir+'MERGED')
#### grompps final merged systems
    gromacs([g_var.args.gmx+' grompp '+
            '-po md_out-merged_cg2at '+
            '-f em_merged_cg2at.mdp '+
            '-p topol_final.top '+
            '-r merged_cg2at'+protein+'.pdb '+
            '-c merged_cg2at'+protein+'.pdb '+
            '-o MIN/merged_cg2at'+protein+'_minimised '+
            '-maxwarn 1', 'MIN/merged_cg2at'+protein+'_minimised.tpr'])
    os.chdir('MIN')
#### runs minimises final systems
# removed flag -nt '+str(g_var.args.ncpus)+'
    minimised = 'merged_cg2at'+protein+'_minimised'
#### a peptidoglycan layer is one molecule bonded across the box (periodic-molecules = yes): it has no whole form,
#### and making it whole would unwrap the sheet out of the box, so that system is written as minimised
    if g_var.pg_residues:
        gromacs([g_var.args.gmx+' mdrun -ntmpi 1 -v -pin on -deffnm '+minimised+' -c '+minimised+'.pdb', minimised+'.pdb'])
        require_output(minimised+'.pdb', 'Minimisation of the merged system', minimised+'.log')
        return
    gromacs([g_var.args.gmx+' mdrun -ntmpi 1 -v -pin on -deffnm '+minimised+' -c '+minimised+'.gro', minimised+'.gro'])
    require_output(minimised+'.gro', 'Minimisation of the merged system', minimised+'.log')
#### minimisation writes its coordinates wrapped atom by atom (MD output is made whole, minimisation output is not),
#### so a long molecule such as LT20 can be left split across the box edges: every molecule is made whole
#### (-pbc mol) before the ring check, the NVT and the final structure that read this file
    gromacs([g_var.args.gmx+' trjconv -s '+minimised+'.tpr -f '+minimised+'.gro -pbc mol -o '+minimised+'.pdb << EOF\n0\nEOF',
             minimised+'.pdb'])
    require_output(minimised+'.pdb', 'Making molecules whole after the merged minimisation', 'gromacs_outputs')

   
def write_steered_mdp(loc, posres, time, timestep):
    if not os.path.exists(loc):
        with open(loc, 'w') as steered_md:
            steered_md.write('define = '+(posres+' -DCISRES').strip()+'\nintegrator = md\nnsteps = '+str(time)+'\ndt = '+str(timestep)+'\ncontinuation   = no\nconstraint_algorithm = lincs\n')
            steered_md.write('nstxout-compressed = 1000\nnstenergy = 1000\nconstraints = h-bonds\nnstlist = 25\nrlist = 1.2\nrcoulomb = 1.2\nrvdw = 1.2\ncoulombtype  = PME\n')
            steered_md.write('pme_order = 4\nfourierspacing = 0.135\ntcoupl = v-rescale\ntc-grps = system\ntau_t = 0.1\nref_t = 310\npcoupl = no\n')
            steered_md.write('pbc = xyz\nDispCorr = no\ngen_vel = no\nrefcoord_scaling = all\ncutoff-scheme = Verlet\n')
            steered_md.write('disre=simple\ndisre-weighting=equal\ndisre-fc=1000\ndisre-tau=1\nnstdisreout=1\n')
            if g_var.pg_residues:
                steered_md.write('periodic-molecules = yes\n')

#### force constant (kJ/mol/nm2) of the non-protein heavy-atom restraints (NP) while the protein is steered to the
#### aligned structure. At the usual 50 the protein, moving from its de novo build to the user's coordinates, pushed
#### a bound ligand off its CG beads (EptA KLA: 1.1 -> 2.2 A); at 1000 it stays (1.2 A) and the protein reaches the
#### aligned structure as before (backbone 0.19 A)
NP_STEER_K = 1000

def np_posres_macro(directory):
#### makes the non-protein position restraint files in directory take their force constant from the NP_K macro,
#### defaulting to the value they had (so every other stage, and the files the user gets, are unchanged)
    import glob
    for posre in glob.glob(os.path.join(directory, '*_posre.itp')):
        if os.path.basename(posre).startswith('PROTEIN'):
            continue
        with open(posre) as itp:
            lines = itp.readlines()
        if any('NP_K' in line for line in lines):
            continue
        values, out = set(), []
        for line in lines:
            fields = line.split(';')[0].split()
            if len(fields) >= 5 and fields[0].isdigit() and fields[1] == '1':
                values.add(tuple(fields[2:5]))
                line = '{:>6} {:>4}  NP_K  NP_K  NP_K\n'.format(fields[0], fields[1])
            out.append(line)
        if len(values) != 1 or len(set(next(iter(values)))) != 1:
            continue   # mixed force constants: left as they are
        default = next(iter(values))[0]
        with open(posre, 'w') as itp:
            itp.write('#ifndef NP_K\n#define NP_K '+default+'\n#endif\n')
            itp.writelines(out)

def steer_to_aligned(protein_type, fc, input_file, first=False):
    gen.mkdir_directory(g_var.merged_directory+'STEER')
    np_posres_macro(g_var.merged_directory)
    print('Applying '+fc.replace('_',' ')+' position restraints', end='\r')
#### 2 ps of MD per restraint level. The first level starts from the freshly built system, where a strained molecule
#### (e.g. a lipid's glycerol) can blow up at 2 fs, so it runs at 1 fs. The later levels start from a relaxed system
#### and run at 2 fs (bonds to hydrogens are constrained); one that fails is rerun once at 1 fs, as the de novo NVT
#### halves its timestep, before run_steer falls back to gentler restraints. The structure from a 1 fs rerun is
#### copied to the usual name for the next level
    base     = 'merged_cg2at_'+protein_type+'_steer_'+fc
    attempts = (('', 2000, 0.001),) if first else (('', 1000, 0.002), ('_1fs', 2000, 0.001))
    for suffix, steps, timestep in attempts:
        os.chdir(g_var.merged_directory)
        write_steered_mdp(g_var.merged_directory+fc+'_posres-nvt'+suffix+'.mdp',
                          '-D'+fc.upper()+'POSRES -DNP -DNP_K='+str(NP_STEER_K), steps, timestep)
        deffnm = base+suffix
        gromacs([g_var.args.gmx+' grompp '+
                ' -po md_out-merged_cg2at_steer_'+fc+suffix+
                ' -f '+fc+'_posres-nvt'+suffix+'.mdp '+
                ' -p topol_final.top '+
                ' -r merged_cg2at_'+protein_type+'.pdb '+
                ' -c '+input_file+'.pdb '+
                ' -o STEER/'+deffnm+' '+
                ' -maxwarn '+str(2), 'STEER/'+deffnm+'.tpr'])
        os.chdir('STEER')
        # removed flag -nt '+str(g_var.args.ncpus)+'
        g_var.gromacs_may_fail = not suffix and len(attempts) > 1
        try:
            complete, equil = gromacs([g_var.args.gmx+' mdrun -ntmpi 1 -v -pin on -deffnm '+deffnm+
                                         ' -c '+deffnm+'.pdb -cpo '+deffnm+'.cpt'
                                         , deffnm+'.pdb'])
        finally:
            g_var.gromacs_may_fail = False
        if not equil and os.path.exists(deffnm+'.pdb'):
            break
        if not suffix and len(attempts) > 1:
            print('\nSteering with '+fc.replace('_',' ')+' restraints at a 2 fs timestep failed; retrying at 1 fs')
    if suffix and not equil and os.path.exists(deffnm+'.pdb'):
        gen.file_copy_and_check(deffnm+'.pdb', base+'.pdb')
    print('{:<100}'.format(''), end='\r')
    return equil


def run_nvt(input_file):
    print('\nRunning NVT on de novo system', end='\r')
    os.chdir(g_var.merged_directory)   
    gen.mkdir_directory(g_var.merged_directory+'NVT')
#### trajectory-guided dihedral restraints use a longer NVT so the backbone can relax into the restrained φ/ψ
    dihres, nsteps = ('', 5000) if g_var.args.refine is None else (' -DDIHEDRALPOSRES', g_var.args.refine_nvt)
    if g_var.user_at_input and g_var.args.disre and g_var.gmx_version:
        posres = '-DDISRES -DPOSRESCA'+dihres
    elif 'PROTEIN' in g_var.system:
        posres = '-DPOSRESCA'+dihres
    else:
        posres, nsteps = '', 5000
#### a rare local blow-up in the first picoseconds (one strained chain left by the minimisation) stops
#### mdrun without output; the same simulated time is then rerun once at half the timestep
    for name, steps, timestep in (('nvt', nsteps, 0.001), ('nvt_halfstep', 2 * nsteps, 0.0005)):
        os.chdir(g_var.merged_directory)
        write_steered_mdp(g_var.merged_directory+name+'.mdp', posres, steps, timestep)
        deffnm = 'merged_cg2at_de_novo_'+name
        gromacs([g_var.args.gmx+' grompp'+
                ' -po md_out-merged_cg2at_'+name+
                ' -f '+name+'.mdp'+
                ' -p topol_final.top'+
                ' -r '+input_file+'.pdb '+
                ' -c '+input_file+'.pdb '+
                ' -o NVT/'+deffnm+
                ' -maxwarn '+str(2), 'NVT/'+deffnm+'.tpr'])   
        os.chdir(g_var.merged_directory+'NVT')
        # removed flag -nt '+str(g_var.args.ncpus)+'
        g_var.gromacs_may_fail = name == 'nvt'
        try:
            gromacs([g_var.args.gmx+' mdrun -ntmpi 1 -v -pin on -deffnm '+deffnm+
                    ' -c '+deffnm+'.pdb -cpo '+deffnm+'.cpt'
                    , deffnm+'.pdb'])
        finally:
            g_var.gromacs_may_fail = False
        if os.path.exists(deffnm+'.pdb'):
            break
        print('\nNVT with a '+str(timestep*1000)+' fs timestep failed; retrying at half the timestep')
    gen.file_copy_and_check(deffnm+'.pdb', 'merged_cg2at_de_novo_nvt.pdb')
    require_output('merged_cg2at_de_novo_nvt.pdb', 'NVT of the de novo system', deffnm+'.log')
    gen.file_copy_and_check('merged_cg2at_de_novo_nvt.pdb', g_var.final_dir+'final_cg2at_de_novo.pdb')    
    write_final_gro(g_var.final_dir+'final_cg2at_de_novo.pdb')
    print('Completed NVT, please find final de_novo system: \n'+g_var.final_dir+'final_cg2at_de_novo.pdb (and .gro)')

def create_aligned():
    print('\nCreating aligned system') 
    at_mod.merge_system_pdbs('_aligned') ## create restraint positions for aligned system
    aligned_atoms, chain_count = read_in.read_in_atomistic(g_var.working_dir+'PROTEIN/PROTEIN_aligned_merged.pdb',
                                                           at_mod_p.cg_chain_lengths()) ## reads in final pdb
    rmsd = at_mod_p.RMSD_measure_de_novo(aligned_atoms) ## gets rmsd of de novo
    for chain in rmsd:
        if rmsd[chain] > 3:
            print('Your aligned structure is quite far from the CG, therefore running gentle steering\n')
            print_rmsd(rmsd)
            steer = ['very_low', 'low', 'mid', 'high', 'very_high', 'ultra']
            break
        else:
            steer = ['low', 'high', 'ultra']

    final_file = run_steer(steer, g_var.merged_directory+'checked_ringed_lipid_de_novo')
    if final_file:
        gen.file_copy_and_check(final_file, g_var.final_dir+'final_cg2at_aligned.pdb') ## copy to final folder
        write_final_gro(g_var.final_dir+'final_cg2at_aligned.pdb')
    else:
        final_file = run_steer(['very_low', 'low', 'mid', 'high', 'very_high', 'ultra'], g_var.merged_directory+'checked_ringed_lipid_de_novo')
        print('Completed alignment, please find final aligned system: \n'+g_var.final_dir+'final_cg2at_aligned.pdb (and .gro)')
        gen.file_copy_and_check(final_file, g_var.final_dir+'final_cg2at_aligned.pdb') ## copy to final folder
        write_final_gro(g_var.final_dir+'final_cg2at_aligned.pdb')

def print_rmsd(rmsd):
    print('\n{0:^25}{1:^10}'.format('chain','RMSD ('+chr(197)+')'))
    print('{0:^25}{1:^10}'.format('-----','---------'))
    for key, rmsd_val in rmsd.items(): print('{0:^25}{1:^10}'.format(str(key), float(rmsd_val)))
    print()

def run_steer(steer, initial):
    for res_val, restraint in enumerate(steer):
        if not os.path.exists(g_var.merged_directory+'STEER/merged_cg2at_aligned_steer_'+restraint+'pdb'):
            if res_val == 0:
                equil = steer_to_aligned('aligned', restraint, initial, first=True)
            else:
                equil = steer_to_aligned('aligned', restraint, g_var.merged_directory+'STEER/merged_cg2at_aligned_steer_'+steer[res_val-1])
            if equil:
                print('Steering to aligned failed at: '+restraint)
                if len(steer) > 5:
                    print('Your aligned structure may be too far from the CG input')
                    print('The closest the script can get, is found in the FINAL directory')
                    return g_var.merged_directory+'STEER/merged_cg2at_aligned_steer_'+steer[res_val]+'.pdb'
                else:
                    print('Your aligned structure may be quite far from the CG input')
                    print('Restarting with gentler restraints')
                    rmtree(g_var.merged_directory+'STEER')
                    return False 
    return g_var.merged_directory+'STEER/merged_cg2at_aligned_steer_'+steer[-1]+'.pdb'
