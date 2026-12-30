"""MoS2: curvature, spin and Hall effects: chooses the energy windows from the band energies and writes the inputs of wannier90 and pw2wannier90. Written by DFT Studio.

Run after the nscf step:   python3 prepare.py   (needs numpy)"""
import json
import xml.etree.ElementTree as ET

import numpy as np

NUM_WANN, NUM_BANDS = 36, 100
FIRST, NOCC = 0, 26                      # lowest bands left out, filled bands
FROZ_MAX = None                      # eV above the valence band top; None: chosen from the bands
ORBITALS, SPINORS = False, True
GRID = (6, 6, 1)
PROJECTIONS = ''            # starting orbitals in the notation of wannier90; empty: found automatically
ATOMS, LEAVE = True, ''            # start from the atomic orbitals of the pseudopotentials, without these; False: from the states themselves (SCDM)
KEEP = True                      # leave the orbitals on their atoms instead of making them as small as possible
CELL = [[3.16, 0.0, 0.0], [-1.58, 2.736640276, 0.0], [0.0, 0.0, 18.171852]]
SYMBOLS = ['S', 'Mo', 'S']
POSITIONS = [[0.1666666667, -0.1666666667, -0.0872737682], [-0.1666666667, 0.1666666667, 0.0], [0.1666666667, -0.1666666667, 0.0872737682]]
def windows(E, nocc, num_wann, num_bands, first, froz_max=None):
    """Energy windows from the band energies E[k, band] (eV). Bands below `first` are left out; `nocc` counts filled bands from the bottom.

    Returns a dictionary: the frozen window ends just below the lowest energy of the first band that does not fit, and at most 3 eV above the
    lowest empty state. Inside it the Wannier bands equal the DFT bands."""
    e = E[:, first:]
    n = nocc - first
    vbm, cbm = float(e[:, n - 1].max()), float(e[:, n].min())
    out = {'vbm': vbm, 'cbm': cbm, 'isolated': num_bands == num_wann, 'min_energy': float(e.min())}
    if not out['isolated']:
        out['froz_max'] = float(froz_max) + vbm if froz_max is not None else min(float(e[:, num_wann].min()) - 0.1, max(vbm, cbm) + 3.0)
        out['scdm_mu'], out['scdm_sigma'] = out['froz_max'], 2.0
    return out


def write_win(name, cell, symbols, positions, grid, kpoints, num_wann, num_bands, window, orbitals, spinors=False, projections='', keep=False):
    """The wannier90 input file. keep: the orbitals stay on their atoms and as symmetric as the crystal. A few steps of localisation smooth the
    bands between the k-points as well as many do; after some tens of steps the orbitals of GaAs start to lean to one side. The choice of the states can
    break the symmetry too, as in MoS2. symmetry.py tests both and starts again where needed."""
    t = [f'num_wann  = {num_wann}', f'num_bands = {num_bands}', f'num_iter  = {10 if keep else 1000}', 'conv_window = 5', 'conv_tol  = 1.0e-8', 'num_print_cycles = 50',
         'write_hr  = .true.', 'write_tb  = .true.', 'write_xyz = .true.', 'use_ws_distance = .true.']
    if not window['isolated']:
        t += ['dis_num_iter = 500', f"dis_froz_max = {window['froz_max']:.6f}"]
    if spinors:
        t += ['spinors = .true.']
    if orbitals:
        # an orbital is drawn 4 A to every side of its centre, which can lie anywhere in the middle one of these cells
        box = ' '.join(str(2 * int(np.ceil(4.0 / np.linalg.norm(a))) + 1) for a in cell)
        t += ['wannier_plot = .true.', 'wannier_plot_format = cube', f'wannier_plot_supercell = {box}', 'wannier_plot_radius = 4.0', f'wannier_plot_list = 1-{min(num_wann, 12)}']
    if projections:
        t += ['begin projections', projections, 'end projections']
    t += ['begin unit_cell_cart', 'ang'] + ['  '.join(f'{v:.10f}' for v in a) for a in cell] + ['end unit_cell_cart', 'begin atoms_frac']
    t += [f'{s}  ' + '  '.join(f'{v:.10f}' for v in p) for s, p in zip(symbols, positions)] + ['end atoms_frac', 'mp_grid = {} {} {}'.format(*grid), 'begin kpoints']
    t += ['  '.join(f'{v:.10f}' for v in k) for k in kpoints] + ['end kpoints']
    with open(name, 'w') as f:
        f.write('\n'.join(t) + '\n')

points = [[i / GRID[0], j / GRID[1], k / GRID[2]] for i in range(GRID[0]) for j in range(GRID[1]) for k in range(GRID[2])]
root = ET.parse('tmp/studio.xml').getroot()
E = np.array([np.array(e.text.split(), float) for e in root.iterfind('output/band_structure/ks_energies/eigenvalues')]) * 27.211386246
window = windows(E, NOCC, NUM_WANN, NUM_BANDS, FIRST, FROZ_MAX)
write_win('wannier.win', CELL, SYMBOLS, POSITIONS, GRID, points, NUM_WANN, NUM_BANDS, window, ORBITALS, SPINORS, PROJECTIONS, KEEP)
extra = [f'exclude_bands = 1-{FIRST}'] if FIRST else []
total = E.shape[1]
if total > FIRST + NUM_BANDS:
    extra = [f"exclude_bands = {f'1-{FIRST},' if FIRST else ''}{FIRST + NUM_BANDS + 1}-{total}"]
if not PROJECTIONS:
    extra.append('auto_projections = .true.')
with open('wannier.win', 'a') as f:
    f.write('\n'.join(extra) + '\n')
with open('window.json', 'w') as f:
    json.dump(window, f)
atoms = "  atom_proj = .true.\n" + (f"  atom_proj_exclude = {LEAVE}\n" if LEAVE else '')
start = '' if PROJECTIONS else atoms if ATOMS else "  scdm_proj = .true.\n  scdm_entanglement = 'isolated'\n" if window['isolated'] else (
    f"  scdm_proj = .true.\n  scdm_entanglement = 'erfc'\n  scdm_mu = {window['scdm_mu']:.6f}\n  scdm_sigma = {window['scdm_sigma']:.6f}\n")
# the drawings of the orbitals need a point every 0.3 A at most: the full grid of the calculation would only make them slow
n = root.find('output/basis_set/fft_smooth').attrib
n = np.array([int(n[x]) for x in ('nr1', 'nr2', 'nr3')])
step = max(f for f in (1, 2, 3, 4) if f == 1 or not (n % f).any() and (np.linalg.norm(CELL, axis=1) / n * f).max() < 0.3)
thin = f"  reduce_unk = .true.\n  reduce_unk_factor = {step}\n" if ORBITALS and step > 1 else ''
with open('overlaps.in', 'w') as f:
    f.write("&INPUTPP\n  prefix = 'studio'\n  outdir = './tmp'\n  seedname = 'wannier'\n  write_amn = .true.\n  write_mmn = .true.\n"
            f"{'  write_spn = .true.' + chr(10) + '  spn_formatted = .true.' + chr(10) if SPINORS else ''}"
            f"  write_unk = .{str(ORBITALS).lower()}.\n{thin}{start}/\n")
print('window', window)
