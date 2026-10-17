"""T3 structure figure: SrSn2As2 (R-3m) hexagonal cell, layer heights along c, experimental vs PBE-relaxed z.

Inputs: dft/SrSn2As2/expt_z.json (COD 1008468), relaxed.json (PBE relax at the experimental lattice).
Output: latex/figures/T3_structure.(pdf|png); numbers -> latex/figures/T3_results.json ['structure'].
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase.spacegroup import crystal
from ase.visualize.plot import plot_atoms
from ase.neighborlist import neighbor_list
from fig_T3_common import DFTDIR, A_HEX, C_HEX, cell, update_results
import figstyle as fs

COL = {'Sr': '#6a8f3a', 'Sn': '#8a8f99', 'As': '#a24bb5'}


def hexcell(zSn, zAs):
    return crystal(['Sr', 'Sn', 'As'], basis=[(0, 0, 0), (0, 0, zSn), (0, 0, zAs)], spacegroup=166,
                   cellpar=[A_HEX, A_HEX, C_HEX, 90, 90, 120])


def bonds(zSn, zAs):
    at = cell(zSn, zAs); i, j, d = neighbor_list('ijd', at, 3.6); s = at.get_chemical_symbols(); out = {}
    for a, b, dd in zip(i, j, d):
        out.setdefault('-'.join(sorted([s[a], s[b]])), []).append(dd)
    return {k: float(np.min(v)) for k, v in out.items()}


def main():
    fs.use()
    ex = json.load(open(os.path.join(DFTDIR, 'expt_z.json'))); rl = json.load(open(os.path.join(DFTDIR, 'relaxed.json')))
    S = {'expt (COD 1008468)': (ex['zSn'], ex['zAs']), 'PBE-relaxed': (rl['zSn'], rl['zAs']), 'initial guess': (0.2102, 0.409)}
    B = {k: bonds(*v) for k, v in S.items()}
    at = hexcell(ex['zSn'], ex['zAs'])
    fig = plt.figure(figsize=(7.0, 3.6))
    ax1 = fig.add_axes([0.0, 0.02, 0.27, 0.92]); ax2 = fig.add_axes([0.29, 0.30, 0.25, 0.55]); ax3 = fig.add_axes([0.62, 0.12, 0.36, 0.8])
    sup = at.repeat((2, 1, 1))
    colors = [COL[s] for s in sup.get_chemical_symbols()]
    rad = {'Sr': 0.55, 'Sn': 0.45, 'As': 0.40}
    plot_atoms(sup, ax1, rotation='-90x,0y,0z', colors=colors, radii=[rad[s] for s in sup.get_chemical_symbols()], show_unit_cell=2)
    ax1.set_axis_off(); ax1.set_title('(a) hexagonal cell, side view (2$\\times$1$\\times$1)', fontsize=8)
    lay = at.repeat((3, 3, 1)); m = (lay.get_scaled_positions()[:, 2] > 0.06) & (lay.get_scaled_positions()[:, 2] < 0.14)
    layer = lay[m]
    plot_atoms(layer, ax2, rotation='0x', colors=[COL[s] for s in layer.get_chemical_symbols()],
               radii=[rad[s] for s in layer.get_chemical_symbols()])
    ax2.set_axis_off(); ax2.set_title('(b) one buckled Sn--As layer (top view)', fontsize=8)
    # (c) layer heights within one R-centred slab (0 <= z <= c/3), expt vs relaxed
    ls = {'expt (COD 1008468)': '-', 'PBE-relaxed': '--', 'initial guess': ':'}
    cols = {'expt (COD 1008468)': fs.INK, 'PBE-relaxed': fs.SERIES[1], 'initial guess': fs.MUTED}
    for j, (name, (zs, za)) in enumerate(S.items()):
        for el, h in zip(['Sr', 'As', 'Sn', 'Sn', 'As', 'Sr'], [0.0, za - 1 / 3, 1 / 3 - zs, zs, 2 / 3 - za, 1 / 3]):
            ax3.plot([j - 0.38, j + 0.38], [h * C_HEX] * 2, ls=ls[name], color=COL[el], lw=2.2)
        ax3.text(j, 9.45, {'expt (COD 1008468)': 'expt\n(COD)', 'PBE-relaxed': 'PBE-\nrelaxed', 'initial guess': 'initial\nguess'}[name], ha='center', va='bottom', fontsize=7, color=cols[name])
    for el, h in zip(['Sr', 'As', 'Sn', 'Sn', 'As', 'Sr'], [0.0, ex['zAs'] - 1 / 3, 1 / 3 - ex['zSn'], ex['zSn'], 2 / 3 - ex['zAs'], 1 / 3]):
        ax3.text(2.5, h * C_HEX, f"{el}  {h * C_HEX:.3f}", va='center', fontsize=7, color=COL[el], fontweight='bold')
    ax3.set_xlim(-0.6, 3.4); ax3.set_ylim(-0.6, 10.6); ax3.set_xticks([])
    ax3.set_ylabel('height along $c$ [\\AA]'.replace('\\AA', 'Å'))
    b = B['expt (COD 1008468)']; br = B['PBE-relaxed']
    ax3.set_title('(c) layer heights in one slab ($c/3$)', fontsize=8, pad=14)
    for el in ('Sr', 'Sn', 'As'):
        ax1.plot([], [], 'o', color=COL[el], label=el)
    ax1.legend(loc='upper center', fontsize=7, ncol=3, bbox_to_anchor=(0.5, 0.02))
    txt = (f"expt: Sr–As {b['As-Sr']:.3f}, Sn–As {b['As-Sn']:.3f}, Sn–Sn {b['Sn-Sn']:.3f} Å\n"
           f"PBE: Sr–As {br['As-Sr']:.3f}, Sn–As {br['As-Sn']:.3f}, Sn–Sn {br['Sn-Sn']:.3f} Å")
    fig.text(0.62, 0.0, txt, fontsize=6.5, color=fs.INK2)
    fs.save(fig, 'T3_structure')
    update_results('structure', dict(z=S, bonds_A=B, a=A_HEX, c=C_HEX,
                                     heights_A={k: dict(As=(v[1] - 1 / 3) * C_HEX, Sn_lo=(1 / 3 - v[0]) * C_HEX, Sn_hi=v[0] * C_HEX,
                                                        As_hi=(2 / 3 - v[1]) * C_HEX) for k, v in S.items()}))
    print(json.dumps(B, indent=1))


if __name__ == '__main__':
    main()
