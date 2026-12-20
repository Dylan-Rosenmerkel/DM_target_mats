"""Band alignment through the branch-point (charge-neutrality) energy E_BP, for absorbers that cannot be grown epitaxially on
Si(100) and would be bonded instead (SrCd2Sb2 first).

Basic idea
----------
Every semiconductor has an energy E_BP where its gap states change from mostly valence-like (donor-like) to mostly
conduction-like (acceptor-like). At an interface, metal-induced/virtual gap states pin the two E_BP to roughly the same energy
(Tersoff, PRB 30, 4874 (1984); Moench). E_BP is a BULK property, so the alignment needs no interface cell and no surface, which is
why it suits a bonded (non-epitaxial) junction, and why it avoids the termination dipoles that made the vacuum route useless for
the Zintl SrSn2As2 (half-Sr vs As faces: 2.7 eV apart, README 3f).

Recipe (Schleife et al., APL 94, 012104 (2009); Hinuma et al., PRB 90, 155405 (2014)):
    E_BP = 1/2 [ <mean of the top N_VB valence bands>_k + <mean of the lowest N_CB conduction bands>_k ]
with <>_k the Brillouin-zone average (uniform grid, symmetry weights). N_VB, N_CB scale with the number of tetrahedrally bonded
atoms: (2, 1) for a 2-atom zincblende/diamond cell; for SrCd2Sb2 the Cd2Sb2 layer has 4 such atoms, so (4, 2), and the spread
over other choices is reported. Then
    Ev(X) - Ev(Si) = [E_BP - Ev]_Si - [E_BP - Ev]_X.

Validation. The same PBE (no SOC) treatment is applied to every pair for which we have an explicit superlattice offset
(results/dft_offsets.json: Si|Ge, Si|AlAs, AlAs|InAs, AlAs|GaAs, InAs|ZnTe, CdTe|HgTe, and ZnTe|CdTe when it lands). The RMS
residual is the error bar of the method in this code, at this level of theory. SOC and hybrid-functional corrections are applied
afterwards, as for the bridge chain.

Usage: python bpe_align.py --np 4     (results/bpe_align.json; bulk only, ~1 h on 4 cores)
"""
from __future__ import annotations

import argparse
import json
import os
import re
import glob
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np
from ase.build import bulk
from ase.spacegroup import crystal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from qe_offset import A_EXP                                   # noqa: E402  experimental lattice constants (A)

RESULTS = os.path.join(os.path.dirname(HERE), 'results', 'bpe_align.json')
OFFSETS = os.path.join(os.path.dirname(HERE), 'results', 'dft_offsets.json')
HA = 27.211386
ECUT = 80.0                                                   # Ry, as qe_offset.py
# SrCd2Sb2: PBE vc-relax (srcd2sb2_bulk.py, 2026-12-16): CaAl2Si2 type, P-3m1
SRCD2SB2 = dict(a=4.709927, c=7.724530, z_Cd=0.6316784, z_Sb=0.2462225)
NBC = {'SrCd2Sb2': [(4, 2), (5, 2), (5, 3), (6, 3), (2, 1)],  # first = main choice
       # Shortlist of the wide screen without explicit offsets (2026-12-19). Not tetrahedral, so the band counts are a
       # convention: main = the (2, 1)-per-2-atom rule scaled by formula units of a tetrahedral-like sublattice; the spread
       # over the alternatives is part of the error bar (validation covers only tetrahedral pairs).
       'Mg2Si': [(2, 1), (3, 1), (4, 2)],                     # antifluorite, 8 valence e per f.u. like Si2
       'FeSi2': [(16, 8), (24, 12), (8, 4), (12, 6)],         # beta (Cmca), 8 f.u. per primitive cell
       'CrSi2': [(6, 3), (9, 4), (3, 2), (12, 6)],            # C40, 3 f.u.
       'FeS2': [(8, 4), (12, 8), (12, 6), (4, 2)],            # pyrite, 4 f.u.; (12, 8) = Fe t2g / eg counts
       'MoTe2': [(4, 2), (2, 1), (2, 2), (6, 3)]}             # 2H, 2 f.u.; (2, 2) = Mo dz2 / d(xy, x2-y2)
MATS = ['Si', 'Ge', 'AlAs', 'GaAs', 'InAs', 'ZnTe', 'CdTe', 'HgTe', 'SrCd2Sb2']
COD = os.path.join(os.path.dirname(HERE), 'data', 'cod')     # CIFs from the Crystallography Open Database (ID in the name)
CIF = {'FeSi2': 'FeSi2_beta_2106045.cif', 'CrSi2': 'CrSi2_1532201.cif', 'Mg2Si': 'Mg2Si_1010412.cif',
       'FeS2': 'FeS2_pyrite_5000115.cif', 'MoTe2': 'MoTe2_2H_2310465.cif'}


def env():
    qe = os.environ.get('QE_BIN', os.path.expanduser('~/opt/qe/bin'))
    mpi = os.environ.get('DMT_MPIRUN', 'mpirun --allow-run-as-root')
    pseudo = os.environ.get('IFX_PSEUDO', os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces',
                                                       'pseudo'))
    return qe, mpi, pseudo


def primitive(at):
    import spglib
    from ase import Atoms
    lat, pos, num = spglib.standardize_cell((at.cell[:], at.get_scaled_positions(), at.numbers), to_primitive=True,
                                            symprec=1e-3)
    return Atoms(numbers=num, cell=lat, scaled_positions=pos, pbc=True)


def cell(mat):
    if mat in CIF:                                            # experimental structure, primitive cell
        from ase.io import read
        return primitive(read(os.path.join(COD, CIF[mat])))
    if mat == 'SrCd2Sb2':
        s = SRCD2SB2
        return crystal(['Sr', 'Cd', 'Sb'], basis=[(0, 0, 0), (1 / 3, 2 / 3, s['z_Cd']), (1 / 3, 2 / 3, s['z_Sb'])],
                       spacegroup=164, cellpar=[s['a'], s['a'], s['c'], 90, 90, 120])
    if mat in ('Si', 'Ge'):
        return bulk(mat, 'diamond', a=A_EXP[mat])
    return bulk(mat, 'zincblende', a=A_EXP[mat])


def kgrid(atoms, dens):
    return [max(1, int(np.ceil(dens / l))) for l in atoms.cell.lengths()]


def pw(tag, atoms, k, calc, nbnd=None):
    _, _, pseudo = env()
    sym = atoms.get_chemical_symbols()
    els = sorted(set(sym), key=sym.index)
    from ase.data import atomic_masses, atomic_numbers
    nb = f', nbnd={nbnd}' if nbnd else ''
    # small cold smearing for all: PBE closes/inverts the InAs and HgTe gaps (fixed occupations then stall); bands by index
    return (f"&control\n  calculation='{calc}', prefix='{tag}', outdir='./tmp', pseudo_dir='{pseudo}', disk_io='{"nowf" if calc == "nscf" else "low"}'\n/\n"
            f"&system\n  ibrav=0, nat={len(sym)}, ntyp={len(els)}, ecutwfc={ECUT}, occupations='smearing', smearing='mv', "
            f"degauss=0.002{nb}\n/\n&electrons\n  conv_thr=1d-10, mixing_beta=0.2\n/\n"
            + 'ATOMIC_SPECIES\n' + ''.join(f'  {e} {atomic_masses[atomic_numbers[e]]:.3f} {e}.upf\n' for e in els)
            + 'CELL_PARAMETERS angstrom\n' + ''.join(f'  {v[0]:.10f} {v[1]:.10f} {v[2]:.10f}\n' for v in atoms.cell)
            + 'ATOMIC_POSITIONS angstrom\n' + ''.join(f'  {s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}\n' for s, p in
                                                      zip(sym, atoms.positions))
            + 'K_POINTS automatic\n  ' + ' '.join(map(str, k)) + ' 0 0 0\n')


def run(wd, tag, text, np_):
    qe, mpi, _ = env()
    if os.path.exists(os.path.join(wd, f'{tag}.done')):
        return
    open(os.path.join(wd, f'{tag}.in'), 'w').write(text)
    nk = min(np_, 2)
    subprocess.run(f'cd {wd} && {mpi} -np {np_} {qe}/pw.x -nk {nk} -in {tag}.in > {tag}.out 2>&1', shell=True, check=True)
    if 'convergence NOT achieved' in open(os.path.join(wd, f'{tag}.out')).read():
        raise RuntimeError(f'{wd}/{tag}: SCF not converged')
    open(os.path.join(wd, f'{tag}.done'), 'w').close()


def bands(wd, prefix):
    r = ET.parse(os.path.join(wd, 'tmp', f'{prefix}.save', 'data-file-schema.xml')).getroot()
    nel = float(r.find('.//nelec').text)
    ks = r.findall('.//ks_energies')
    w = np.array([float(e.find('k_point').attrib['weight']) for e in ks])
    E = np.array([[float(x) for x in e.find('eigenvalues').text.split()] for e in ks]) * HA
    return E, w / w.sum(), int(round(nel / 2))


def bpe(E, w, nocc, nvb, ncb):
    vb, cb = E[:, :nocc], E[:, nocc:]
    Ev = vb[:, -1].max()
    mv = (w * vb[:, -nvb:].mean(axis=1)).sum()
    mc = (w * cb[:, :ncb].mean(axis=1)).sum()
    return 0.5 * (mv + mc) - Ev, float(cb[:, 0].min() - Ev)


def explicit_offsets():
    """Ev(B) - Ev(A), natural (unstrained), PBE without SOC, from the explicit superlattices."""
    if not os.path.exists(OFFSETS):
        return []
    return [(d['A'], d['B'], d['dEv']) for d in json.load(open(OFFSETS)) if d.get('xc', 'PBE') == 'PBE' and not d.get('soc')]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--np', type=int, default=4)
    ap.add_argument('--mats', nargs='+', default=MATS)
    ap.add_argument('--work', default=os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'bpe'))
    a = ap.parse_args()
    res = json.load(open(RESULTS)) if os.path.exists(RESULTS) else {}
    res.setdefault('mats', {})
    for mat in a.mats:
        wd = os.path.join(a.work, mat); os.makedirs(wd, exist_ok=True)
        at = cell(mat)
        run(wd, 'scf', pw('bp', at, kgrid(at, 40.0), 'scf'), a.np)
        E0, _, nocc = bands(wd, 'bp')
        run(wd, 'nscf', pw('bp', at, kgrid(at, 60.0), 'nscf', nbnd=nocc + 8), a.np)
        E, w, nocc = bands(wd, 'bp')
        for f in glob.glob(os.path.join(wd, 'tmp', '*.save', 'wfc*.dat')):   # disk: keep only the xml
            os.remove(f)
        choices = NBC.get(mat, [(2, 1)])
        vals = {f'{nv},{nc}': bpe(E, w, nocc, nv, nc)[0] for nv, nc in choices}
        main_key = f'{choices[0][0]},{choices[0][1]}'
        res['mats'][mat] = dict(EBP_minus_Ev=vals[main_key], EBP_minus_Ev_choices=vals, NVB_NCB=main_key,
                                gap_PBE_grid=bpe(E, w, nocc, 1, 1)[1], nk_irr=len(w), k_nscf=kgrid(at, 60.0))
        print(mat, json.dumps(res['mats'][mat]), flush=True)
        json.dump(res, open(RESULTS, 'w'), indent=1)

    M = res['mats']
    bp = {m: v['EBP_minus_Ev'] for m, v in M.items()}
    # validation against explicit superlattice offsets
    val = []
    for A, B, d in explicit_offsets():
        if A in bp and B in bp:
            pred = bp[A] - bp[B]
            val.append(dict(pair=f'{A}|{B}', dEv_explicit=d, dEv_BPE=pred, resid=pred - d))
    res['validation'] = val
    if val:
        r = np.array([v['resid'] for v in val])
        res['validation_rms'] = float(np.sqrt((r ** 2).mean())); res['validation_mean'] = float(r.mean())
    if 'Si' in bp:
        res['Ev_minus_EvSi_PBE'] = {m: bp['Si'] - v for m, v in bp.items()}
        if 'SrCd2Sb2' in M:
            ch = M['SrCd2Sb2']['EBP_minus_Ev_choices']
            res['SrCd2Sb2_Ev_minus_EvSi_PBE_choices'] = {k: bp['Si'] - v for k, v in ch.items()}
    json.dump(res, open(RESULTS, 'w'), indent=1)
    print(json.dumps({k: res[k] for k in res if k != 'mats'}, indent=1))


if __name__ == '__main__':
    main()
