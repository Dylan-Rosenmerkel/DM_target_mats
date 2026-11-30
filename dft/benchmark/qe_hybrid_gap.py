"""Self-consistent HSE06+SOC gaps with Quantum ESPRESSO (ACE, noncollinear, PseudoDojo FR NC potentials).

QE cannot evaluate hybrid eigenvalues off the SCF grid, so band edges between grid points (Si CBM at ~0.85 X) are obtained with
a PBE dispersion correction from the same code and settings:
    E_g = E_g^HSE(grid) + [E_g^PBE(grid + edge k-set) - E_g^PBE(grid)]
The edge k-set is gap_benchmark.MATERIALS[...] points (plus the char k-point); the correction is small when the edges are on
the grid (GaAs, Ge: Gamma and L are on an even Gamma-centred grid). The orbital character at the char k-point (projwfc.x on the
HSE SCF) gives the signed gap with the same rule as everywhere else (dftkit.gpaw_gap.signed_gap_from_char).
Usage: python qe_hybrid_gap.py MATERIAL [NQ]     (cwd = work dir with ../qe_soc/pseudo; NP env = MPI ranks)
Output: qe_hse_<MATERIAL>_nq<NQ>.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import os, re, sys, json, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
from gap_benchmark import MATERIALS
from qe_soc_bench import PSEUDO, zval, parse_projwfc
from dftkit.gpaw_gap import signed_gap_from_char

PSEUDO_DIR = os.environ.get('PSEUDO_DIR', dmt_expand('~/work/qe_soc/pseudo'))
QE = dmt_expand('~/opt/qe/bin'); NP = int(os.environ.get('NP', 1))
ECUT = {'Si': 50}.get                                    # Ry; d-electron potentials need more


def inp(at, calc, xc, kblock, nbnd, nq=None, prefix='x'):
    species = sorted(set(at.get_chemical_symbols()))
    ecut = max(ECUT(el, 80) for el in species)
    # ecutfock: QE's default 4*ecutwfc (320 Ry for d-electron potentials) needed 23.6 GB for GaAs; 120 Ry is the usual converged choice
    hyb = (f", input_dft='hse', nqx1={nq}, nqx2={nq}, nqx3={nq}, ecutfock={min(4 * ecut, int(os.environ.get('ECUTFOCK', 120)))}"
           if xc == 'hse' else '')
    s = [f"&control\n  calculation='{calc}', prefix='{prefix}', outdir='./tmp', pseudo_dir='{PSEUDO_DIR}', verbosity='high'\n/",
         f"&system\n  ibrav=0, nat={len(at)}, ntyp={len(species)}, ecutwfc={ecut}, noncolin=.true., lspinorb=.true., nbnd={nbnd},"
         f"\n  occupations='smearing', smearing='gauss', degauss=0.002{hyb}\n/",
         "&electrons\n  conv_thr=1d-9" + (", diago_full_acc=.true." if calc == 'bands' else '') + "\n/",
         'ATOMIC_SPECIES'] + [f'{el} 1.0 {PSEUDO[el]}.upf' for el in species]
    s += ['CELL_PARAMETERS angstrom'] + [' '.join(f'{x:.10f}' for x in v) for v in at.cell[:]]
    s += ['ATOMIC_POSITIONS crystal'] + [f'{a.symbol} ' + ' '.join(f'{x:.10f}' for x in p) for a, p in zip(at, at.get_scaled_positions())]
    return '\n'.join(s) + '\n' + kblock


def run(exe, name, np_=NP):
    subprocess.run(f'{DMT_MPIRUN} -np {np_} {QE}/{exe} -in {name}.in > {name}.out 2>&1', shell=True, check=True)


def eigs(out):
    """All eigenvalues (eV) per k-point from a verbosity='high' pw.x output (last occurrence)."""
    txt = open(out).read().split('End of self-consistent calculation')[-1].split('End of band structure calculation')[-1]
    blocks = re.split(r'\n\s+k =', txt)[1:]
    E = []
    for b in blocks:
        b = b.split('occupation numbers')[0].split('highest')[0].split('the Fermi')[0]
        body = b.split('bands (ev):')[1] if 'bands (ev):' in b else ''
        vals = [float(x) for x in re.findall(r'-?\d+\.\d+', body)]
        if vals:
            E.append(vals)
    n = min(len(e) for e in E)
    return np.array([e[:n] for e in E])


def gap(E, nel):
    return float(E[:, nel].min() - E[:, nel - 1].max())


def material(name, nq):
    build, eg, note, pts, kg, char, char_lab, compare = MATERIALS[name]
    if os.environ.get('KG'):
        kg = (int(os.environ['KG']),) * 3                # smoke tests
    at = build(); nel = int(round(sum(zval(el) for el in at.get_chemical_symbols()))); nbnd = nel + 16
    d = f'hse_{name}'; os.makedirs(d, exist_ok=True); os.chdir(d)
    grid = f'K_POINTS automatic\n{kg[0]} {kg[1]} {kg[2]} 0 0 0\n'
    # HSE06+SOC SCF on the grid
    tag = f'hse_nq{nq}'
    if not (os.path.exists(f'{tag}.out') and 'JOB DONE' in open(f'{tag}.out').read()):
        open(f'{tag}.in', 'w').write(inp(at, 'scf', 'hse', grid, nbnd, nq, prefix=tag)); run('pw.x', tag)
    Eh = eigs(f'{tag}.out'); g_hse = gap(Eh, nel)
    # character at the char k-point from the HSE SCF (projwfc lists every k of the grid; Gamma is the first)
    open('proj.in', 'w').write(f"&projwfc\n  prefix='{tag}', outdir='./tmp', filpdos='p', lsym=.false.\n/\n"); run('projwfc.x', 'proj', 1)
    E0, W0 = parse_projwfc_block('proj.out', char)
    lo = nel - 4; ci = dict(nocc=nel, lo=lo, weights=W0[lo:lo + 8].tolist(), energies=(E0[lo:lo + 8] - E0[nel - 1]).tolist())
    signed_k, inv, n_star = signed_gap_from_char(ci, float(E0[nel] - E0[nel - 1]))
    # PBE dispersion correction: same grid, then bands on the edge k-set
    if not (os.path.exists('pbe.out') and 'JOB DONE' in open('pbe.out').read()):
        open('pbe.in', 'w').write(inp(at, 'scf', 'pbe', grid, nbnd, prefix='pbe')); run('pw.x', 'pbe')
    Ep = eigs('pbe.out'); g_pbe_grid = gap(Ep, nel)
    ks = np.array(list(pts.values()), float)
    open('pbe_bands.in', 'w').write(inp(at, 'bands', 'pbe', f'K_POINTS crystal\n{len(ks)}\n' + ''.join(f'{k[0]} {k[1]} {k[2]} 1\n' for k in ks),
                                        nbnd, prefix='pbe')); run('pw.x', 'pbe_bands')
    Eb = eigs('pbe_bands.out'); Eall = np.vstack([Ep, Eb[:, :Ep.shape[1]]])
    g_pbe_all = gap(Eall, nel); corr = g_pbe_all - g_pbe_grid
    os.chdir('..')
    res = dict(material=name, nq=nq, kgrid=list(kg), nel=nel, gap_hse_grid=g_hse, gap_pbe_grid=g_pbe_grid, gap_pbe_edges=g_pbe_all,
               dispersion_corr=corr, gap_hse=g_hse + corr, signed_Gamma_hse=signed_k, inverted=inv, char=ci, eg_expt=eg)
    json.dump(res, open(f'qe_hse_{name}_nq{nq}.json', 'w'), indent=1)
    print(f'{name:5s} HSE06+SOC (nq={nq}): gap {1e3 * res["gap_hse"]:.0f} meV (grid {1e3 * g_hse:.0f}, PBE dispersion corr {1e3 * corr:+.0f}); '
          f'Gamma signed {1e3 * signed_k:.0f} (inverted={inv}); expt {1e3 * eg:.0f}', flush=True)


def parse_projwfc_block(out, char):
    """Energies and character weights at the FIRST k-point (Gamma) of a multi-k projwfc.x output."""
    syms, l = char
    txt = open(out).read()
    states = {int(m.group(1)): (m.group(3), int(m.group(4)))
              for m in re.finditer(r'state #\s*(\d+): atom\s+(\d+) \((\w+)\s*\).*?\(l=(\d)', txt)}
    first = re.split(r'\n\s*k =\s', txt)[1]
    E, W = [], []
    for b in re.split(r'==== e\(\s*\d+\) =\s*', first)[1:]:
        E.append(float(b.split()[0]))
        psi = b.split('|psi|^2')[0]
        W.append(sum(float(c) for c, i in re.findall(r'([\d.]+)\*\[#\s*(\d+)\]', psi)
                     if states[int(i)][0] in syms and states[int(i)][1] == l))
    return np.array(E), np.array(W)


if __name__ == '__main__':
    material(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2)
