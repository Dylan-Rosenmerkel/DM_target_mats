"""TB09(+SOC) bands of SrSn2As2 along kx and kz through Gamma, for the k.p (BHZ) refit.

TB09 eigenvalues cannot be obtained off the SCF grid in GPAW: fixed_density() runs but silently loses the TB09 potential
(InSb smoke test: Gamma ordering came out PBE-like, inverted). So every line point k_t gets its own TB09 SCF on the
Gamma-centred 8^3 grid SHIFTED by k_t (an equal-weight uniform grid, a valid BZ sampling that contains k_t), and SOC is applied
on that grid. Validation: the same procedure for r2SCAN at kx = 0.05 1/A is compared with r2SCAN fixed_density
(runs/gpaw/gpaw_r2scan_expt_soc.json).
Caveat: each SCF has its own potential reference (G=0 term), so absolute energies may differ by a few meV between points; gaps
(Ec - Ev) at one k are unaffected.
Usage: mpiexec -n 4 gpaw python tb09_lines.py      -> tb09_lines.json (cwd; resumes from completed points)
Env: ECUT (600), NKG (8), POINTS (comma list like 'G,x0.025,...').
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio, kpaths
from gpaw import GPAW, PW, FermiDirac, Mixer
from gpaw.mpi import world
from dftkit.gpaw_gap import XC, soc_gap

ECUT = int(os.environ.get('ECUT', 600)); NKG = int(os.environ.get('NKG', 8))
POINTS = os.environ.get('POINTS', 'tb09:G,r2scan:x0.050,tb09:x0.025,tb09:x0.050,tb09:x0.080,tb09:z0.025,tb09:z0.050,tb09:z0.080').split(',')
z = json.load(open(os.path.join(HERE, 'expt_z.json')))
at0 = qeio.structure(z['zSn'], z['zAs'])
OUT = 'tb09_lines.json'
res = json.load(open(OUT)) if os.path.exists(OUT) else {}


def run(xc, tag):
    kc = np.zeros(3) if tag == 'G' else {'x': np.array([1., 0, 0]), 'z': np.array([0, 0, 1.])}[tag[0]] * float(tag[1:])
    s = np.ravel(kpaths.cart_to_crystal(kc, at0))
    g = np.arange(NKG) / NKG
    grid = np.array([[a, b, c] for a in g for b in g for c in g]) + s
    grid = (grid + 0.5) % 1.0 - 0.5
    for attempt in range(2):
        try:
            at = at0.copy()
            kw = dict(mixer=Mixer(beta=0.05, nmaxold=5, weight=50.0)) if attempt else {}
            at.calc = GPAW(mode=PW(ECUT), xc=XC[xc], kpts=grid, occupations=FermiDirac(0.1 if attempt else 0.05),
                           convergence={'density': 1e-6, 'eigenstates': 1e-9}, txt=f'lines_{xc}_{tag}.txt', **kw)
            at.get_potential_energy(); break
        except AssertionError:
            if attempt:
                raise
    calc = at.calc
    kb = calc.get_bz_k_points()
    i = int(np.argmin(np.linalg.norm((kb - s + 0.5) % 1.0 - 0.5, axis=1)))
    out = {}
    for lab, ch in (('Sn_s', ({'Sn'}, 0)), ('As_p', ({'As'}, 1))):
        r = soc_gap(calc, kb, [str(j) for j in range(len(kb))], char=ch, char_k=i, on_grid=True)
        out[lab] = r['char']
    c = out['As_p']; n = c['nocc'] - c['lo']; E = np.array(c['energies']) + r['vbm']
    return dict(xc=xc, k_cart=kc.tolist(), k_crys=s.tolist(), dk_found=float(np.linalg.norm((kb[i] - s + 0.5) % 1.0 - 0.5)),
                Ev=float(E[n - 1]), Ec=float(E[n]), window_E=E.tolist(), char=out, efermi=float(calc.get_fermi_level()),
                nk_bz=len(kb), nk_ibz=len(calc.get_ibz_k_points()), ecut=ECUT, nkg=NKG)


for p in POINTS:
    xc, tag = p.split(':')
    if p in res:
        continue
    res[p] = run(xc, tag)
    if world.rank == 0:
        json.dump(res, open(OUT, 'w'), indent=1)
        print(p, 'gap(k) %.1f meV' % (1e3 * (res[p]['Ec'] - res[p]['Ev'])), 'IBZ', res[p]['nk_ibz'], flush=True)
