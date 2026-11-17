"""Z2 invariant from parity eigenvalues (Fu & Kane, PRB 76, 045302, 2007) for centrosymmetric crystals, with GPAW + SOC.

  mpiexec -n 4 gpaw python z2_parity.py <xc> <system> [kgrid]        xc: pbe | r2scan | tb09     system: srsn2as2 | asn | si

nu0 = prod_{8 TRIM} delta_i,  delta_i = prod_{occupied Kramers pairs} xi = (-1)^{N_odd(i) / 2}
(N_odd = number of occupied SOC spinor states with odd parity at TRIM i; Kramers partners share parity, so N_odd is even).

Method:
  * scalar-relativistic SCF on a Gamma-centred even k grid (every TRIM is a grid point, so TB09 needs no non-self-consistent step);
  * parity of each scalar state at a TRIM from the pseudo wave function: with the inversion centre at the origin and the TRIM
    k = K/2 (K a reciprocal-lattice vector), psi(-r) = xi psi(r) <=> u(-r) = xi exp(2 pi i K.s) u(r), s the fractional position
    (the PAW pseudo wave function has the same parity as the all-electron one: inversion maps augmentation spheres onto each other);
  * SOC second-variational (gpaw.spinorbit.soc_eigenstates; PBE xc part of dV/dr for meta-GGAs, as dft/SrSn2As2/gpaw_soc.py).
    SOC conserves parity, so each SOC state's parity is sum_n |v_n|^2 xi_n over its scalar components (checked to be +-1);
  * TRIM multiplicities from the IBZ weights (equivalent TRIMs share delta).
Validation systems: alpha-Sn (inverted at Gamma: nu0 = 1 with this parity counting) and Si (trivial: nu0 = 0).
Output: z2_<system>_<xc>.json (per TRIM: k, multiplicity, N_odd, delta; nu0; parity sums; gap at Gamma).
"""
import os, sys, json
import numpy as np
from ase.build import bulk
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
import gpaw.spinorbit as _gso
from gpaw.spinorbit import soc_eigenstates
from gpaw.xc import XC as _XC

HERE = os.path.dirname(os.path.abspath(__file__))
_orig, _PBE = _gso.soc, _XC('PBE')
_gso.soc = lambda a, xc, D_sp, ignore_xc_potential=False: _orig(
    a, _PBE if ('MGGA' in getattr(xc, 'name', '') or getattr(xc, 'type', '') == 'MGGA') else xc, D_sp, ignore_xc_potential)
XC = {'pbe': 'PBE', 'r2scan': 'MGGA_X_R2SCAN+MGGA_C_R2SCAN', 'tb09': 'TB09'}

xc, system = sys.argv[1], sys.argv[2]
K = int(sys.argv[3]) if len(sys.argv) > 3 else 8


def structure():
    if system == 'srsn2as2':
        sys.path.insert(0, HERE)
        import qeio
        z = json.load(open(os.path.join(HERE, 'expt_z.json')))
        return qeio.structure(z['zSn'], z['zAs'])
    el, a = {'asn': ('Sn', 6.4892), 'si': ('Si', 5.431)}[system]
    at = bulk(el, 'diamond', a=a)
    at.translate(-0.125 * a * np.ones(3))          # inversion centre (bond midpoint) at the origin
    at.wrap()
    return at


at = structure()
s = at.get_scaled_positions()
inv_ok = all(np.min(np.linalg.norm(((-p - s + 0.5) % 1.0) - 0.5, axis=1)) < 1e-4 for p in s)
assert inv_ok, 'the origin is not an inversion centre of this structure'
nb = {'srsn2as2': 40, 'asn': 16, 'si': 16}[system]
tag = f'z2_{system}_{xc}_k{K}'
calc = GPAW(mode=PW(600 if system == 'srsn2as2' else 400), xc=XC[xc], kpts={'size': (K, K, K), 'gamma': True},
            occupations=FermiDirac(0.01), nbands=nb, convergence={'density': 1e-6, 'bands': nb - 4}, txt=f'{tag}.txt')
at.calc = calc
at.get_potential_energy()

nval = int(round(calc.get_number_of_electrons()))            # occupied SOC (spinor) states
ibz = calc.get_ibz_k_points(); wk = calc.get_k_point_weights()
trim = [i for i, k in enumerate(ibz) if np.allclose(2 * k, np.round(2 * k), atol=1e-6)]
gd_N = None
res = {'system': system, 'xc': xc, 'kgrid': K, 'nval_soc': nval, 'trims': []}
soc = soc_eigenstates(calc)
for i in trim:
    kv = ibz[i]; Kint = np.round(2 * kv).astype(int)
    xi = []
    for n in range(nb):
        u = calc.get_pseudo_wave_function(band=n, kpt=i, periodic=True)
        if world.rank != 0:
            continue
        N = np.array(u.shape)
        idx = [np.arange(m) for m in N]
        sf = np.stack(np.meshgrid(*[ix / m for ix, m in zip(idx, N)], indexing='ij'), -1)
        um = u[tuple(np.meshgrid(*[(-ix) % m for ix, m in zip(idx, N)], indexing='ij'))]   # u(-r)
        ph = np.exp(2j * np.pi * (sf @ Kint))
        xi.append(float(np.real(np.vdot(ph * u, um) / np.vdot(u, u))))
    if world.rank != 0:
        continue
    xi = np.array(xi)
    wf = soc[i]                                   # SOC eigenstates at this IBZ k (BZWaveFunctions item)
    v = wf.v_msn                                  # (2 nb, 2 spins, nb): components on the scalar states
    w2 = (np.abs(v) ** 2).sum(1)                  # (2 nb, nb)
    p_soc = w2 @ xi                               # parity expectation of each SOC state
    order = np.argsort(wf.eig_m)
    occ = order[:nval]
    n_odd = int(np.sum(p_soc[occ] < 0))
    mult = int(round(wk[i] * K ** 3))
    eig = np.sort(wf.eig_m)
    res['trims'].append(dict(k=kv.tolist(), multiplicity=mult, n_odd=n_odd, delta=int((-1) ** (n_odd // 2)),
                             parity_purity_min=float(np.min(np.abs(p_soc[occ]))), scalar_parity=np.round(xi, 3).tolist(),
                             gap_at_trim=float(eig[nval] - eig[nval - 1]),
                             top_parities=[int(np.sign(p_soc[o])) for o in order[nval - 4:nval + 4]]))
if world.rank == 0:
    tot = sum(t['multiplicity'] for t in res['trims'])
    assert tot == 8, f'TRIM multiplicities sum to {tot}, expected 8'
    nu0 = int(np.prod([t['delta'] ** t['multiplicity'] for t in res['trims']]) < 0)
    res['nu0'] = nu0
    json.dump(res, open(f'{tag}.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'trims'}), flush=True)
    for t in res['trims']:
        print(t['k'], 'mult', t['multiplicity'], 'N_odd', t['n_odd'], 'delta', t['delta'], 'purity', round(t['parity_purity_min'], 3),
              'gap', round(t['gap_at_trim'], 4), 'parities around E_F (4 below | 4 above):', t['top_parities'], flush=True)
