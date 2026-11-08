"""r2SCAN+SOC bands on short lines through Gamma and L for a chain material (k.p fits for the dense-k splice).

  python narrow_gap_lines.py <chain_workspace> <out.json> [nval]

Structure: the chain workspace's relaxed primitive cell (dmchain.stages.atoms_from_ws). Lines (Cartesian, 1/A):
  'kx=' along an in-plane direction perpendicular to the 3-fold axis, 'kz=' along the 3-fold axis (sum of the rhombohedral
  vectors), both through Gamma, 0..0.10 1/A; the same two directions through L = (1/2, 0, 0) ('Lx=', 'Lz=').
SOC second-variational on top of a scalar r2SCAN SCF (8^3), with the PBE xc part in dV/dr (GPAW cannot form it for meta-GGAs;
same choice as dft/SrSn2As2/gpaw_soc.py, validated there against QE to 5-7 meV). Output format = gpaw_soc.py (labels, vb, cb, ...).
"""
import os, sys, json
import numpy as np
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.path.insert(0, os.path.join(REPO, 'src'))
from gpaw import GPAW, PW, FermiDirac
import gpaw.spinorbit as _gso
from gpaw.spinorbit import soc_eigenstates
from gpaw.xc import XC as _XC
from dmchain.stages import atoms_from_ws

_orig, _PBE = _gso.soc, _XC('PBE')
_gso.soc = lambda a, xc, D_sp, ignore_xc_potential=False: _orig(a, _PBE if 'MGGA' in getattr(xc, 'name', '') or getattr(xc, 'type', '') == 'MGGA' else xc, D_sp, ignore_xc_potential)

ws, out = sys.argv[1], sys.argv[2]
at = atoms_from_ws(ws)
nval = int(sys.argv[3]) if len(sys.argv) > 3 else None
cell = at.cell[:]; B = 2 * np.pi * np.linalg.inv(cell).T
zhat = cell.sum(0); zhat /= np.linalg.norm(zhat)
xhat = np.cross(zhat, [0, 0, 1.0]) if abs(zhat[2]) < 0.9 else np.cross(zhat, [1.0, 0, 0]); xhat /= np.linalg.norm(xhat)
to_frac = lambda kc: np.linalg.solve(B.T, kc)
L = 0.5 * B[0]
lab, pts = [], []
if os.environ.get('KZ_FULL'):                     # extra: the 3-fold axis out to the zone boundary, plus in-plane offsets along it
    kzmax = float(os.environ['KZ_FULL'])
    for t in np.arange(0.11, kzmax + 1e-9, 0.01):
        lab.append(f'kz={t:.3f}'); pts.append(to_frac(t * zhat))
    for t in np.arange(0.10, kzmax + 1e-9, 0.04):
        for x in (0.01, 0.02, 0.04):
            lab.append(f'kz={t:.3f},kx={x:.3f}'); pts.append(to_frac(t * zhat + x * xhat))
for name, origin in (() if os.environ.get('KZ_FULL') else (('k', np.zeros(3)), ('L', L))):
    for d, hat in (('x', xhat), ('z', zhat)):
        for t in np.arange(0 if d == 'x' else 0.01, 0.1001, 0.01 if d == 'z' else 0.005):
            lab.append(f'{name}{d}={t:.3f}' if name == 'k' else f'L{d}={t:.3f}'); pts.append(to_frac(origin + t * hat))
gpw = os.path.join(os.path.dirname(out), 'r2scan_scf.gpw')
if not os.path.exists(gpw):
    at.calc = GPAW(mode=PW(600), xc='MGGA_X_R2SCAN+MGGA_C_R2SCAN', kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.01),
                   convergence={'density': 1e-6, 'eigenstates': 1e-9}, txt=gpw.replace('.gpw', '.txt'))
    at.get_potential_energy(); at.calc.write(gpw)
calc = GPAW(gpw).fixed_density(kpts=np.array(pts), symmetry='off', nbands=60, convergence={'bands': 48}, txt=out.replace('.json', '.txt'))
nv = nval or int(round(calc.get_number_of_electrons()))
e = soc_eigenstates(calc).eigenvalues()
vb, cb = e[:, nv - 1], e[:, nv]
res = dict(labels=lab, k_crystal=np.array(pts).tolist(), vb=vb.tolist(), cb=cb.tolist(), vb2=e[:, nv - 2].tolist(), cb2=e[:, nv + 1].tolist(),
           zhat=zhat.tolist(), xhat=xhat.tolist(), nval=nv, gap_direct_min=float(np.min(cb - vb)),
           direct_min_at=lab[int(np.argmin(cb - vb))])
json.dump(res, open(out, 'w'), indent=1)
print({k: v for k, v in res.items() if not isinstance(v, list)}, flush=True)
