"""Write si.eig (EPW eig_read) for the SOC coarse grid from scalar G0W0 corrections (2026-12-04).

Inputs: QP_JSON (si_gw_yambo.py qp.json: irreducible k, scalar PBE energies and G0W0 corrections) and the SOC EPW setup's nscf.in +
si.save/data-file-schema.xml (full K^3 grid, 32 spinor bands, in EPW's k order). For every full-grid k: find its irreducible partner (the 48 operations of
O_h, plus time reversal; diamond eigenvalues are invariant under the point group), then add to each SOC PBE energy the scalar
correction interpolated in energy at that k (energies relative to each calculation's own VBM): SOC splits bands by <= 44 meV, over
which the correction is smooth. Checks: every k mapped; the scalar PBE energies of the partner match the SOC ones to within the SOC
splitting.
    python dft/Si_epw/si_gw_eig.py QP_JSON SOC_DIR       -> SOC_DIR/si.eig, SOC_DIR/si_gw_eig.json (summary)
GW_SMOOTH=1 (2026-12-07): replace the per-k corrections by a smooth function of the PBE energy, fitted separately to all valence and
all conduction states of the irreducible grid within GW_SMOOTH_WIN (3 eV) of the band edge (quadratic in E - E_edge). Why: the raw per-k corrections scatter by 10-30 meV between
coarse k; Wannier interpolation spreads that scatter into the 0-50 meV hole range and made the heavy-hole band 13-17 % heavier, while the
GW data near the VBM allow <= ~2 %. The fit keeps the gap, the bandwidth stretch and the slope dDelta/dE at the band edges (which set the
GW mass change, m_GW/m_PBE = 1/(1 + slope)); its rms residual is reported.
"""
import itertools, json, os, re, sys
import numpy as np

qpf, d = sys.argv[1], sys.argv[2]
qp = json.load(open(qpf))
kirr = np.array(qp['k_cart_2pi_a']); E0 = np.array(qp['e_pbe_eV']); DQ = np.array(qp['dqp_eV'])
B = np.array([[-1, -1, 1], [1, 1, 1], [-1, 1, -1]], float)          # fcc reciprocal vectors (rows), 2pi/a
Binv = np.linalg.inv(B)
# full-grid k and SOC PBE energies, in EPW's (nscf) order, from the QE XML (nscf.out does not print bands for > 100 k)
import xml.etree.ElementTree as ET
HA = 27.211386245988
root = ET.parse(os.path.join(d, 'si.save', 'data-file-schema.xml')).getroot()
kse = root.findall('.//band_structure/ks_energies')
kcart = np.array([[float(x) for x in k.find('k_point').text.split()] for k in kse])
E = np.array([[float(x) for x in k.find('eigenvalues').text.split()] for k in kse]) * HA
kcr = kcart @ Binv
lines = open(os.path.join(d, 'nscf.in')).read().split('K_POINTS crystal')[1].split('\n')[2:]
kin = np.array([[float(x) for x in l.split()[:3]] for l in lines if len(l.split()) >= 4])
assert len(kin) == len(kcr) and np.allclose(kin, kcr, atol=1e-6), 'XML k order differs from nscf.in'
nk, nb = len(kcr), E.shape[1]
vbm_soc = E[:, 7].max()                                              # 8 valence electrons, spinor bands 1-8
vbm_sc = E0[:, 3].max()
ops = [np.array(p) for p in itertools.permutations(np.eye(3))]
ops = [P * np.array(s)[:, None] for P in ops for s in itertools.product((1, -1), repeat=3)]   # 48 O_h matrices
part = np.full(nk, -1)
for i, k in enumerate(kcart):
    for j, kp in enumerate(kirr):
        for R in ops:
            c = (R @ kp - k) @ Binv
            if np.allclose(c, np.round(c), atol=1e-5):
                part[i] = j; break
        if part[i] >= 0:
            break
assert (part >= 0).all(), f'{(part < 0).sum()} k without irreducible partner'
SMOOTH = os.environ.get('GW_SMOOTH', '0') == '1'
fits = {}
if SMOOTH:
    ev = E0[:, :4].ravel() - vbm_sc; dv = DQ[:, :4].ravel()                      # scalar valence: bands 1-4
    cbm_sc = E0[:, 4].min(); ec = E0[:, 4:].ravel() - cbm_sc; dc = DQ[:, 4:].ravel()
    WIN = float(os.environ.get('GW_SMOOTH_WIN', 3.0))              # fit window from each band edge (eV): what holes and the gap see
    sv = ev > -WIN; sc = ec < WIN
    pv = np.polyfit(ev[sv], dv[sv], 2); pc = np.polyfit(ec[sc], dc[sc], 2)
    dv, ev, dc, ec = dv[sv], ev[sv], dc[sc], ec[sc]
    fits = dict(window_eV=WIN, n_valence=int(sv.sum()), n_conduction=int(sc.sum()), valence=dict(coef=pv.tolist(), slope_at_vbm=float(pv[1]), rms_eV=float(np.std(dv - np.polyval(pv, ev)))),
                conduction=dict(coef=pc.tolist(), slope_at_cbm=float(pc[1]), rms_eV=float(np.std(dc - np.polyval(pc, ec))),
                                edge_offset_eV=float(cbm_sc - vbm_sc)))
    print('GW_SMOOTH fits:', json.dumps(fits, indent=1))
Egw = E.copy(); mism = []
for i in range(nk):
    e_sc = E0[part[i]] - vbm_sc; o = np.argsort(e_sc)
    es = E[i] - vbm_soc
    m = es <= e_sc[o][-1] + 1e-6
    if SMOOTH:                                                       # valence: spinor bands 1-8; conduction: from 9, relative to the scalar CBM
        cb = np.arange(nb) >= 8
        Egw[i, ~cb] = E[i, ~cb] + np.polyval(pv, es[~cb])
        Egw[i, cb] = E[i, cb] + np.polyval(pc, es[cb] - fits['conduction']['edge_offset_eV'])
    else:
        Egw[i, m] = E[i, m] + np.interp(es[m], e_sc[o], DQ[part[i]][o])
        Egw[i, ~m] = E[i, ~m] + DQ[part[i]][o][-1]                   # above the highest corrected band: its correction
    # SOC vs scalar: spinor pairs (2n-1, 2n) <-> scalar band n, within the SOC splitting
    mism.append(np.max(np.abs(0.5 * (es[0:2 * len(e_sc):2] + es[1:2 * len(e_sc):2]) - e_sc[o])))
mism = np.array(mism)
with open(os.path.join(d, 'si.eig'), 'w') as f:
    f.write(f'G0W0@PBE (scalar, Yambo) corrections on SOC PBE energies, {nk} k, {nb} bands, eV\n')
    for i in range(nk):
        f.write(f'{i + 1} {kcr[i, 0]:.8f} {kcr[i, 1]:.8f} {kcr[i, 2]:.8f}\n')
        f.write(' '.join(f'{x:.8f}' for x in Egw[i]) + '\n')
gap = lambda e: float(e[:, 8].min() - e[:, 7].max())
summ = dict(qp_json=qpf, nk=nk, nbnd=nb, max_scalar_soc_mismatch_eV=float(mism.max()), median_mismatch_eV=float(np.median(mism)),
            gap_soc_pbe_grid=gap(E), gap_soc_gw_grid=gap(Egw), smooth=SMOOTH, smooth_fits=fits, vbm_shift_eV=float(Egw[:, 7].max() - E[:, 7].max()))
json.dump(summ, open(os.path.join(d, 'si_gw_eig.json'), 'w'), indent=1)
print(json.dumps(summ, indent=1))
assert mism.max() < 0.06, 'scalar and SOC PBE energies do not match: check the k mapping'
