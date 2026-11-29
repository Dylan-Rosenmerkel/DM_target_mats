"""G0W0@PBE + SOC for the SrSn2As2 Gamma gap (the calculation that decides the band ordering; see latex/full_report_z2.tex).

Method (as in C2DB, Haastrup et al. 2D Mater. 5, 042002 (2018)): scalar-relativistic PBE ground state; one-shot G0W0 quasiparticle
energies at Gamma for a window of bands around the gap (GPAW gpaw.response.g0w0); spin-orbit coupling added afterwards by
diagonalizing the SOC Hamiltonian on the GW-corrected scalar bands (gpaw.spinorbit.soc_eigenstates(eigenvalues=...)). Bands outside
the GW window are shifted rigidly with the nearest corrected band (valence with the VBM, conduction with the CBM), so the SOC mixing
with them is not distorted. The ordering at Gamma is read from the As-p weight of the SOC states, as for the DFT functionals
(dftkit.gpaw_gap.soc_gap): inverted if the conduction-band edge has more As-p than the valence-band edge.

Caveat built into the method: G0W0 corrects energies, not wave functions. If the PBE starting point is already inverted, the
corrections are applied to the inverted states; a large opposite correction is then the signal that the ordering would flip, which
is what we look for. A self-consistent GW would be needed to follow the states through a flip.

Stages (environment variables; outputs in the working directory, normally ~/work/gw_<TAG>):
  K        k-grid (Gamma-centred K^3; default 4)          ECUT_GS  plane-wave cutoff of the ground state (eV; default 500)
  ECUT_GW  response cutoff (eV; default 100)               EXTRAP   1 = extrapolate ecut -> infinity from three cutoffs
  PPA      1 = plasmon-pole approximation (default), 0 = full-frequency integration
  NB_MULT  bands in the ground state = NB_MULT x (plane waves at ECUT_GW); default 1.25 (G0W0 uses as many bands as plane waves)
Resumable: the ground state is written to gs_k{K}.gpw; G0W0 caches every q-point (qcache_<name>/), so a killed run continues at the
next q-point. The final result is gw_<name>.json.
"""
import os, sys, json, time
import numpy as np
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio                                                   # noqa: E402
from dftkit.gpaw_gap import gpaw_parallel                    # noqa: E402

K = int(os.environ.get('K', 4))
ECUT_GS = float(os.environ.get('ECUT_GS', 500))
ECUT_GW = float(os.environ.get('ECUT_GW', 100))
EXTRAP = os.environ.get('EXTRAP', '0') == '1'
PPA = os.environ.get('PPA', '1') == '1'
NB_MULT = float(os.environ.get('NB_MULT', 1.25))
NWIN = int(os.environ.get('NWIN', 4))                         # GW bands: NWIN below and above the Fermi level (scalar bands)
name = f'k{K}_e{int(ECUT_GW)}{"x" if EXTRAP else ""}_{"ppa" if PPA else "ff"}'
gs = f'gs_k{K}_e{int(ECUT_GW)}.gpw'


def log(*a):
    if world.rank == 0:
        print(time.strftime('%F %T'), *a, flush=True)


# ---- 1. ground state with many bands
if not os.path.exists(gs):
    z = json.load(open(os.path.join(HERE, 'expt_z.json')))
    at = qeio.structure(z['zSn'], z['zAs'])
    calc = GPAW(mode=PW(ECUT_GS), xc='PBE', kpts={'size': (K, K, K), 'gamma': True}, occupations=FermiDirac(0.01),
                convergence={'density': 1e-6}, txt=gs.replace('.gpw', '.txt'), **gpaw_parallel())
    at.calc = calc
    at.get_potential_energy()
    npw_gw = (calc.atoms.get_volume() * (2 * ECUT_GW / 27.211386) ** 1.5 / (6 * np.pi ** 2))   # plane waves at ECUT_GW (Bohr^3 / a.u.)
    npw_gw *= (1 / 0.529177) ** 3
    nb = int(NB_MULT * npw_gw)
    log(f'ground state done; full diagonalization with {nb} bands')
    calc.diagonalize_full_hamiltonian(nbands=nb, expert=True)
    calc.write(gs + '.tmp', mode='all')
    if world.rank == 0:
        os.replace(gs + '.tmp', gs)
    world.barrier()

calc = GPAW(gs, txt=None, parallel={'domain': 1})
nel = calc.get_number_of_electrons()
nocc = int(round(nel / 2))                                     # scalar-relativistic, spin-paired: occupied bands
bands = (nocc - NWIN, nocc + NWIN)
ibz = calc.get_ibz_k_points()
iG = int(np.argmin(np.linalg.norm(ibz, axis=1)))
log(f'nocc {nocc}, GW bands {bands}, Gamma = IBZ k {iG}, {len(ibz)} IBZ k-points, {calc.get_number_of_bands()} bands')

# ---- 2. G0W0 at Gamma (cached per q-point)
out = f'gw_{name}.json'
if os.environ.get('YAMBO_JSON'):
    # 2026-11-29: SOC verdict for the QE+Yambo corrections. Yambo's 8 Gamma corrections (its bands nocc-3..nocc+4, 1-based) are applied
    # to the same 8-band window of this GPAW ground state (same physical bands: 4 below and 4 above the gap), then the SOC step below.
    yj = json.load(open(os.environ['YAMBO_JSON']))
    eps = calc.get_eigenvalues(kpt=iG, spin=0)[bands[0]:bands[1]]
    res = dict(name='yambo:' + os.path.basename(os.environ['YAMBO_JSON']), K=K, source=yj['code'], bands=list(bands), nocc=nocc,
               eps_pbe=eps.tolist(), qp=(eps + np.array(yj['dqp'])).tolist(), yambo=yj)
    out = 'soc_' + os.path.basename(os.environ['YAMBO_JSON'])
elif not os.path.exists(out):
    from gpaw.response.g0w0 import G0W0
    kw = dict(bands=bands, kpts=[iG], ecut=ECUT_GW, ecut_extrapolation=EXTRAP, filename=f'g0w0_{name}',
              integrate_gamma='sphere')
    if PPA:
        kw['ppa'] = True
        kw['nblocksmax'] = True    # chi0/W split over ranks (stage B was OOM-killed on 16 GB without it)
    else:
        # full frequency: block distribution redistributes WgG->wGG through BLACS, which the stock GPAW build lacks
        # (stage C K6/150 crashed 2026-11-28); the ScaLAPACK build (~/opt/gpaw_sl, PYTHONPATH) can distribute (NBLOCKS=1 env)
        if os.environ.get('NBLOCKS') == '1':
            kw['nblocksmax'] = True
        kw['frequencies'] = {'type': 'nonlinear', 'domega0': 0.025, 'omega2': 10.0}
    gw = G0W0(gs, **kw)
    if os.environ.get('EXX_JSON'):
        # 2026-11-29: GPAW's EXX step iFFTs every band of the gpw file to real space for the whole BZ (13.8 GB at K6 with 711 bands),
        # so for K>=8 the exchange and vxc at Gamma come from exx_kconv.py (same routine, a small-band ground state; cutoff/band
        # count change d(exx-vxc) by <= 0.004 eV). Band window must match: exx_kconv stores nocc-4 .. nocc+3 = GW bands (20, 28).
        ej = json.load(open(os.environ['EXX_JSON']))[str(K)]
        assert bands == (nocc - 4, nocc + 4) and len(ej['exx']) == bands[1] - bands[0]

        class _ExxFromFile:
            def calculate(self, n1, n2, kpt_indices):
                Ha = 27.211386245988
                return (np.array(ej['vxc'])[None, None, n1 - bands[0]:n2 - bands[0]] / Ha,
                        np.array(ej['exx'])[None, None, n1 - bands[0]:n2 - bands[0]] / Ha)
        gw.exx_vxc_calculator = _ExxFromFile()
        log(f'exx/vxc at Gamma read from {os.environ["EXX_JSON"]} (K={K})')
    r = gw.calculate()
    qp = np.asarray(r['qp'])[0, 0]                             # (spin, k, band) -> bands at Gamma
    eks = np.asarray(r['eps'])[0, 0]
    res = dict(name=name, K=K, ECUT_GS=ECUT_GS, ECUT_GW=ECUT_GW, extrapolated=EXTRAP, ppa=PPA, bands=list(bands), nocc=nocc,
               eps_pbe=eks.tolist(), qp=qp.tolist(), Z=np.asarray(r['Z'])[0, 0].tolist(),
               sigma=np.asarray(r['sigma'])[0, 0].tolist(), vxc=np.asarray(r['vxc'])[0, 0].tolist())
    if world.rank == 0:
        json.dump(res, open(out, 'w'), indent=1)
    world.barrier()
if not os.environ.get('YAMBO_JSON'):
    res = json.load(open(out))

# ---- 3. SOC on top of the GW-corrected scalar bands at Gamma
from gpaw.spinorbit import soc_eigenstates                    # noqa: E402
e = np.array([[calc.get_eigenvalues(kpt=k, spin=0) for k in range(len(ibz))]])   # (1, nk, nb)
b0, b1 = bands
dqp = np.array(res['qp']) - np.array(res['eps_pbe'])
eG = e[0, iG].copy()
eG[b0:b1] += dqp
eG[:b0] += dqp[nocc - b0 - 1]                                  # valence below the window: VBM shift
eG[b1:] += dqp[nocc - b0]                                      # conduction above the window: CBM shift
e_gw = e.copy(); e_gw[0, iG] = eG
out_soc = {}
for lab, ee in (('pbe', e), ('gw', e_gw)):
    soc = soc_eigenstates(calc, n1=0, n2=nocc + 20, eigenvalues=ee[:, :, :nocc + 20])
    bz = calc.wfs.kd.ibz2bz_k[iG]
    E = soc.eigenvalues()[bz]
    w = 0
    for a, s in enumerate(calc.atoms.get_chemical_symbols()):
        if s == 'As':
            setup = calc.wfs.setups[a]
            idx, i0 = [], 0
            for l in setup.l_j:
                if l == 1:
                    idx += list(range(i0, i0 + 3))
                i0 += 2 * l + 1
            w = w + soc.pdos_weights(a, idx).sum(-1)[bz]
    w = np.asarray(w).reshape(len(E), -1).sum(-1) if np.ndim(w) > 1 else np.asarray(w)
    o = np.argsort(E); E, w = E[o], w[o]
    nv = 2 * nocc                                              # occupied SOC states
    vbm, cbm = E[nv - 1], E[nv]
    out_soc[lab] = dict(gap_Gamma_meV=1e3 * float(cbm - vbm), AsP_VB=float(w[nv - 1]), AsP_CB=float(w[nv]),
                        inverted=bool(w[nv] > w[nv - 1]), E_edge=E[nv - 6:nv + 6].tolist(), AsP_edge=w[nv - 6:nv + 6].tolist())
    log(f'{lab}+SOC Gamma gap {out_soc[lab]["gap_Gamma_meV"]:.1f} meV, As-p VB/CB {w[nv - 1]:.2f}/{w[nv]:.2f}',
        'INVERTED' if out_soc[lab]['inverted'] else 'normal')
res['soc'] = out_soc
if world.rank == 0:
    json.dump(res, open(out, 'w'), indent=1)
log('GW done', name)
