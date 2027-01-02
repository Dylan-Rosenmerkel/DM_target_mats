"""ONE Si ionization model, three uses (plan doc sec. 17; docs/theory/dm_bulk_physics_2026-12-17.md).

    CORE (identical in all three; configured ONLY by the environment so error propagation = rerunning with shifted switches):
      DMT_ABINITIO=1   ab initio gap E_g(T), PBE loss package, band tables, exact-overlap rates, EPW phonons (abinitio_switch)
      DMT_EXC=...      created-pair e-h interaction (BSE ratio) package/tables          [nuisance: k mesh, large-q mode]
      DMT_EG_NSIGMA    gap chain +-1 sigma                                               [nuisance]
      material doping physics: dmtargets.doping (free carriers, BGN, Burstein-Moss)    [nuisance: wcap, masses, BGN scale]
    A. device_photon : photons in a real detector (Lewis SiPM, or future devices). Adds ONLY the device layer: optics, oxide
       barriers / escape, surface doping profile N_s(z) (measured device inputs allowed here, nowhere else). Purpose: show the
       core reproduces measured data once the device is modelled. Runs src/analysis/yield_si_device.py (long; queue).
    B. bulk_photon   : photon absorbed in the bulk (no surface): regular photons AND dark-photon absorption (q = m v ~ 0, the
       same vertical first pair). Optional uniform neutral doping.
    C. bulk_dm       : DM-electron scattering in the bulk via a heavy or light dark-photon-type mediator (DM spin irrelevant at
       leading order): first pair from the DM kinematics (dmtargets.dm_first_pair.DMSplit, per m_chi, halo). Depleted bulk
       (any donor density, e.g. the 1e11 CCD bulk) = intrinsic; optional neutral doping for undepleted layers.
B and C return p_n(E) (n >= 0 pairs created, normalised) per deposited energy E; A returns the device observables.
Errors: every nuisance in the registry (dm_bulk_physics doc sec. 5) shifts the CORE for all three cases at once, so A's
validation and B/C's predictions carry correlated errors; pn_error_budget.py assembles them.
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

_SETUPS = {}
from si_cascade_setup import DM_SPLIT_TABLE as SPLIT_TABLE  # noqa: E402  (one source: DMT_DM_SPLIT, default N12)


def core_state():
    """The core configuration in force (recorded with every result)."""
    import abinitio_switch as AB
    return dict(abinitio=AB.ON, exc=AB.EXC or None, eg_nsigma=AB.NS, package=AB.PKG, band_tables=AB.BAND_TABLES,
                ii_exchange=os.environ.get('DMT_IIEXCH', '1') not in ('0', ''), ii_exchange_taper=os.environ.get('DMT_IIEXCH_TAPER', '17,25'))


def _setup(first):
    from si_cascade_setup import Setup
    if first not in _SETUPS:
        _SETUPS[first] = Setup(first=first)
    return _SETUPS[first]


def _apply_doping(mc, doping, T):
    """Uniform NEUTRAL doping {'N': cm^-3, 'kind': 'n'|'p', optional wcap, bgn_scale}: free-carrier loss, ionization screening,
    BGN + Burstein-Moss (gap shift returned). Depleted silicon: pass doping=None (intrinsic, whatever the donor density)."""
    import doping_yield as DY
    DY.T = T
    if 'I' not in DY.CTX:
        DY.CTX['I'] = DY.inputs()
    I = DY.CTX['I']
    I['mass_hot'] = {k: (lambda E, k=k: float(np.interp(E, mc._grid, mc.mass[k]))) for k in (0, 1)}
    ph = DY.physics(doping['N'], doping['kind'], I, wcap=doping.get('wcap', 1.0), bgn_scale=doping.get('bgn_scale', 1.0))
    return ph


def _pn(mc, E_list, events, nmax=20):
    out = []
    for E in E_list:
        n = np.asarray(mc.pairs(float(E), events))
        out.append(np.bincount(n, minlength=nmax + 1)[:nmax + 1] / len(n))
    return np.array(out)


def _build(first, T, variant, seed, doping):
    S = _setup(first if first in ('optical', 'vertical', 'heavy', 'light') else 'heavy')
    if doping is None:
        return S.build(T, variant=variant, first=first if first != 'dm' else 'heavy', seed=seed), None
    ph = _apply_doping(S.build(T, variant=variant, first='heavy', seed=seed), doping, T)
    shift = -ph['bgn'] + ph['bm'] if ph.get('Pfc_E') else 0.0
    mc = S.build(T, variant=variant, first=first if first != 'dm' else 'heavy', seed=seed, Eg_shift=shift)
    if ph.get('Pfc_E'):
        import doping_yield as DY
        g = mc._grid
        for k in (0, 1):
            hw = mc._hw_walk[k] if k in mc._hw_walk else np.full(len(g), mc.hw)
            mc._rate_em[k] = mc._rate_em[k] + np.interp(g, ph['Pfc_E'], ph['Pfc'][k]) / np.maximum(hw, 1e-3)
            mc._rate_ee[k] = mc._rate_ee[k] * DY.screening_factor(ph['fc_bands'], S.bt, mc.band_variant, k, DY.CTX['I'], g)
    return mc, ph


def bulk_photon(E_list, T, events=4000, doping=None, variant='all_XW', seed=7):
    """Case B: p_n(E) for a photon (or an absorbed dark photon, energy = its mass) in the bulk at T (K)."""
    mc, ph = _build('optical', T, variant, seed, doping)
    return dict(case='bulk_photon', T=T, E=list(E_list), p=_pn(mc, E_list, events), core=core_state(), doping=doping,
                doping_physics={k: v for k, v in (ph or {}).items() if k in ('bgn', 'bm', 'plasmon', 'ks', 'ionized', 'mu_c', 'mu_v')})


def bulk_dm(E_list, T, mediator, mchi_MeV, events=4000, doping=None, variant='all_XW', seed=7, halo=None):
    """Case C: p_n(E) for a DM-electron scattering deposit E in the bulk (heavy | light mediator, DM mass in MeV)."""
    from dmtargets.dm_first_pair import DMSplit
    mc, ph = _build('dm', T, variant, seed, doping)
    ds = DMSplit(mchi_MeV, mediator, _setup('heavy').m, SPLIT_TABLE, mc.Eg, seed=seed + 1, halo=halo)
    ds.jdos = mc._split2
    mc.first_pair = ds
    p = _pn(mc, E_list, events)
    open_ = [ds.weights(E + 0.0)[0] is not None for E in E_list]
    return dict(case='bulk_dm', T=T, mediator=mediator, mchi_MeV=mchi_MeV, E=list(E_list), p=p, kinematically_open=open_,
                split_fallback=ds.n_fallback / max(ds.n_total, 1), split_table=SPLIT_TABLE, core=core_state(), doping=doping)


def device_photon_command(tag, ns='1e19', photons=50000, jobs=8, shared_doping=True, T=163):
    """Case A: the queue command for the device model on the SAME core (long). shared_doping: free-carrier tables and BGN from
    dmtargets.doping (build_fcl_abinitio.py) instead of the legacy T=0 / Slotboom pieces."""
    env = f'DEV_TAG={tag} DEV_NS={ns}'
    if shared_doping:
        env += f' DEV_FCL=~/work/device/fcl_abinitio_p_{int(T)}K_w1.pkl DEV_BGN=abinitio'
    return f'{env} OMP_NUM_THREADS=1 python src/analysis/yield_si_device.py --photons {photons} --jobs {jobs}'
