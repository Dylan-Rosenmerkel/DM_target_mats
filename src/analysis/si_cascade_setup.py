"""Shared construction of the Si bulk cascade (CascadeELF) exactly as in yield_si_band_physics.py, for the device-level model and
its tests: EPW phonons at T, Varshni E_g(T), band tables, exact-overlap (X) and full-W (XW) rate corrections, photon first pair
(QSplit vertical or OpticalSplit with the EPW lifetime width at T)."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

# DM first pair: 'split' (computed pair spectrum, central) or 'qsplit' (legacy model); table and reference DM mass (MeV)
DM_FIRST = os.environ.get('DMT_DM_FIRST', 'split')
import abinitio_switch as _AB                              # noqa: E402  ('*_qp' chains: the pair spectrum on QP bands)
DM_SPLIT_TABLE = dmt_expand(os.environ.get('DMT_DM_SPLIT', os.path.join(ROOT, 'data', 'si_ionization',
                                                                       f'dm_pair_split_N12{_AB.DM_SPLIT_SUFFIX}.npz')))
DM_MCHI = float(os.environ.get('DMT_DM_MCHI', '100'))
CASC_EXT = tuple(x for x in os.environ.get('DMT_CASC_EXT', '').split(',') if x)   # e.g. 'sqwf' or 'valext,core' (cascade_ext)
GAMMA_EH = {163: 0.0920 + 0.0679, 213: 0.1041 + 0.0761, 233: 0.1094 + 0.0797, 300: 0.1287 + 0.0932}   # EPW, ii_band_build


class Setup:
    def __init__(self, first='optical', optical_table='~/work/optical/Si_optical_transitions_N24.npz'):
        import yield_si_temperature as Y
        import yield_si_band_physics as P
        from yield_variants import si_inputs
        from yield_fit_v2 import load
        from dmtargets.material_response import MaterialResponse
        from dmtargets.ii_band import BandTables
        self.Y, self.P = Y, P
        import abinitio_switch as AB
        self.AB = AB
        self.bt = BandTables(dmt_expand(AB.BAND_TABLES))
        self.temps, self.tables = Y.epw_inputs()
        self.E, self.nv, self.recip, _, _, self.fC, self.lt = si_inputs()
        self.d = load('Si')
        if AB.QPBANDS:
            # G0W0 quasiparticle bands (dmtargets.qp_bands; doc sec. 8n): DOS g(x) -> g(m^-1(x)) / m'; EPW rates per state keep their
            # coupling, move to m(x) and divide by m' (final-state density at fixed energy); phonon energies unchanged. Optical
            # first-pair table and DM pair spectrum: their QP builds (abinitio_switch.OPTICAL_TABLE, DM_SPLIT_SUFFIX).
            from dmtargets.qp_bands import cascade_inputs
            self.d, self.tables = cascade_inputs(self.d, self.tables)
            if optical_table == '~/work/optical/Si_optical_transitions_N24.npz':
                optical_table = AB.OPTICAL_TABLE
        self.m = MaterialResponse.load(dmt_expand(AB.PKG))
        self.first, self.optical_table = first, dmt_expand(optical_table)
        self.variants = P.variants(P.umklapp_correction())
        self.data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))
        # gap model: 'varshni' (measured, legacy) or 'abinitio' (PBE + G0W0 + AHC, si_gap_abinitio.py); DMT_EG_NSIGMA shifts the
        # ab initio gap by n x its theory error (propagation into the bulk prediction). DMT_ELF_PKG overrides the loss package.
        self.eg_model = 'abinitio' if AB.ON else os.environ.get('DMT_EG_MODEL', 'varshni'); self.eg_nsig = float(os.environ.get('DMT_EG_NSIGMA', '0'))
        self.rho = 2.329
        if self.eg_model == 'abinitio':
            g = json.load(open(os.path.join(ROOT, 'data', 'si_ionization', 'si_gap_abinitio.json')))
            self.eg_ab = (np.array(g['T']), np.array(g['Eg']), np.array(g['sigma_Eg']))
            self.rho = 8 * 28.0855 * 1.66053907e-24 / (g['lattice']['mid'] * 1e-8) ** 3
        if os.environ.get('DMT_ELF_PKG'):
            self.m = MaterialResponse.load(dmt_expand(os.environ['DMT_ELF_PKG']))

    def eg(self, Tf):
        if self.eg_model == 'abinitio':
            T, E, s = self.eg_ab
            return float(np.interp(Tf, T, E) + self.eg_nsig * np.interp(Tf, T, s))
        return self.Y.eg_varshni(Tf)

    def build(self, T, variant='all_XW', seed=7, first=None, Eg_shift=0.0, **extra):
        from dmtargets.ionization import CascadeELF
        from dmtargets.first_pair import QSplit, OpticalSplit
        first = first or self.first
        Tf, tab = self.tables(T); Eg = self.eg(Tf) + Eg_shift
        kw = dict(self.variants[variant]); kw.update(extra)
        kw = {k: (v.format(T=int(round(Tf))) if isinstance(v, str) else v) for k, v in kw.items()}
        if 'band_variant' in kw and kw['band_variant'] not in self.bt.variants:
            kw['band_variant'] = kw['band_variant'].replace(str(int(round(Tf))), '163')
        if first == 'vertical':
            fp = QSplit(self.E, self.nv, Eg, mode='vertical', seed=11)
        elif first in ('light', 'heavy'):                              # dark-matter first pair (yield_si_temperature.py modes)
            fp = QSplit(self.E, self.nv, Eg, recip=self.recip, mode=first, seed=12 if first == 'light' else 13)
        else:
            fp = OpticalSplit(self.optical_table, Eg, seed=11, gamma=GAMMA_EH[min(GAMMA_EH, key=lambda t: abs(t - Tf))],
                              weight='flat' if first == 'optical_flat' else 'optical')
        d = self.d
        Cls, xk = CascadeELF, {}
        if CASC_EXT:                                    # completeness items M4 / M5 / M5b (dmtargets.cascade_ext); opt-in, default off
            from dmtargets.cascade_ext import CascadeExt as Cls
            xk = dict(ext=CASC_EXT, xray_json=os.path.join(ROOT, 'data', 'benchmarks', 'si_xray_chantler.json'), split_npz=DM_SPLIT_TABLE)
        mc = Cls(self.m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, 0.063, 7.65e8, d['V'], self.rho, seed=seed, effective_mass=True, **xk,
                        ii_factor=self.fC, loss_table=self.lt, discrete_phonons=True, T_K=Tf, first_pair=fp,
                        phonon_rates={k: tab[k] for k in (0, 1)}, band_tables=self.bt, **kw)
        if first in ('light', 'heavy') and DM_FIRST == 'split':
            # computed DM first pair (dmtargets.dm_first_pair.DMSplit): (Q, w) from the DM kernel with this chain's screened loss
            # function, e/h sharing from the momentum-resolved pair spectrum S(Q, w, f); reference m_chi DM_MCHI (the m_chi
            # dependence is a tested nuisance). DMT_DM_FIRST=qsplit restores the legacy model split above.
            from dmtargets.dm_first_pair import DMSplit
            ds = DMSplit(DM_MCHI, first, self.m, DM_SPLIT_TABLE, mc.Eg, seed=seed + (12 if first == 'light' else 13))
            ds.jdos = mc._split2
            mc.first_pair = ds
        return mc
