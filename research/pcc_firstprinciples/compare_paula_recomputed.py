"""Paula's H2 / H3 recomputed with our solver and inputs, on two doping profiles, next to our first-principles H4.

Profiles:
- old CCD: EAG SIMS, the profile Paula used. P read by eye off the slide image
  (+-0.1 um, +-20 % in N). Its oxygen falls from ~5e19 to the 1e18 floor at ~3.2 um: the end of the poly. So the silicon starts
  at ~3.2 um, which is Paula's ~3.3 um dead layer. Below ~5.6 um the curve bends toward the SIMS floor (~4e16), so the tail
  beyond 5.6 um is the e-fold of the last 0.8 um (points to 6.2 um are stored only to keep the smoothing edge away).
- current CCD: the back-side ToF-SIMS of our model (data/pcc/sims_back_P_digitized.json), silicon from 1.45 um.

Models (all with the same finite-volume solver, ohmic contact S = s_ohmic(135 K), 135 K):
- H2 / H3 'as Paula': Boltzmann statistics with partial donor ionization (45 meV, Altermatt-like), Slotboom / del Alamo gap
  narrowing, Arora majority mobility, constant C = 2.8e-31, Fossum SRH. This is our implementation from her talk, not her code.
- this work: H4 = Fermi-Dirac + computed Mott transition, our RPA gap narrowing, computed C(135 K, n), first-principles
  minority-hole mobility, Fossum SRH.
- ladder (current profile): H2/H3 -> Fermi-Dirac + Mott -> our gap narrowing -> our Auger -> our mobility (= this work).

Depth axis: from the outer back surface, each CCD's own. Writes figures/compare_paula_recomputed.png and
results/compare_paula_recomputed.json.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_paula as cp  # noqa: E402
import private_data  # noqa: E402
from compare_paula import cm, pc  # noqa: E402

EAG_P = private_data.load('eag2019_P', [])      # old-CCD phosphorus SIMS, outer depth (um) vs cm^-3; not public
EAG_SI0, EAG_END = 3.2, 5.6
T = 135.0


def eag_json():
    p = os.path.join(HERE, 'data', 'sims_back_P_eag2019_digitized.json')
    if not os.path.exists(p):
        a = np.array(private_data.need('eag2019_P')); z = np.arange(1.10, 6.20 + 1e-9, 0.01)   # past EAG_END: the 5-point smoothing pads the array end
        N = np.exp(np.interp(z, a[:, 0], np.log(a[:, 1])))
        os.makedirs(os.path.dirname(p), exist_ok=True)
        json.dump(dict(source="EAG SIMS of an older CCD (slide image), read by eye; log-interpolated",
                       note='P (cm^-3) vs depth from the outer back surface (um); silicon from ~3.2 um (oxygen edge)',
                       depth_um=z.round(4).tolist(), P_cm3=N.tolist()), open(p, 'w'), indent=0)
    return p


def lam_tail(path, z_end):
    d = json.load(open(path)); zs, Ns = np.array(d['depth_um']), np.array(d['P_cm3'])
    m = (zs > z_end - 0.8) & (zs <= z_end)
    return float(-1 / np.polyfit(zs[m], np.log(Ns[m]), 1)[0])


def auger_C():
    """The default Auger law at 135 K (auger/auger_default.py; AUGER_LAW=measured300 gives the earlier one)."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'auger'))
    import auger_default
    return auger_default.law()


def auger_C_measured300():
    import glob
    files = [f for f in glob.glob(os.path.join(pc.RES, 'auger_direct_*.json')) if '_w12_' not in f and '_ctn_' not in f]   # the C(T,n) map (tscan/) is separate
    orig = glob.glob
    pc.glob.glob = lambda pat: files if 'auger_direct_' in pat else orig(pat)
    direct, _ = pc.load_direct()
    pc.glob.glob = orig
    v300 = direct[(300.0, 1e18)]['C']
    pa135, pa300 = pc.pa_T(135.0), pc.pa_T(300.0)
    return lambda n: pc.C_EXP_300 * (2 * pc.c_dir_135(direct, np.asarray(n, float)) + pa135) / \
        (2 * v300 * pc.bk_dir_n(np.asarray(n, float)) + pa300)


def run(model, table, mob, C):
    pc.set_transport(mob, 'fossum')
    phi = cm.cce(model, ZG, S_cm_s=cm.s_ohmic(T), T=T, C_auger=C, table=table)
    pc.set_transport()
    return np.asarray(phi)


ZG = np.linspace(0, 8, 1601)


def main():
    pc.set_bgn(pc.BGN_DEFAULT)                       # our RPA gap narrowing for H4 (H2/H3 use Slotboom / del Alamo)
    Cfp = auger_C()
    profiles = {}
    p_eag = eag_json()
    profiles['old CCD (EAG 2019)'] = (EAG_SI0, cm.sims_doping_table(lam_tail(p_eag, EAG_END), d=EAG_SI0, z_grid=ZG,
                                                                     z_sims_end=EAG_END, path=p_eag))
    p_cur = os.path.join(pc.ROOT, 'data', 'pcc', 'sims_back_P_digitized.json')
    profiles['current CCD (ToF-SIMS)'] = (cm.D_STACK_UM, cp.cur_table(ZG))

    curves, out = {}, {}
    for pname, (d0, tab) in profiles.items():
        c = {'H2 as Paula (recomputed)': run('H2', tab, 'arora', 2.8e-31),
             'H3 as Paula (recomputed)': run('H3', tab, 'arora', 2.8e-31),
             'this work (H4, first principles)': run('H4', tab, 'fp', Cfp)}
        curves[pname] = (d0, c)
        out[pname] = {k: cp.cross(ZG + d0, v) for k, v in c.items()}
    # ladder on the current profile
    d0, tab = profiles['current CCD (ToF-SIMS)']
    ladder = [('H2: Boltzmann + partial ionization, Slotboom, Arora, C=2.8e-31', run('H2', tab, 'arora', 2.8e-31)),
              ('H3: same with del Alamo', run('H3', tab, 'arora', 2.8e-31)),
              ('H2 + Fermi-Dirac & Mott statistics', run('H2fd', tab, 'arora', 2.8e-31)),
              ('H3 + Fermi-Dirac & Mott statistics', run('H3fd', tab, 'arora', 2.8e-31)),
              ('+ our gap narrowing (RPA)', run('H4', tab, 'arora', 2.8e-31)),
              ('+ our Auger C(135 K, n)', run('H4', tab, 'arora', Cfp)),
              ('+ our minority-hole mobility (= this work)', run('H4', tab, 'fp', Cfp))]
    out['ladder_current'] = {k: cp.cross(ZG + d0, v) for k, v in ladder}
    out['fe55_outer_um'] = list(cp.FE55_OUTER_UM)
    out['paula_original'] = {k: cp.cross(np.array(v)[:, 0], np.array(v)[:, 1]) for k, v in cp.PAULA.items()}
    for g, v in out.items():
        print('==', g)
        if isinstance(v, dict):
            for k, x in v.items():
                print(f'   {k:62s}', ' / '.join(f'{y:.2f}' for y in x))
    json.dump(out, open(os.path.join(pc.RES, 'compare_paula_recomputed.json'), 'w'), indent=1)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    sty = {'H2 as Paula (recomputed)': dict(color='#cc79a7', lw=2),
           'H3 as Paula (recomputed)': dict(color='#e6a817', lw=2),
           'this work (H4, first principles)': dict(color='k', lw=2.4)}
    fig, ax = plt.subplots(1, 2, figsize=(13, 6.6), sharey=True)
    for a_, (pname, (d0, c)) in zip(ax, curves.items()):
        a_.axvspan(0, d0, color='0.92', zorder=0)
        a_.text(d0 / 2, 0.55, 'dead\n(oxide, poly)', ha='center', fontsize=9, color='0.4')
        for k, v in c.items():
            a_.plot(ZG + d0, v, label=k, **sty[k])
        a_.set_xlim(0, 10); a_.set_ylim(-0.02, 1.04); a_.grid(alpha=0.3)
        a_.set_xlabel('depth from the outer back surface (µm)')
    for k, col in (('H2 Slotboom BGN', '#cc79a7'), ('H3 del Alamo BGN', '#e6a817')):
        a = np.array(cp.PAULA[k]); ax[0].plot(a[:, 0], a[:, 1], ls=':', lw=1.8, color=col, label=f'{k[:2]} Paula\'s slide')
    ax[1].plot(cp.FE55_OUTER_UM, (0.1, 0.5, 0.9), 'ko', ms=7, mfc='w', mew=1.8, label='Fe-55 10/50/90 %, read from the spectrum')
    ax[0].set_ylabel('collection probability')
    ax[0].set_title('(a) old-CCD SIMS (EAG 2019, Paula\'s profile): silicon from 3.2 µm', fontsize=10.5)
    ax[1].set_title('(b) current-CCD SIMS (our model): silicon from 1.45 µm', fontsize=10.5)
    for a_ in ax:
        a_.legend(fontsize=8.5, loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=2, frameon=False)
    fig.text(0.5, 0.005, 'Same solver, ohmic contact and 135 K for every curve. "As Paula" = our implementation of her H2/H3 from '
             'her talk (not her code). EAG profile read off the slide by eye.', ha='center', fontsize=8.5, color='0.35')
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(pc.FIG, 'compare_paula_recomputed.png'), dpi=150)

    # profiles figure (small): the two P profiles in the silicon
    fig, a_ = plt.subplots(figsize=(6.5, 4.2))
    for pname, (d0, tab) in profiles.items():
        a_.semilogy(np.array(tab[0]) + d0, tab[1], lw=2, label=f'{pname}: silicon from {d0:.2f} µm')
        a_.axvline(d0, color='0.6', lw=0.8, ls='--')
    a_.set_xlim(0, 8); a_.set_ylim(1e16, 5e20); a_.grid(alpha=0.3, which='both')
    a_.set_xlabel('depth from the outer back surface (µm)'); a_.set_ylabel('phosphorus in the silicon (cm$^{-3}$)')
    a_.legend(fontsize=8.5)
    fig.tight_layout(); fig.savefig(os.path.join(pc.FIG, 'compare_paula_profiles.png'), dpi=150)


if __name__ == '__main__':
    main()
