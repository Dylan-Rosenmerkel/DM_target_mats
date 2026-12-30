"""Our first-principles back-contact collection curve against the DAMIC-M CCE models on Paula's slides.

Paula's curves were read by eye off the slide images "Systematics: Partial Charge Collection - CCE models" (Paper = DAMIC
arXiv:2110.13133, H0-H3) and "... Fe55 data" (Fe-55 fits labelled 16.5 / 17.5 / 19.0), so they carry about +-0.1 um and +-0.02
reading error. Her depth axis is "depth from backside"; her curves start at 3.2 um. Ours is depth from the outer back surface,
with the silicon starting at 1.45 um (cce_models.D_STACK_UM). Both axes start at the outer surface, but Paula assumes a ~3.3 um
dead (oxide) layer; her curves start at 3.2 um. Our curve and our Fe-55 points are therefore re-normalized to her convention:
shifted by P_SI0 - D_STACK_UM = +1.75 um, so that the start of the silicon sits where her curves start.

Writes figures/compare_paula.png and results/compare_paula.json.
"""
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, 'auger'), HERE]
import private_data  # noqa: E402
import predict_cce as pc  # noqa: E402
from predict_cce import cm  # noqa: E402

# Fe-55 10/50/90 % depths (outer-surface convention, silicon from cm.D_STACK_UM). Read from fe55fold/results/measured_points.json
# (written by fig_measured_cce.py) or private/fe55_depths.json; neither is in the public repository. Without them, or with
# PAULA_FE55PTS=model, the earlier model-derived points cm.FE55_OUTER_UM are used.
_MP = os.path.join(HERE, 'fe55fold', 'results', 'measured_points.json')
_PTS = json.load(open(_MP))['depths_um'] if os.path.exists(_MP) else private_data.load('fe55_depths')
FE55_OUTER_UM = (tuple(cm.FE55_OUTER_UM) if _PTS is None or os.environ.get('PAULA_FE55PTS') == 'model'
                 else tuple(cm.D_STACK_UM + v for v in _PTS))


def cur_table(z_grid):
    """Current-CCD doping (z, N - N_BULK): the default since Dec 16 (our SIMS + old-CCD EAG tail shape,
    tail/default_profile.py); PAULA_TAIL=exp gives the earlier exponential tail."""
    if os.environ.get('PAULA_TAIL') == 'exp':
        dat = json.load(open(os.path.join(pc.ROOT, 'data', 'pcc', 'sims_back_P_digitized.json')))
        zs, Ns = np.array(dat['depth_um']), np.array(dat['P_cm3'])
        m = (zs > cm.SIMS_END_UM - 0.8) & (zs <= cm.SIMS_END_UM)
        return cm.sims_doping_table(float(-1 / np.polyfit(zs[m], np.log(Ns[m]), 1)[0]), z_grid=z_grid)
    sys.path.insert(0, os.path.join(HERE, 'tail'))
    import default_profile
    return default_profile.default_table(z_grid=z_grid)

# ---- Paula's curves (depth um, collection), digitized by eye ----
_CURVES = private_data.load('paula_curves', {'PAULA': {}, 'PAULA_FE55': {}})
PAULA, PAULA_FE55 = _CURVES['PAULA'], _CURVES['PAULA_FE55']
P_SI0 = 3.2      # where her curves start (end of her assumed ~3.3 um dead layer)


def ours():
    """Default no-fit curve: dynamic screening, SIMS-fit tail, RPA gap narrowing, calc donors, fp mobility, Fossum SRH."""
    files = [f for f in glob.glob(os.path.join(pc.RES, 'auger_direct_*.json')) if '_w12_' not in f]
    orig = glob.glob
    pc.glob.glob = lambda pat: files if 'auger_direct_' in pat else orig(pat)
    direct, _ = pc.load_direct()
    pc.glob.glob = orig
    v300 = direct[(300.0, 1e18)]['C']
    pa135, pa300 = pc.pa_T(135.0), pc.pa_T(300.0)

    if os.environ.get('AUGER_LAW', 'calc_3body') == 'measured300':
        def C(n):
            n = np.asarray(n, float)
            return pc.C_EXP_300 * (2 * pc.c_dir_135(direct, n) + pa135) / (2 * v300 * pc.bk_dir_n(n) + pa300)
    else:
        import auger_default                         # auger/ is on sys.path (predict_cce)
        C = auger_default.law()

    z = np.linspace(0, 8, 1601)
    dat = json.load(open(os.path.join(pc.ROOT, 'data', 'pcc', 'sims_back_P_digitized.json')))
    zs, Ns = np.array(dat['depth_um']), np.array(dat['P_cm3'])
    m = (zs > cm.SIMS_END_UM - 0.8) & (zs <= cm.SIMS_END_UM)
    lam2 = float(-1 / np.polyfit(zs[m], np.log(Ns[m]), 1)[0])
    pc.set_bgn(pc.BGN_DEFAULT); pc.set_transport('fp', 'fossum')
    phi = cm.cce('H4', z, S_cm_s=cm.s_ohmic(135.0), T=135.0, C_auger=C, table=cur_table(z))
    pc.set_transport()
    return z + cm.D_STACK_UM, np.asarray(phi)


def cross(x, y, lv=(0.1, 0.5, 0.9)):
    return [float(np.interp(v, np.maximum.accumulate(y), x)) for v in lv]


def main():
    private_data.need('paula_curves')
    zo, phi = ours()
    sh = P_SI0 - cm.D_STACK_UM
    zn, fe = zo + sh, np.array(FE55_OUTER_UM) + sh
    c_ours = cross(zn, phi)
    print('ours 10/50/90 (Paula convention):', ['%.2f' % v for v in c_ours], ' Fe-55 points:', ['%.2f' % v for v in fe])
    out = {'shift_um': sh, 'ours_paula_convention_um': c_ours, 'ours_outer_um': cross(zo, phi),
           'fe55_paula_convention_um': fe.tolist(), 'fe55_outer_um': list(FE55_OUTER_UM)}
    for k, pts in {**PAULA, **{'Fe-55 fit ' + k: v for k, v in PAULA_FE55.items()}}.items():
        a = np.array(pts); out[k] = cross(a[:, 0], a[:, 1])
        print(f'{k:26s}', ['%.2f' % v for v in out[k]])
    json.dump(out, open(os.path.join(pc.RES, 'compare_paula.json'), 'w'), indent=1)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    col = {'Paper (DAMIC 2110.13133)': '#1f77b4', 'H0 diffusion only': '#2ca02c', 'H1 ideal field': '#d2691e',
           'H2 Slotboom BGN': '#cc79a7', 'H3 del Alamo BGN': '#e6a817'}
    fcol = {'16.5': '#1f77b4', '17.5': '#ff7f0e', '19.0': '#2ca02c'}
    us = dict(color='k', lw=2.4)
    fig, ax = plt.subplots(1, 2, figsize=(13, 6.6), sharey=True)
    for k, pts in PAULA.items():
        a = np.array(pts); ax[0].plot(a[:, 0], a[:, 1], color=col[k], lw=1.5, label=k)
    for k, pts in PAULA_FE55.items():
        a = np.array(pts); ax[1].plot(a[:, 0], a[:, 1], color=fcol[k], lw=1.5, label=f'Paula Fe-55 fit {k}')
    for a_ in ax:
        a_.axvspan(0, P_SI0, color='0.92', zorder=0)
        a_.plot(zn, phi, label='this work: first principles, no fit', **us)
        a_.plot(fe, (0.1, 0.5, 0.9), 'ko', ms=7, mfc='w', mew=1.8, label='Fe-55 10/50/90 %, read from the spectrum')
        a_.set_xlim(0, 10); a_.set_ylim(-0.02, 1.04); a_.grid(alpha=0.3)
        a_.set_xlabel('depth from the back surface (µm)')
    ax[0].set_ylabel('collection probability')
    ax[0].set_title('(a) DAMIC-M CCE models (Paula) vs this work', fontsize=11)
    ax[1].set_title('(b) Paula\'s Fe-55 fits vs this work', fontsize=11)
    for a_ in ax:
        a_.legend(fontsize=8.5, loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=2, frameon=False)
    ax[0].text(P_SI0 / 2, 0.55, 'dead layer\n(Paula: ~3.3 µm)', ha='center', fontsize=9, color='0.4')
    fig.text(0.5, 0.005, "Depth from the outer back surface in Paula's convention (~3.3 µm dead layer). Our curve and Fe-55 points "
             f"shifted by +{sh:.2f} µm (our stack is 1.45 µm). Paula's curves read off her slides by eye (±0.1 µm).",
             ha='center', fontsize=8.5, color='0.35')
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    os.makedirs(pc.FIG, exist_ok=True)
    fig.savefig(os.path.join(pc.FIG, 'compare_paula.png'), dpi=150)


if __name__ == '__main__':
    main()
