"""Line-up of a RELAXED germanium film on Si(001), without and with atomic dipole layers, from the finished dipole001 stacks.

In the stacks germanium is squeezed onto silicon's lattice (5 %), which moves its valence bands; a thick film relaxes. Same route as for the III-V films: [Ev - Vsite] of the
unstrained crystal + Vsite in the middle of the layer - a_site * tr(eps) (site_deform.py) + spin-orbit + HSE shift, all against silicon.

    python ge_line_up.py --np 4          -> results/ge_line_up.json     (two bulk runs of ~1 min, cached)
"""
import argparse
import json
import os

import numpy as np

import film_offset as F
import strain_refs as S

R, W = F.R, F.W
RES = lambda n: os.path.join(R.HERE, '..', 'results', n + '.json')          # noqa: E731
SO = (0.29 - 0.044) / 3                                                     # Delta_so/3, Ge against Si
NA, NB = 9, 7


def volume_strain(d, a):
    """ln(V/V0) of germanium with plane spacing d on silicon's in-plane lattice."""
    return float(2 * np.log(S.C.A_SI / a) + np.log(4 * d / a))


def main(np_):
    a = R.a_eq('Ge'); site = json.load(open(RES('site_deform')))['Ge']['a_site']; h = json.load(open(RES('dft_hse_edges_sr'))); dh = h['Ge']['dEv'] - h['Si']['dEv']
    ref = F.ev_site('Ge', a, np_) - R.bulk('Si', F.M.ECUT, np_); out = json.load(open(RES('ge_line_up'))) if os.path.exists(RES('ge_line_up')) else {}      # stacks of earlier containers are gone, their results stay
    print('| layer | relaxed Ge, PBE | with volume shift | with spin-orbit and HSE (%+.3f) |\n|---|---|---|---|' % dh)
    for tag in json.load(open(RES('dipole001'))):
        wd = os.path.join(W, 'dipole001', tag)
        if not tag.startswith('Ge') or not os.path.exists(os.path.join(wd, 'relax.cube')):
            continue
        v = R.sites(wd, 'relax')[0].reshape(-1, S.per_plane(tag)).mean(1); z, _ = S.spacings(wd)
        e = ref + R.middle(v, NA + 2, NB) - R.middle(v, 0, NA); t = volume_strain(S.middle(z, NA + 2, NB), a); c = e - site * t
        out[tag] = dict(pbe=e, tr=t, corrected=c, full=c + SO + dh); print('| %s | %+.3f | %+.3f | %+.3f |' % (tag, e, c, c + SO + dh))
    json.dump(out, open(RES('ge_line_up'), 'w'), indent=1)


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--np', type=int, default=4); main(p.parse_args().np)
