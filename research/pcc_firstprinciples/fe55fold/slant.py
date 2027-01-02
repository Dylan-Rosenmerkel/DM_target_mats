"""Depth at which back-side Fe-55 X-rays stop: the real spread of incidence angles (default) or one average angle (old).

X-rays from the back foil strip enter at angles from steep (under the strip) to grazing (far from it), mu = cos(angle) 0.06-1.
An X-ray entering at mu stops at depth z with pdf exp(-z/(L mu))/(L mu) (L = attenuation length, 29.0 um for Mn K-alpha,
37.6 um for K-beta). The mixture over mu is NOT one exponential: near the surface it is set by <1/mu> (~0.54), deep by large mu.
Using one average angle (<mu> = 0.655) overstates depths by ~15-20 % in the first 3 um.
Convention kept from the old code: functions take l = L x 0.655 (the old single-slant length), so a scale on l scales L.
  SLANT unset       -> 'mix:fit'  (angles from the source position fitted to this data set; results/image5_slant.json)
  SLANT=single or '' -> one average angle, mu = 0.655 (the old treatment)
  SLANT=mix:<case>  -> another case of results/image5_slant.json (nominal, xc3650_h3.5, ...)
  SLANT=mixfile:<json with mu, w>
"""
import os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
MU0 = 0.655
_v = os.environ.get('SLANT')
SLANT = 'mix:fit' if _v is None else ('single' if _v in ('', 'single') else _v)
MU = WMU = None
if SLANT.startswith('mixfile:'):
    _g = json.load(open(SLANT.split(':', 1)[1]))
elif SLANT.startswith('mix'):
    _g = json.load(open(os.path.join(HERE, 'results', 'image5_slant.json')))['cases'][SLANT.split(':', 1)[1] if ':' in SLANT else 'fit']
if SLANT != 'single':
    MU, WMU = np.array(_g['mu'], float), np.array(_g['w'], float); WMU = WMU / WMU.sum()


def depth_pdf(z, l):
    z = np.atleast_1d(np.asarray(z, float))
    if MU is None:
        return np.exp(-z / l) / l
    L = l / MU0 * MU[:, None]
    return (WMU[:, None] * np.exp(-z[None, :] / L) / L).sum(0)


def depth_cdf(z, l):
    z = np.atleast_1d(np.asarray(z, float))
    if MU is None:
        return 1 - np.exp(-z / l)
    L = l / MU0 * MU[:, None]
    return (WMU[:, None] * (1 - np.exp(-z[None, :] / L))).sum(0)


_ZG = np.r_[0, np.geomspace(1e-4, 400, 4000)]


def depth_of(P, l):
    """inverse of depth_cdf: depth where a fraction P of the X-rays has stopped"""
    if MU is None:
        return -l * np.log(1 - np.clip(P, 0, 0.999))
    return np.interp(np.clip(P, 0, 0.999), depth_cdf(_ZG, l), _ZG)


def label():
    return 'one average angle (cos 0.655)' if MU is None else f'angle spread ({SLANT})'
