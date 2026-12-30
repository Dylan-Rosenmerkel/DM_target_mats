"""Loader for digitized collaboration data that is not in the public repository.

The files live in research/pcc_firstprinciples/private/<name>.json, which is git-ignored:
  paula_curves   DAMIC-M CCE model and Fe-55 fit curves read off slides ({'PAULA': {...}, 'PAULA_FE55': {...}})
  eag2019_P      phosphorus SIMS of an older CCD, [[depth_um, P_cm3], ...]
  fe55_depths    10/50/90 % collection depths below the poly/Si interface [um]
Modules import without them; only the comparisons that need them fail or are skipped.
"""
import json
import os

DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'private')


def load(name, default=None):
    p = os.path.join(DIR, name + '.json')
    if os.path.exists(p):
        with open(p) as fh:
            return json.load(fh)
    return default


def need(name):
    d = load(name)
    if d is None:
        raise FileNotFoundError(f'{os.path.join(DIR, name + ".json")}: collaboration data, not in the public repository (see private_data.py)')
    return d
