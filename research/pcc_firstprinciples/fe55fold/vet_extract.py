"""Per-event cache of the Image_5 CICERO clusters with the SAME frame/occupancy/satellite selection as the fold
(pcc_forward_fit.load_root, imported read-only), so the measured spectrum can be split by run, module, amplifier, position and
width window (vet_split.py).  Needs the ROOT python (~/miniforge3/envs/damic/bin/python).
    -> ~/work/dmt_fppcc/vet_split/events.npz"""
import os, sys, glob
import numpy as np
os.environ.setdefault('SAT_PX', '6'); os.environ.setdefault('OCC_MAX', '0.3')
sys.argv = ['pcc_forward_fit.py', 'cicero', '0.15']
sys.path.insert(0, os.path.expandvars('$FE55_SURVEY_DIR'))
import pcc_forward_fit as P  # noqa: E402
G = P.load_root(glob.glob(os.path.expandvars('$FE55_CLUSTER_DIR/*/root/panaSKImg_clustersRec_avg_Image_5_*_ext*.root')))
cols = {k: [] for k in ('E', 's', 'ecc', 'npix', 'X', 'Y', 'key')}
keys = sorted(G)
for i, key in enumerate(keys):
    for c in G[key]:
        for k in ('E', 's', 'ecc', 'npix', 'X', 'Y'):
            cols[k].append(c[k])
        cols['key'].append(np.full(len(c['E']), i, np.int32))
out = {k: np.concatenate(v) for k, v in cols.items()}
np.savez_compressed(os.path.expanduser('~/work/dmt_fppcc/vet_split/events.npz'), keys=np.array(['|'.join(map(str, k)) for k in keys]), **out)
print('keys', len(keys), 'events', len(out['E']), 'EXTRACT_DONE')
