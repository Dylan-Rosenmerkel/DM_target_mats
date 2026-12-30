"""Per-cluster energy and lateral width of every non-front Fe-55 cluster (CICERO Image_5, 135 K), same frames/selection as the
spectrum fold (peer's pcc_forward_fit.load_root, imported read-only: OCC_MAX 0.3, satellite veto 6 px, first frame dropped).
Width offset ds = s - s_back(CCD), s_back = median width of the CCD's back K-alpha clusters. NO width cut on the back side
(the fold's [-0.15, +0.30] window would bias the width). Run with the ROOT python. -> results/back_widths.npz"""
import glob, importlib.util, os, sys
import numpy as np
os.environ.setdefault('OCC_MAX', '0.3'); os.environ.setdefault('SAT_PX', '6')
HERE = os.path.dirname(os.path.abspath(__file__))
PEER = os.path.expandvars('$FE55_SURVEY_DIR/pcc_forward_fit.py')
sys.argv = [PEER, 'cicero', '0.15']
spec = importlib.util.spec_from_file_location('pff', PEER); pff = importlib.util.module_from_spec(spec); spec.loader.exec_module(pff)
G = pff.load_root(glob.glob(os.path.expandvars('$FE55_CLUSTER_DIR/*/root/panaSKImg_clustersRec_avg_Image_5_*_ext*.root')))
out = {k: [] for k in ('E', 's', 'ds', 'ccd')}
for i, (key, parts) in enumerate(G.items()):
    E = np.concatenate([p['E'] for p in parts]); s = np.concatenate([p['s'] for p in parts])
    ecc = np.concatenate([p['ecc'] for p in parts]); npx = np.concatenate([p['npix'] for p in parts])
    keep = ~((ecc > 0.9) & (npx >= 8)) & (E > 0.15) & np.isfinite(s) & (s > 0)
    E, s = E[keep], s[keep]
    ka = (E > 5.7) & (E < 6.1)
    if (ka & (s > 0.8)).sum() < 30 or (ka & (s < 0.6)).sum() < 30:
        continue
    sb = np.median(s[ka & (s > 0.8) & (s < 2.6)])
    m = s >= 0.6
    out['E'].append(E[m]); out['s'].append(s[m]); out['ds'].append(s[m] - sb); out['ccd'].append(np.full(m.sum(), i))
np.savez(os.path.join(HERE, 'results', 'back_widths.npz'), **{k: np.concatenate(v) for k, v in out.items()})
print('clusters', sum(len(v) for v in out['E']), 'CCD-runs', len(out['E']))
