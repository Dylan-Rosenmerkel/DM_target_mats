"""Si electron-injection benchmark (Nielsen & Fischetti 2026 comparison, action i): quantum yield = pairs created by ONE hot electron
of kinetic energy E (no first-pair split involved), our cascade variants vs Bauer & Ludeke 1994 (BEEM) and the Alig 1980 model
(data/benchmarks/si_yield_data.json: electron_injection_qy). Output: data/benchmarks/yield_si_beem.json
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from yield_variants import si_builders                    # noqa: E402

if __name__ == '__main__':
    q = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['electron_injection_qy']
    bl = np.array(q['BauerLudeke1994_BEEM']); al = np.array(q['Alig1980_model'])
    Es = np.round(np.arange(2.0, 7.01, 0.5), 2)
    B = si_builders()
    out = dict(E_eV=Es.tolist(), bauer_ludeke=np.interp(Es, bl[:, 0], bl[:, 1]).tolist(), alig=np.interp(Es, al[:, 0], al[:, 1]).tolist(),
               models={})
    for name in ('base', 'kc', 'kcC_vert_loss', 'kcC_vert_loss_T'):
        mc = B[name](7.65e8)
        qy = [float(mc.pairs(e, 4000, inject=0).mean()) for e in Es]
        rms = float(np.sqrt(np.mean((np.array(qy) - np.array(out['bauer_ludeke'])) ** 2)))
        out['models'][name] = dict(qy=qy, rms_vs_bauer_ludeke=rms)
        print(f'{name:16s} QY {[round(x, 2) for x in qy]}  rms vs Bauer-Ludeke {rms:.3f}', flush=True)
    print('Bauer-Ludeke   ', [round(x, 2) for x in out['bauer_ludeke']])
    print('Alig 1980      ', [round(x, 2) for x in out['alig']])
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_si_beem.json'), 'w'), indent=1)
