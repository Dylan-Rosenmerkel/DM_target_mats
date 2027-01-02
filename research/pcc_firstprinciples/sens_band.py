"""Theory uncertainty band on the 10/50/90 % collection depths, from the one-at-a-time budget (sens_budget.py default).
Each calculated input gets a 1-sigma range (below); the up/down shifts are combined in quadrature, separately for up and down.
Model alternatives (source 'M': other tail models, Arora mobility, ...) are NOT in the band: they are listed as alternatives.
    python sens_band.py  -> results/sens_band.json
1-sigma ranges (why):
  N_c x 0.9 / 1.1            calculated conduction-band density of states, +-10 %
  E_d +-5 meV                 donor level
  Auger C x 0.7 / x 1.4       static screening of the three-body factor (+-30-40 %); the calculated C itself is +-2 % (three seeds,
                              tscan/ctn_fit.py, Dec 18); x1.4 from the x2 row (log-linear)
  mobility x 0.77 / x 1.3     our 300 K first-principles mobility is 20-35 % above measured
  gap narrowing slope x0.9/1.1 and offset +-5 meV
  conduction-band shape: DFT valley DOS instead of parabolic valleys (one-sided, full shift; bgn/bgn_nonpar.py)
  anneal temperature of the diffusion tail 1000 C (default 1050 C; 950-1050 fit our SIMS, EAG benchmark prefers 1050)
  SIMS smoothing 0 / 0.12 um, poly/Si interface 1.35 / 1.55 um, tail e-fold rows (if present), contact S
"""
import os, json, re
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PAIRS = [('N_c', r'N_c x 0.9', r'N_c x 1.1', 1.0), ('E_d', r'E_d -0.005', r'E_d \+0.005', 1.0),
         ('Auger C', r'Auger C x 0.7', r'Auger C x 2$', np.log(1.4) / np.log(2)), ('mobility', r'mobility x 0.77', r'mobility x 1.3', 1.0),
         ('BGN slope', r'gap narrowing x 0.9', r'gap narrowing x 1.1', 1.0), ('BGN offset', r'gap narrowing -5 meV', r'gap narrowing \+5 meV', 1.0),
         ('SIMS smoothing', r'SIMS smoothing 0 um', r'SIMS smoothing 0.12', 1.0), ('interface depth', r'interface at 1.35', r'interface at 1.55', 1.0),
         ('Mott density', r'Mott density x 0.8', r'Mott density x 1.25', 1.0), ('contact S', r'S = 1.1e\+06', r'S = 1e\+04', 1.0),
         ('anneal T', r'diffusion at 1000 C', r'(?!x)x', 1.0),
         ('BGN band shape', r'gap narrowing non-parabolic band', r'(?!x)x', 1.0)]   # one-sided: computed band vs parabolic (Dec 18)   # 1 sigma = 50 C (950-1050 C all fit our SIMS)


def main(path=os.path.join(HERE, 'results', 'sens_budget_default.json')):
    d = json.load(open(path)); rows = d['rows']
    base = np.array(rows[0]['crossings_outer'])
    find = lambda pat: next((np.nan_to_num(np.array(r['shift'], float)) for r in rows if re.search(pat, r['name'])), None)
    up = np.zeros(3); dn = np.zeros(3); terms = {}
    for nm, a, b, sc in PAIRS:
        sa, sb = find(a), find(b)
        if sa is None and sb is None:
            continue
        if nm == 'Auger C':
            sb = sb * sc
        sh = [s for s in (sa, sb) if s is not None]
        u = np.max([np.maximum(s, 0) for s in sh], 0); l = np.max([np.maximum(-s, 0) for s in sh], 0)
        up += u ** 2; dn += l ** 2; terms[nm] = dict(up=u.tolist(), down=l.tolist())
    tails = [np.array(r['shift']) for r in rows if r['name'].startswith('tail e-fold')]
    if tails:
        u = np.max([np.maximum(s, 0) for s in tails], 0); l = np.max([np.maximum(-s, 0) for s in tails], 0)
        up += u ** 2; dn += l ** 2; terms['tail e-fold'] = dict(up=u.tolist(), down=l.tolist())
    up, dn = np.sqrt(up), np.sqrt(dn)
    alts = {r['name']: r['shift'] for r in rows if r['source'] == 'M'}
    out = dict(note=__doc__, depths_outer_um=base.tolist(), band_up_um=up.tolist(), band_down_um=dn.tolist(), terms=terms, alternatives=alts)
    json.dump(out, open(os.path.join(HERE, 'results', 'sens_band.json'), 'w'), indent=1)
    print('depths (outer axis) 10/50/90 %:', np.round(base, 2), ' +', np.round(up, 2), ' -', np.round(dn, 2))
    for k, v in sorted(terms.items(), key=lambda kv: -max(kv[1]['up'][1], kv[1]['down'][1])):
        print(f'  {k:16s} +{np.round(v["up"], 3)}  -{np.round(v["down"], 3)}')


if __name__ == '__main__':
    main()
