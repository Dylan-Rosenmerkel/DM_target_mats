"""Best-estimate 210Pb/210Bi backside-PCC background table, assembled from the stored MC and limit-scan outputs (replaces the
hand-built data/pcc/best_estimate_2026-11-27.json).

Feeds: 1-5 e- counts per kg-yr (sum of bins k = 1..5) from pcc_track_mc.py (210Pb, Joy tracks) and pcc_bi210_mc.py (210Bi, measured
first-forbidden shape), DAMIC-SNOLAB activity. Limits: median (and min/max) over mass of sigma_UL(with PCC) / sigma_UL(without), from
pcc_track_scans.py, for the pattern (1 kg-yr projection) and n_e = 1-20 analyses, default counting and migration + measured acceptance.

TEMPLATE_NUISANCE (default 'fixed') selects which scans to read (CCDarkSens patch 0008; 'shared' = the scans before 2026-11-30).
    python src/analysis/pcc_best_estimate.py      -> data/pcc/best_estimate_<date>_tn<mode>.json + a printed table
"""
import datetime
import json
import os

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
P = os.path.join(R, 'data', 'pcc')
TN = os.environ.get('TEMPLATE_NUISANCE', 'fixed')
TNS = '' if TN == 'shared' else f'_tn{TN}'
# (location, dead stack um or None for 'in the Si', profile set, profile key)
PROFILES = [('h4', 'H4_135K'), ('pdiff', 'fair_tsai_950C_228min'), ('pdiff', 'fair_tsai_1050C_43min'), ('pdiff', 'fair_1100C_229min')]
LOCS = [('outer', 1.5), ('outer', 3.3), ('si', None)]


def feeds(loc, dead, pset, prof):
    tag = f'_{pset}' if loc == 'si' else f'_outer_{pset}_dead{dead:g}'
    fp, fb = os.path.join(P, f'pcc_track_mc_joy{tag}.json'), os.path.join(P, f'pcc_bi210_mc{tag}.json')
    if not (os.path.exists(fp) and os.path.exists(fb)):
        return None
    pb = json.load(open(fp))['tracks'][prof]; bi = json.load(open(fb))['bi210'][prof]
    return float(sum(pb[1:6])), float(sum(bi[1:6]))


def ratios(loc, dead, pset, prefix):
    sfx = '_joy' + ('' if loc == 'si' else '_outer') + f'_{pset}' + ('' if loc == 'si' else f'_dead{dead:g}')
    if prefix != 'pb210':
        sfx = f'_{prefix}' + sfx
    f = os.path.join(P, f'pcc_track_ratios{sfx}{TNS}.json')
    return json.load(open(f)) if os.path.exists(f) else None


rows = []
for loc, dead in LOCS:
    for pset, prof in PROFILES:
        fd = feeds(loc, dead, pset, prof)
        if fd is None:
            continue
        row = dict(loc=loc if loc == 'si' else f'outer_dead{dead:g}', profile=prof, pb_1to5=fd[0], bi_1to5=fd[1],
                   pbbi_1to5=fd[0] + fd[1], template_nuisance=TN)
        for prefix, short in (('pb210', 'pb_only'), ('pbbi', 'pbbi')):
            rt = ratios(loc, dead, pset, prefix)
            if rt is None:
                continue
            for med in ('light', 'heavy'):
                for an in ('pattern', 'ne20'):
                    for mode in ('default', 'today'):
                        r = rt.get(f'{med}_{an}_{prof}_{mode}')
                        if r:
                            key = f'{short}_{med}_{an}' + ('' if mode == 'default' else '_mig')
                            row[key] = r['median']
                            row[key + '_min'] = r.get('min')
        rows.append(row)

out = dict(doc=__doc__.split('\n\n')[0] + f' template_nuisance={TN}. Generated {datetime.date.today()} by src/analysis/pcc_best_estimate.py.',
           rows=rows)
fn = os.path.join(P, f'best_estimate_{datetime.date.today()}_tn{TN}.json')
json.dump(out, open(fn, 'w'), indent=1)
print(f'{"source":16s} {"profile":24s} {"Pb 1-5":>7s} {"Bi 1-5":>7s} | pattern Pb+Bi light/heavy | ne20 Pb+Bi light/heavy | '
      f'pattern Pb+Bi, migration light/heavy')
for r in rows:
    g = lambda k: f'{r[k]:6.1f}' if k in r else '    --'
    print(f'{r["loc"]:16s} {r["profile"]:24s} {r["pb_1to5"]:7.0f} {r["bi_1to5"]:7.0f} | x{g("pbbi_light_pattern")} / x{g("pbbi_heavy_pattern")}  '
          f'| x{g("pbbi_light_ne20")} / x{g("pbbi_heavy_ne20")} | x{g("pbbi_light_pattern_mig")} / x{g("pbbi_heavy_pattern_mig")}')
print('->', os.path.relpath(fn, R))
