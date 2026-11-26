"""Helpers for CCDarkSens pattern-efficiency tables (CSV: '# comment', 'pattern,ne,Efficiency', rows code,n_e,eff).

CCDarkSens convention for the n_e = 1-20 analysis (observable_bins n_e, roi 1-20): eps(n_e) = sum over accepted labels L (codes 1..20)
of Eff(L, n_e). The shipped table Efficiencies_patterns_Nsims1000000_DCTrue_alpha1_ne20.csv carries (1, n_e) = 1.0 for n_e = 6-20, i.e.
FULL acceptance there ("count every cluster"): the single-pixel efficiency MC is only used for n_e <= 5. A table regenerated with the
efficiency MC instead has the physical single-pixel values (~0.07-0.2) at n_e >= 6, which silently changes the analysis. Use
apply_ne20_convention() on any regenerated n_e <= 20 table (signal or a background template's own table) to keep the convention.
"""
from __future__ import annotations


def load(path):
    rows = {}
    for line in open(path):
        p = line.strip().split(',')
        if len(p) >= 3 and p[0][:1].isdigit():
            rows[(int(p[0]), int(p[1]))] = float(p[2])
    return rows


def write(path, rows, comment):
    with open(path, 'w') as f:
        f.write(f'# {comment}\npattern,ne,Efficiency\n')
        for (c, n), v in sorted(rows.items(), key=lambda kv: (kv[0][1], kv[0][0])):
            f.write(f'{c},{n},{v:.6g}\n')


def apply_ne20_convention(path, shipped_ne20, ne_max_mc=5, keep_raw=True):
    """Keep the table's rows for n_e <= ne_max_mc, take the shipped table's rows for n_e > ne_max_mc (full acceptance convention).
    The original is kept as <path>.raw.csv. Returns the new row dict."""
    import os, shutil
    if keep_raw and not os.path.exists(path + '.raw.csv'):
        shutil.copy(path, path + '.raw.csv')
    mine, ship = load(path + '.raw.csv' if keep_raw else path), load(shipped_ne20)
    rows = {k: v for k, v in mine.items() if k[1] <= ne_max_mc}
    rows.update({k: v for k, v in ship.items() if k[1] > ne_max_mc})
    hdr = open(path + '.raw.csv' if keep_raw else path).readline().strip().lstrip('# ')
    write(path, rows, f'{hdr}; n_e > {ne_max_mc}: shipped ne20 convention (full acceptance), dmtargets.eff_tables.apply_ne20_convention')
    return rows
