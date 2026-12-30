"""Table of the EPW Si mobilities (SERTA and final IBTE, 135 / 185 K) from every epw_mob_*.out under $DMT_WORK/epw/{Si,Si_soc},
against the measured lattice mobilities (2026-12-03). Measured (approximate, Jacoboni-Canali-type T^-2.2 / T^-2.4 laws): holes ~2,700 /
~1,360, electrons ~10,000 / ~4,700 cm^2/Vs at 135 / 185 K.
    python src/analysis/epw_mobility_summary.py   -> prints, and writes $DMT_WORK/epw/mobility_summary.txt
"""
import glob, os, re
W = os.environ.get('DMT_WORK', os.path.expanduser('~/work'))
MEAS = {'Hole': {135: 2700, 185: 1360}, 'Elec': {135: 10000, 185: 4700}}


def parse(f):
    txt = open(f).read()
    kind = 'Hole' if ('Drift Hole mobility' in txt or ('Drift Elec mobility' not in txt and 'hole' in os.path.basename(f))) else 'Elec'
    blocks = re.split(r'Drift (?:Hole|Elec) mobility', txt)[1:]
    vals = []
    for b in blocks:
        row = {}
        for T in (135, 185):
            m = re.search(rf'^\s+{T}\.000\s+\S+\s+\S+\s+\S+\s+(\S+)', b, re.M)
            if m:
                row[T] = float(m.group(1))
        if row:
            vals.append(row)
    done = os.path.exists(f[:-4] + '.done')
    return kind, (vals[0] if vals else {}), (vals[-1] if vals else {}), len(vals), done


lines = [f'{"run":36s} {"carrier":7s} {"status":8s} {"SERTA 135":>10s} {"IBTE 135":>10s} {"meas":>6s} {"SERTA 185":>10s} {"IBTE 185":>10s} {"meas":>6s}']
for f in sorted(glob.glob(os.path.join(W, 'epw', 'Si*', 'epw_mob_*.out')) + glob.glob(os.path.join(W, 'epw', 'Si', 'epw_hmob_*.out'))):
    kind, s, i, n, done = parse(f)
    tag = f"{os.path.basename(os.path.dirname(f))}/{os.path.basename(f)[:-4]}"
    g = lambda d, T: f'{d[T]:10.0f}' if T in d else f'{"-":>10s}'
    lines.append(f'{tag:36s} {kind:7s} {"done" if done else "partial":8s} {g(s, 135)} {g(i, 135)} {MEAS[kind][135]:6d} {g(s, 185)} {g(i, 185)} {MEAS[kind][185]:6d}')
out = '\n'.join(lines)
print(out)
open(os.path.join(W, 'epw', 'mobility_summary.txt'), 'w').write(out + '\n')
