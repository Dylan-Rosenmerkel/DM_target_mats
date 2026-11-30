"""Self-consistent fully relativistic PBE+SOC (Quantum ESPRESSO) for the calibration set -> additive SOC correction for GPAW.

Why: GPAW's non-self-consistent second-variational SOC is accurate for SrSn2As2 (5-7 meV vs QE) but fails for heavy p-band
edges: PbTe at L GPAW PBE+nscSOC 376 meV (drifting with extra bands) vs QE scSOC 94 meV, while the scalar gaps agree
(706 vs 692 meV). The meta-GGA results (r2SCAN, TB09) can only be run in GPAW, so each material gets
    Delta_SOC = signed_gap(QE PBE+scSOC, k*) - signed_gap(GPAW PBE+nscSOC, k*)
and corrected gap(xc) = gap_GPAW(xc) + Delta_SOC (assumes the SOC error is functional-independent).

Same structures (gap_benchmark.MATERIALS), the k-point k* that carries the edge character, the same signed-gap rule
(dftkit.gpaw_gap.signed_gap_from_char) with orbital weights from projwfc.x. PseudoDojo PBE FR v0.4 (*-d_r.upf), 80 Ry.
Usage: python qe_soc_bench.py MATERIAL [...]        (in a work dir with ./pseudo; runs pw.x / projwfc.x under mpirun)
Output: qe_soc_<MATERIAL>.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import os, re, sys, json, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
from gap_benchmark import MATERIALS
from dftkit.gpaw_gap import signed_gap_from_char

QE = dmt_expand('~/opt/qe/bin')
NP = int(os.environ.get('NP', 4))
ECUT = 80
PSEUDO = {'In': 'In-d_r', 'Sb': 'Sb-d_r', 'Ga': 'Ga-d_r', 'As': 'As-d_r', 'Pb': 'Pb-d_r', 'Te': 'Te-d_r', 'Sn': 'Sn-d_r',
          'Bi': 'Bi-d_r', 'Se': 'Se-d_r', 'Si': 'Si_r', 'Ge': 'Ge-d_r'}
WINDOW = 4


def zval(el):
    txt = open(f'pseudo/{PSEUDO[el]}.upf').read()
    return float(re.search(r'z_valence="\s*([\d.Ee+-]+)"', txt).group(1))


def pw_input(at, calc, kblock, nbnd=None):
    species = sorted(set(at.get_chemical_symbols()))
    s = [f"&control\n  calculation='{calc}', prefix='x', outdir='./tmp', pseudo_dir='../pseudo'\n/",
         f"&system\n  ibrav=0, nat={len(at)}, ntyp={len(species)}, ecutwfc={ECUT}, noncolin=.true., lspinorb=.true.,"
         f"\n  occupations='smearing', smearing='gauss', degauss=0.002" + (f", nbnd={nbnd}" if nbnd else '') + "\n/",
         "&electrons\n  conv_thr=1d-9" + (", diago_full_acc=.true." if calc == 'bands' else '') + "\n/",
         'ATOMIC_SPECIES'] + [f'{el} 1.0 {PSEUDO[el]}.upf' for el in species]
    s += ['CELL_PARAMETERS angstrom'] + [' '.join(f'{x:.10f}' for x in v) for v in at.cell[:]]
    s += ['ATOMIC_POSITIONS crystal'] + [f'{a.symbol} ' + ' '.join(f'{x:.10f}' for x in p)
                                         for a, p in zip(at, at.get_scaled_positions())]
    return '\n'.join(s) + '\n' + kblock


def run(exe, inp, out, np_, extra=''):
    cmd = f'{DMT_MPIRUN} -np {np_} {QE}/{exe} {extra} -in {inp} > {out} 2>&1'
    subprocess.run(cmd, shell=True, check=True)


def parse_projwfc(out, at, syms, l):
    """Per band at the single k-point: summed |<atomic state|psi>|^2 over atoms in syms with angular momentum l."""
    txt = open(out).read()
    states = {}
    for m in re.finditer(r'state #\s*(\d+): atom\s+(\d+) \((\w+)\s*\).*?\(l=(\d)', txt):
        states[int(m.group(1))] = (m.group(3), int(m.group(4)))
    E, W = [], []
    blocks = re.split(r'==== e\(\s*\d+\) =\s*', txt)[1:]
    for b in blocks:
        E.append(float(b.split()[0]))
        psi = b.split('|psi|^2')[0]
        W.append(sum(float(c) for c, i in re.findall(r'([\d.]+)\*\[#\s*(\d+)\]', psi)
                     if states[int(i)][0] in syms and states[int(i)][1] == l))
    return np.array(E), np.array(W)


def material(name):
    build, eg, note, pts, kg, char, char_lab, compare = MATERIALS[name]
    at = build(); syms, l = char
    nel = int(round(sum(zval(el) for el in at.get_chemical_symbols())))
    d = f'qe_{name}'; os.makedirs(d, exist_ok=True); os.chdir(d)
    if not os.path.exists('scf.out') or 'JOB DONE' not in open('scf.out').read():
        open('scf.in', 'w').write(pw_input(at, 'scf', f'K_POINTS automatic\n{kg[0]} {kg[1]} {kg[2]} 0 0 0\n'))
        run('pw.x', 'scf.in', 'scf.out', NP, f'-nk {NP}')
    k = pts[char_lab]
    open('bands.in', 'w').write(pw_input(at, 'bands', f'K_POINTS crystal\n1\n{k[0]} {k[1]} {k[2]} 1\n', nbnd=nel + 16))
    run('pw.x', 'bands.in', 'bands.out', NP)
    open('proj.in', 'w').write("&projwfc\n  prefix='x', outdir='./tmp', filpdos='x', lsym=.false.\n/\n")
    run('projwfc.x', 'proj.in', 'proj.out', 1)
    E, W = parse_projwfc('proj.out', at, syms, l)
    lo, hi = nel - WINDOW, nel + WINDOW
    ci = dict(nocc=nel, lo=lo, weights=W[lo:hi].tolist(), energies=(E[lo:hi] - E[nel - 1]).tolist())
    signed, inv, n_star = signed_gap_from_char(ci, float(E[nel] - E[nel - 1]))
    os.chdir('..')
    res = dict(material=name, k_label=char_lab, k=list(map(float, k)), nel=nel, ecut_Ry=ECUT, signed_gap=signed, inverted=inv,
               n_star=n_star, band_gap_k=float(E[nel] - E[nel - 1]), char=ci)
    json.dump(res, open(f'qe_soc_{name}.json', 'w'), indent=1)
    print(f'{name:7s} QE PBE+scSOC at {char_lab}: signed {1e3 * signed:7.1f} meV (inverted={inv}), band gap {1e3 * res["band_gap_k"]:.1f} meV', flush=True)
    return res


if __name__ == '__main__':
    top = os.getcwd()
    for n in sys.argv[1:]:
        try:
            material(n)
        except Exception as e:
            os.chdir(top)
            print(f'{n} FAILED: {type(e).__name__}: {e}', flush=True)
