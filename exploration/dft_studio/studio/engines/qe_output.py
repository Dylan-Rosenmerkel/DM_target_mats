"""What the programs of Quantum ESPRESSO wrote: the xml file of pw.x, its text, cube files and projections, all in Angstrom and eV."""

import glob
import os
import re
import xml.etree.ElementTree as ET

import numpy as np

from ..files import read_text
from ..units import BOHR
from ..units import HARTREE as HA
from ..units import RYDBERG as RY
from . import qe_cell
from .upf import free_atom

WIDTH = 0.05  # eV: Gaussian broadening of densities of states


def read_xml(path):
    """Energies (eV), eigenvalues e[spin, k, band], k-points (Cartesian 2pi/alat and fractional), forces (eV/A), stress (eV/A^3), Fermi level, cell (A)."""
    r = ET.parse(path).getroot()
    o = r.find('output')

    def vec(t):
        return np.array(t.split(), float)

    st = o.find('atomic_structure')
    cell = np.array([vec(st.find('cell/' + a).text) for a in ('a1', 'a2', 'a3')]) * BOHR
    alat = float(st.get('alat')) * BOHR
    pos = np.array([vec(a.text) for a in st.find('atomic_positions')]) * BOHR
    sy = [re.sub(r'\d+$', '', a.get('name')) for a in st.find('atomic_positions')]
    b = o.find('band_structure')
    lsda = b.find('lsda').text.strip() == 'true'
    ks = b.findall('ks_energies')
    K = np.array([vec(k.find('k_point').text) for k in ks])
    w = np.array([float(k.find('k_point').get('weight')) for k in ks])
    E = np.array([vec(k.find('eigenvalues').text) for k in ks]) * HA
    ef = b.find('fermi_energy')
    ef = float(ef.text) * HA if ef is not None else None
    if ef is None and b.find('highestOccupiedLevel') is not None:
        ef = float(b.find('highestOccupiedLevel').text) * HA
    two = b.find('two_fermi_energies')  # one for each spin direction, when the total moment is fixed
    if two is not None:
        two = vec(two.text) * HA
        ef = float(two.max())
    if lsda:
        n = E.shape[1] // 2
        E = np.stack([E[:, :n], E[:, n:]])
    else:
        E = E[None]
    out = {
        'cell': cell,
        'positions': pos,
        'symbols': sy,
        'e': E,
        'weights': w,
        'kfrac': K / alat @ cell.T,
        'fermi': ef,
        'fermi_by_spin': two,
        'energy': float(o.find('total_energy/etot').text) * HA,
        'nel': float(b.find('nelec').text),
        'lsda': lsda,
        'noncolin': b.find('noncolin').text.strip() == 'true',
    }
    magnet = o.find('magnetization/do_magnetization')
    out['turns'] = turns(o, magnetic=out['noncolin'] and magnet is not None and magnet.text.strip() == 'true')
    f = o.find('forces')
    s = o.find('stress')
    if f is not None:
        out['forces'] = vec(f.text).reshape(-1, 3) * HA / BOHR
    if s is not None:
        out['stress'] = vec(s.text).reshape(3, 3) * HA / BOHR**3
    m = o.find('magnetization/total')
    if m is not None:
        out['moment'] = float(m.text)
    return out


def turns(o, magnetic):
    """Matrices M by which the program left out k-points: bands at k and at k @ M (fractional) are the same. magnetic: moments in any
    direction, so that k and -k may differ."""
    out = []
    for q in o.findall('symmetries/symmetry')[: int(o.findtext('symmetries/nsym') or 0)]:
        turn = np.rint(np.array(q.findtext('rotation').split(), float)).astype(int).reshape(3, 3)
        back = q.find('info').get('time_reversal') == 'true'  # turns the moments round as well
        out += [-turn if back else turn] if magnetic else [turn, -turn]
    return np.unique(np.array(out or [np.eye(3, dtype=int)]), axis=0)


def stored(folder, prefix, turn=None):
    """What pw.x stored, in the cell of the job. turn: meta['turn'] of a job that was computed in a compact cell."""
    for p in (
        os.path.join(folder, 'tmp', prefix + '.save', 'data-file-schema.xml'),
        os.path.join(folder, 'xml', prefix + '.xml'),
        os.path.join(folder, 'tmp', prefix + '.xml'),
    ):
        if os.path.exists(p):
            try:
                x = read_xml(p)
                return qe_cell.result(x, turn) if turn else x
            except (ET.ParseError, AttributeError, KeyError):
                continue
    return None


def band_edges(x, nel=None):
    """Band edges in the same format as the GPAW script."""
    e, k, per = x['e'], x['kfrac'], 1 if x['noncolin'] or x['lsda'] else 2
    nel = nel or x['nel']
    ef = x['fermi']
    if e.shape[0] == 1 and abs(nel / per - round(nel / per)) < 1e-3:
        n = int(round(nel / per))
        if e.shape[2] <= n:
            return {'metal': None, 'gap': None, 'vbm': float(e[:, :, n - 1].max()), 'fermi': ef}
        v, c = e[:, :, :n], e[:, :, n:]
    else:
        level = ef if x.get('fermi_by_spin') is None else x['fermi_by_spin'][:, None, None]
        n = (e < level).sum(2)
        if (n != n[:, :1]).any():
            return {'metal': True, 'gap': 0.0, 'fermi': ef}
        v, c = np.where(e < level, e, -np.inf), np.where(e >= level, e, np.inf)
    iv, ic = np.unravel_index(np.argmax(v), v.shape), np.unravel_index(np.argmin(c), c.shape)
    return {
        'metal': bool(c[ic] - v[iv] < 1e-3),
        'gap': float(c[ic] - v[iv]),
        'direct_gap': float((c.min(2).min(0) - v.max(2).max(0)).min()),
        'vbm': float(v[iv]),
        'cbm': float(c[ic]),
        'k_vbm': np.round(k[iv[1]], 5).tolist(),
        'k_cbm': np.round(k[ic[1]], 5).tolist(),
        'direct': bool(np.allclose(k[iv[1]], k[ic[1]], atol=1e-4)),
        'fermi': ef,
    }


def projections(folder, x, symbols):
    """{element and orbital: its part of every state, [spin, k, band]} from the projections, or None without them."""
    out = {}
    for s, name in enumerate(('up', 'down')[: len(x['e'])]):
        text = read_text(os.path.join(folder, f'studio.projwfc_{name}'))
        if not text:
            return None
        size = re.search(r'(?m)^ +\d+ +(\d+) +(\d+)\n +[FT] +[FT] *\n', text)
        if tuple(int(v) for v in size.groups()) != x['e'].shape[1:]:
            return None
        # one line names an orbital: number, atom, element, shell, and n l m, or n l j m for spinors; its part of every state follows
        blocks = re.split(r'(?m)^(.*[A-Za-z].*)\n', text[size.end() :])[1:]
        for head, block in zip(blocks[::2], blocks[1::2]):
            q = head.split()
            name = f'{symbols[int(q[1]) - 1]} {"spdf"[int(q[-3 if x["noncolin"] else -2])]}'
            part = np.array(block.split(), float).reshape(*x['e'].shape[1:], 3)[..., 2]
            out.setdefault(name, np.zeros(x['e'].shape))[s] += part
    return out


def written_curves(folder, spins, projected):
    """The density of states in the files of projwfc.x or dos.x: energies, [one curve for each direction of the spin], {element and orbital: curve}, or None."""
    file = os.path.join(folder, 'studio.pdos_tot' if projected else 'studio.dos')
    if not os.path.exists(file):
        return None
    table, parts = np.loadtxt(file), {}
    for path in glob.glob(os.path.join(folder, 'studio.pdos_atm#*')):
        q = re.search(r'atm#(\d+)\((\w+)\)_wfc#\d+\((\w)', path)
        name = f'{q[2]} {q[3].lower()}'
        parts[name] = parts.get(name, 0) + np.loadtxt(path)[:, 1 : 1 + spins].sum(1)
    return table[:, 0], [table[:, 1 + i] for i in range(spins)], parts


def curves(E, ref, total, parts):
    short = np.vectorize(lambda v: float(f'{v:.5g}'))
    return {
        'e': np.round(E - ref, 4).tolist(),
        'total': [short(y).tolist() for y in total],
        'parts': {name: short(y).tolist() for name, y in parts.items()},
    }


def smooth(y, step, width):
    """A curve on an even grid, convolved with a Gaussian of standard deviation `width`."""
    n = int(np.ceil(5 * width / step))
    g = np.exp(-0.5 * (np.arange(-n, n + 1) * step / width) ** 2)
    return np.convolve(y, g / g.sum(), mode='same')


def cube(path):
    """The numbers of a cube file on its grid."""
    with open(path, encoding='utf-8') as f:
        f.readline()
        f.readline()
        atoms = abs(int(f.readline().split()[0]))
        shape = [int(f.readline().split()[0]) for _ in range(3)]
        for _ in range(atoms):
            f.readline()
        return np.array(f.read().split(), np.float32).reshape(shape)


def cube_profile(path):
    """Planar average along z of a cube file in eV: z (A), V(z). pp.x plot 11 is the local electrostatic energy of an electron in Ry."""
    with open(path, encoding='utf-8') as f:
        f.readline()
        f.readline()
        n = int(f.readline().split()[0])
        g = [f.readline().split() for _ in range(3)]
        for _ in range(abs(n)):
            f.readline()
        d = np.array(f.read().split(), float)
    N = [int(a[0]) for a in g]
    dz = float(np.linalg.norm([float(v) for v in g[2][1:]])) * BOHR
    v = d.reshape(N).mean((0, 1)) * RY
    return np.arange(N[2]) * dz, v


def keep_density(folder, structure, turn=None):
    """density.npz for charges.py from the cube files of pp.x and the pseudopotentials: valence density, spin density, electron localisation, free atoms."""
    path = lambda n: os.path.join(folder, n)  # noqa: E731
    if not os.path.exists(path('n.cube')):
        return
    out = {'n': cube(path('n.cube')) / BOHR**3}
    if os.path.exists(path('elf.cube')):
        out['elf'] = cube(path('elf.cube'))
    if os.path.exists(path('spin.cube')):
        out['spin'] = cube(path('spin.cube')) / BOHR**3
    for e in dict.fromkeys(a[0] for a in structure['atoms']):
        for f in glob.glob(path('pseudo/*')) + glob.glob(path('*.[uU][pP][fF]')):
            if re.match(rf'{e}[^a-z]', os.path.basename(f)):
                r, n = free_atom(f)
                out['r_' + e], out['n_' + e] = r * BOHR, n / BOHR**3
    if turn:
        out.update({k: qe_cell.field(out[k], turn) for k in ('n', 'elf', 'spin') if k in out})
        if 'elf' in out:  # the steep function swings a little between the points of the coarser grid
            out['elf'] = np.clip(out['elf'], 0, 1)
    np.savez_compressed(path('density.npz'), **{k: np.asarray(v, 'f4') for k, v in out.items()})
    for f in glob.glob(path('*.cube')) + [path(n + '.dat') for n in ('n', 'elf', 'spin')]:
        if os.path.exists(f):
            os.remove(f)


def last_energy(text):
    """The total energy at the last geometry in an output of pw.x, eV, or None."""
    found = re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', text)
    return float(found[-1]) * RY if found else None


def last_moments(text):
    """How large the moments in the cell are together, whichever way they point, at the last geometry in an output of pw.x (Bohr magnetons), or None."""
    found = re.findall(r'absolute magnetization\s+=\s+([\d.]+)', text)
    return float(found[-1]) if found else None


def last_forces(text, n):
    """The forces on the n atoms at the last geometry in an output of pw.x, eV/A, or None. The parts of which every force consists follow in lines of the
    same shape, so only the first n lines count."""
    if 'Forces acting on atoms' not in text:
        return None
    rows = re.findall(
        r'atom\s+\d+ type\s+\d+\s+force =\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)',
        text.rsplit('Forces acting on atoms', 1)[1],
    )[:n]
    return np.array(rows, float) * RY / BOHR if len(rows) == n else None


def relax_frames(text, cell0, symbols):
    """Geometry, energy, largest force and pressure of every step of a relax/vc-relax output."""
    F = []
    cell = np.array(cell0, float)
    pos = None
    blk = re.split(r'(?=\n!\s+total energy)', text)
    first = re.search(r'site n\.\s+atom\s+positions \(cryst\. coord\.\)\n(.*?)\n\s*\n', text, re.S)
    if first:
        pos = [
            [float(v) for v in l.split('(')[-1].split(')')[0].split()]
            for l in first[1].splitlines()
            if 'tau(' in l
        ]
    for b in blk[1:]:
        # hybrids: an energy for each round of the exchange, the last one is that of all of them together
        e = float(re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', b)[-1]) * RY
        fr = re.findall(r'atom\s+\d+ type\s+\d+\s+force =\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)', b)
        fr = fr[: len(symbols)]
        fm = max(np.linalg.norm(np.array(v, float)) for v in fr) * RY / BOHR if fr else None
        pr = re.search(r'P=\s*(-?[\d.]+)', b)
        F.append(
            {
                'cell': cell.tolist(),
                'pos': pos,
                'e': e,
                'fmax': fm,
                **({'pressure_GPa': float(pr[1]) / 10} if pr else {}),
            }
        )
        c = re.search(
            r'CELL_PARAMETERS \(?(\w+)(?:=\s*([\d.]+))?\)?\n((?:\s*-?[\d.]+\s+-?[\d.]+\s+-?[\d.]+\n){3})', b
        )
        if c:
            u = {'angstrom': 1.0, 'bohr': BOHR, 'alat': float(c[2] or 1) * BOHR}[c[1]]
            cell = np.array(c[3].split(), float).reshape(3, 3) * u
        a = re.search(r'ATOMIC_POSITIONS \(?crystal\)?\n((?:\s*\w+\s+-?[\d.]+.*\n)+)', b)
        if a:
            pos = [[float(v) for v in l.split()[1:4]] for l in a[1].splitlines() if l.strip()][: len(symbols)]
    return F, cell.tolist(), pos


def rested(text):
    """Whether the search for the resting places of the atoms got there; None before its end, and for runs that moved none."""
    if 'bfgs converged' in text:
        return True
    return False if 'JOB DONE' in text and 'BFGS Geometry Optimization' in text else None


def relaxation(job, text):
    """The relaxation part of results.json from an output that may still be growing; None before the first step is complete."""
    s, turn = job['structure'], (job.get('meta') or {}).get('turn')
    F = relax_frames(text, (qe_cell.crystal(s, turn) if turn else s)['cell'], [a[0] for a in s['atoms']])[0]
    if turn:
        F = [qe_cell.frame(f, turn) for f in F]
    F = [f for f in F if f['fmax'] is not None and f['pos']]
    if not F:
        return None
    return {
        'symbols': [a[0] for a in job['structure']['atoms']],
        'frames': F,
        'target': job['params']['fmax'],
        'cell': bool(job['params'].get('relax_cell')),
    }


def exchange_grid(folder):
    """The momenta at which the exact exchange was sampled, as pw.x printed them, or None."""
    for path in sorted(glob.glob(os.path.join(folder, '*.out'))):
        found = re.search(r'EXX: q-point mesh:\s+(\d+)\s+(\d+)\s+(\d+)', read_text(path))
        if found:
            return [int(n) for n in found.groups()]
    return None
