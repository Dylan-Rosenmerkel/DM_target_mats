"""Quantum ESPRESSO computes long, skewed cells in short vectors of the same lattice. Nothing of that may show in the results."""

import numpy as np
import pytest
from ase.data import atomic_numbers

from studio import advisor, library, phase_space
from studio import structures as S
from studio.engines import qe, qe_cell, qe_input, qe_output

LONG = [
    'cur-Bi2Te3-tetradymite',
    'prj-SrSn2As2',
    'cur-BaFe2As2-thcr2si2',
    'cur-Sr3Ti2O7-rp327',
    'cur-TaAs-taas',
]


def job(material, goal='scf', kpts=(4, 4, 4), **options):
    at = S.primitive(S.from_dict(library.get(material)))
    params = {'functional': 'PBE', 'kpts': list(kpts), 'options': options}
    return {'goal': goal, 'structure': S.to_dict(at), 'params': params}


def box(cell):
    return np.prod(np.linalg.norm(cell, axis=1))


@pytest.mark.parametrize('material', LONG)
def test_the_compact_cell_is_the_same_crystal(material):
    j = job(material)
    T = qe_cell.choose(j)
    s = j['structure']
    c = qe_cell.crystal(s, T)
    a, b = S.from_dict(s), S.from_dict(c)
    assert round(np.linalg.det(T)) == 1 and box(b.cell[:]) < box(a.cell[:]) / qe_cell.GAIN
    assert b.positions == pytest.approx(a.positions, abs=1e-8)
    K = np.random.default_rng(0).random((6, 3))
    assert qe_cell.momenta(K, T) @ b.cell.reciprocal()[:] == pytest.approx(K @ a.cell.reciprocal()[:])


def test_when_the_cell_stays():
    assert qe_cell.choose(job('cur-Si-diamond')) is None  # nothing to gain
    assert qe_cell.choose(job(LONG[0], 'wannier')) is None  # other programs read this cell
    assert qe_cell.choose(job(LONG[0], kpts=(4, 4, 5))) is None  # the momenta would be others
    assert qe_cell.choose(job(LONG[0], 'converge', kgrids=[[3, 3, 3], [3, 3, 4]])) is None
    assert qe_cell.choose(job(LONG[0], 'converge', kgrids=[[3, 3, 3], [5, 5, 5]])) is not None


@pytest.mark.parametrize('material', LONG)
def test_a_grid_holds_the_same_momenta_in_both_cells(material):
    j = job(material)
    T, n = qe_cell.choose(j), 4
    K = np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing='ij'), -1).reshape(-1, 3) / n
    there = np.rint(qe_cell.momenta(K, T) * n).astype(int) % n
    assert len(np.unique(there, axis=0)) == n**3


def test_a_field_comes_back_on_the_grid_of_the_job():
    T = qe_cell.choose(job(LONG[1]))
    rng = np.random.default_rng(1)
    waves = np.stack(np.meshgrid(*[np.arange(-2, 3)] * 3, indexing='ij'), -1).reshape(-1, 3)
    size, phase = rng.normal(size=len(waves)), rng.random(len(waves))

    def f(x):  # a smooth periodic function of the fractions of the compact cell
        return (size * np.cos(2 * np.pi * (x @ waves.T + phase))).sum(-1)

    coarse = f(np.stack(np.meshgrid(*[np.arange(m) / m for m in (6, 8, 15)], indexing='ij'), -1))
    y = qe_cell.field(coarse, T)
    x = np.stack(np.meshgrid(*[np.arange(15) / 15] * 3, indexing='ij'), -1)
    assert y == pytest.approx(f(x @ qe_cell.inverse(T)), abs=1e-9)


def test_results_come_back_in_the_cell_of_the_job():
    """Energies on the momenta that Quantum ESPRESSO kept fill the grid of the job as if they had been computed in its own cell."""
    j, n = job(LONG[1]), 4
    s, T = j['structure'], qe_cell.choose(j)
    c = qe_cell.crystal(s, T)
    cell, small = np.array(s['cell']), np.array(c['cell'])
    # a band with the symmetry of the lattice: neighbours up to the second shell
    near = np.stack(np.meshgrid(*[np.arange(-3, 4)] * 3, indexing='ij'), -1).reshape(-1, 3)
    far = np.linalg.norm(near @ small, axis=1)
    shell = near[(far > 0) & (far < 9.5)]

    def band(k):  # k: fractions of the compact reciprocal cell
        return (np.exp(-np.linalg.norm(shell @ small, axis=1) / 4) * np.cos(2 * np.pi * k @ shell.T)).sum(-1)

    ops = S.spglib.get_symmetry(
        (small, [a[1:] for a in c['atoms']], [atomic_numbers[a[0]] for a in c['atoms']]), symprec=1e-4
    )['rotations']
    turns = np.unique([q for r in ops for q in (r, -r)], axis=0)  # k -> k @ r
    grid = np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing='ij'), -1).reshape(-1, 3)
    kept = [k for k in grid if tuple(k) == min(tuple(v) for v in np.unique(k @ turns % n, axis=0))]
    assert len(kept) < len(grid) / 4
    k = np.array(kept) / n
    x = qe_cell.result({'cell': small, 'kfrac': k, 'turns': turns, 'energy': 1.0}, T)
    assert x['cell'] == pytest.approx(cell) and x['energy'] == 1
    whole = phase_space.unfold(s['cell'], s['atoms'], x['kfrac'], band(k)[:, None], [n] * 3, turns=x['turns'])
    here = np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing='ij'), -1) / n
    assert whole[..., 0] == pytest.approx(band(qe_cell.momenta(here, T)), abs=1e-9)


def test_a_relaxation_is_followed_in_the_cell_of_the_job():
    j = job(LONG[1], 'relax')
    s, T = j['structure'], qe_cell.choose(j)
    c = qe_cell.crystal(s, T)
    first = ''.join(
        f'  {i + 1}  {a[0]}  tau( {i + 1}) = (  {a[1]:.7f}  {a[2]:.7f}  {a[3]:.7f}  )\n'
        for i, a in enumerate(c['atoms'])
    )
    text = ' site n.     atom                  positions (cryst. coord.)\n' + first + '\n\n'
    text += '\n!    total energy              =    -100.00000000 Ry\n'
    text += ''.join(
        f'     atom    {i + 1} type  1   force =     0.00000000    0.00000000    0.01000000\n'
        for i in range(5)
    )
    text += (
        qe_input.cell_text(1.01 * np.array(c['cell']), c['atoms'])
        .replace(' angstrom', ' (angstrom)')
        .replace(' crystal', ' (crystal)')
    )
    text += '\n!    total energy              =    -100.10000000 Ry\n'
    text += '     atom    1 type  1   force =     0.00000000    0.00000000    0.00000000\n' * 5
    j['params'].update(fmax=0.02)
    F = qe_output.relaxation({**j, 'meta': {'turn': T.tolist()}}, text)['frames']
    want = [a[1:] for a in s['atoms']]
    assert len(F) == 2 and F[0]['cell'] == pytest.approx(np.array(s['cell']), abs=1e-7)
    assert F[1]['cell'] == pytest.approx(1.01 * np.array(s['cell']), abs=1e-7)
    assert all(np.array(f['pos']) == pytest.approx(np.array(want), abs=1e-5) for f in F)


def test_the_input_says_so_and_the_job_remembers():
    at = S.primitive(S.from_dict(library.get(LONG[1])))
    made = {}
    for goal in ('scf', 'bands'):
        params = {
            **advisor.advise(at, goal)['params'],
            'engine': 'qe',
            'functional': 'PBE',
            'kpts': [4, 4, 4],
        }
        j = {'id': 'x', 'name': 'x', 'goal': goal, 'structure': S.to_dict(at), 'params': params}
        made[goal] = qe.build(j)
        assert made[goal]['meta']['turn'] == qe_cell.choose(j).tolist()
        assert 'shorter vectors of its lattice' in made[goal]['files']['scf.in']
    # the path of the bands: fractions of the compact cell in the input, of the job in what is kept
    b = made['bands']
    written = np.array(
        [l.split()[:3] for l in b['files']['bands.in'].split('K_POINTS crystal\n')[1].splitlines()[1:]], float
    )
    T = np.array(b['meta']['turn'])
    assert written == pytest.approx(np.array(b['meta']['kpts']) @ T.T, abs=1e-8)
