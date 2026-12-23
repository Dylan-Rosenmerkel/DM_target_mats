"""Electron-phonon coupling of a metal with ph.x: how strongly each vibration scatters the electrons at the Fermi level.

Three k-point grids work together. A dense one resolves the Fermi surface, a coarser one is enough for the vibrations, and the momentum grid says
at which vibrations the coupling is computed. The width that replaces the sharp Fermi surface is not chosen beforehand: ten widths are computed
in one run. Afterwards the number of electron pairs behind each of them is corrected with the band energies (phase_space.py), which removes most
of the dependence on the width."""

import os
import re

import numpy as np

from .. import fermi_surface, phase_space
from ..files import read_text
from .qe_response import RY, _namelist, _write_phonopy

FERMI = 3  # the dense grid has this many times more k-points in each direction; it costs little next to the vibrations
WIDTH, WIDTHS = 0.005, 10  # Ry: 0.005, 0.010, ... 0.050
THZ = 4.135667696  # meV


def plan(p):
    """(k-points for the vibrations, k-points for the Fermi surface, momenta), each three numbers."""
    o = p.get('options') or {}
    k = [max(1, int(v)) for v in p['kpts']]
    times = max(1, int(o.get('fermi_factor') or FERMI))
    q = [max(1, int(v)) for v in o.get('qgrid') or [2, 2, 2]]
    return k, [times * v for v in k], q


def build(D, job):
    o = job['params'].get('options') or {}
    k, fine, q = plan(job['params'])
    if max(q) < 2:
        raise ValueError('The coupling needs more than one momentum of the vibrations')
    D.pw(
        'fermi',
        'Dense grid for the Fermi surface',
        kpts=fine,
        system={'la2F': True},
        electrons={'conv_thr': 1e-10},
    )
    D.pw(
        'scf',
        'Self-consistent ground state',
        kpts=k,
        control={'tstress': True},
        electrons={'conv_thr': 1e-11},
    )
    k_points = D.steps[-1]['pools']
    D.dispersion_hessian()
    ph = {
        'prefix': 'studio',
        'outdir': './tmp',
        'fildyn': 'studio.dyn',
        'fildvscf': 'dv',
        'ldisp': True,
        'nq1': q[0],
        'nq2': q[1],
        'nq3': q[2],
        'tr2_ph': float(o.get('tr2_ph') or 1e-14),
        'alpha_mix(1)': float(o.get('mixing') or 0.7),
        'electron_phonon': 'interpolated',
        'el_ph_sigma': WIDTH,
        'el_ph_nsigma': WIDTHS,
    }
    D.files['ph.in'] = f'{job["name"]}\n' + _namelist('INPUTPH', ph)
    D.steps.append(
        {
            'name': 'ph',
            'label': 'Vibrations and their coupling to the electrons',
            'cmd': ['@qe/ph.x', '-in', 'ph.in'],
            'out': 'ph.out',
            'mpi': True,
            'pools': k_points,
            'kind': 'tool',
        }
    )
    D.tool(
        'q2r.x',
        'q2r',
        'Force constants between atoms',
        _namelist('INPUT', {'fildyn': 'studio.dyn', 'zasr': 'simple', 'flfrc': 'studio.fc', 'la2F': True}),
    )
    mesh = [max(8, 4 * v) for v in q]
    D.tool(
        'matdyn.x',
        'matdyn',
        'Eliashberg function',
        _namelist(
            'INPUT',
            {
                'asr': 'simple',
                'flfrc': 'studio.fc',
                'flfrq': 'studio.freq',
                'fldos': 'studio.phdos',
                'la2F': True,
                'dos': True,
                'nk1': mesh[0],
                'nk2': mesh[1],
                'nk3': mesh[2],
                'ndos': 300,
            },
        ),
    )
    return {'qgrid': q, 'fine': fine}


def read_modes(folder):
    """What ph.x computed at each momentum: [{q, weight, w (meV), widths: [{width (Ry), dos (1/Ry, one spin), lam}]}]."""
    out = []
    for i, part in enumerate(re.split(r'Calculation of q =', read_text(os.path.join(folder, 'ph.out')))[1:]):
        dyn = read_text(os.path.join(folder, f'studio.dyn{i + 1}')).split('Diagonalizing')[0]
        star = len(re.findall(r'^\s*q = \(', dyn, re.M))
        w = [float(v) * THZ for v in re.findall(r'freq \(\s*\d+\) =\s+(-?[\d.]+) \[THz\]', part)]
        widths = []
        for m in re.finditer(
            r'Gaussian Broadening:\s+([\d.]+) Ry(.*?)(?=Gaussian Broadening|\Z)', part, re.S
        ):
            lam = [float(v) for v in re.findall(r'lambda\(\s*\d+\)=\s*(-?[\d.]+)', m[2])][: len(w)]
            dos = re.search(r'DOS =\s+([\d.]+)', m[2])
            if len(lam) == len(w) and dos:
                widths.append({'width': float(m[1]), 'dos': float(dos[1]), 'lam': lam})
        if not star or not w or len(widths) < WIDTHS:
            break  # this momentum is not finished
        out.append(
            {
                'q': [float(v) for v in part.split()[:3]],
                'weight': star,
                'w': w[: len(widths[0]['lam'])],
                'widths': widths[:WIDTHS],
            }
        )
    return out


def direct(modes, i):
    """(coupling, logarithmic mean energy in meV) for width i as a plain sum over the computed momenta, without interpolation."""
    total = sum(m['weight'] for m in modes)
    w = np.concatenate([m['w'] for m in modes])
    s = np.concatenate([m['weight'] / total * np.array(m['widths'][i]['lam']) for m in modes])
    use = (w > 0.3) & (s > 0)
    lam = float(s[use].sum())
    return lam, float(np.exp((s[use] * np.log(w[use])).sum() / lam)) if lam > 0 else 0.0


def read_bands(folder):
    """(k-points as fractions, energies e[k, band] in eV, Fermi level) of the dense grid, or None."""
    t = read_text(os.path.join(folder, 'fermi.out'))
    ef = re.findall(r'the Fermi energy is\s+(-?[\d.]+)', t)
    if not ef or 'cryst. coord.' not in t:
        return None
    k = re.findall(
        r'k\(\s*\d+\) = \(\s*(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\), wk', t[t.rindex('cryst. coord.') :]
    )
    e = [
        [float(v) for v in re.findall(r'-?\d+\.\d{4}', m[1])]
        for m in re.finditer(
            r'bands \(ev\):\s*\n\n(.*?)\n\s*\n', t[t.rfind('End of self-consistent') :], re.S
        )
    ]
    if not e or len(k) < len(e) or len({len(v) for v in e}) > 1:
        return None
    return np.array(k[: len(e)], float), np.array(e), float(ef[-1])


def phase(folder, job, modes):
    """phase_space.correction() for this run, or None when the band energies cannot be used."""
    s, m, got = job['structure'], job['meta'], read_bands(folder)
    if not got:
        return None
    k, e, ef = got
    e = phase_space.unfold(s['cell'], s['atoms'], k, e, m['fine'])
    if e is None:
        return None
    cell = np.array(s['cell'], float)
    q = np.array([x['q'] for x in modes]) @ cell.T / np.linalg.norm(cell[0]) * np.array(m['fine'])
    if np.abs(q - np.rint(q)).max() > 0.02:
        return None
    widths = [x['width'] * RY for x in modes[0]['widths']]
    out = phase_space.correction(cell, e, ef, widths, np.rint(q).astype(int), m['qgrid'])
    if m.get('soc'):  # a band with spin-orbit coupling holds one electron: these are the states of both spins
        out['dos'], out['dense'] = out['dos'] / 2, out['dense'] / 2
    return out


def collect(folder, job):
    m, s = job['meta'], job['structure']
    sy = [a[0] for a in s['atoms']]
    R = {}
    t = read_text(os.path.join(folder, 'scf.out'))
    e = re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', t)
    if e:
        R['energy_eV'] = float(e[-1]) * RY
    modes = read_modes(folder)
    spectra = []
    for i in range(WIDTHS):
        rows = [
            l.split()[:2]
            for l in read_text(os.path.join(folder, f'a2F.dos{i + 1}')).splitlines()
            if re.match(r'\s*-?\d', l)
        ]
        if rows:
            x = np.array(rows, float)
            if not np.isfinite(x).all():
                raise ValueError(f'matdyn.x wrote no numbers into a2F.dos{i + 1}')
            spectra.append({'w': (x[:, 0] * RY * 1000).round(5).tolist(), 'a2f': x[:, 1].round(6).tolist()})
    if modes and len(spectra) == WIDTHS and 'JOB DONE' in read_text(os.path.join(folder, 'matdyn.out')):
        p = re.findall(r'P=\s*(-?[\d.]+)', t)
        rows = [direct(modes, i) for i in range(WIDTHS)]
        R['coupling'] = {
            'qgrid': m['qgrid'],
            'fine': m['fine'],
            'width_eV': [x['width'] * RY for x in modes[0]['widths']],
            'dos': [x['dos'] / RY for x in modes[0]['widths']],  # states per eV, spin and cell
            'direct': [{'lam': a, 'w_log': b} for a, b in rows],
            'spectra': spectra,
            'modes': [
                {'q': x['q'], 'weight': x['weight'], 'w': x['w'], 'lam': [y['lam'] for y in x['widths']]}
                for x in modes
            ],
            'pressure_GPa': float(p[-1]) / 10 if p else None,
            'phase': phase(folder, job, modes),
        }
        got = read_bands(folder)
        n = re.search(r'number of electrons\s+=\s+([\d.]+)', t)
        if got and n:
            k, bands, ef = got
            R['fermi'] = fermi_surface.keep(
                k, bands[None], ef, m['fine'], 1 if m.get('soc') else 2, float(n[1])
            )
    fc = os.path.join(folder, 'studio.fc')
    if os.path.exists(fc) and 'JOB DONE' in read_text(os.path.join(folder, 'q2r.out')):
        y = os.path.join(folder, 'phonopy.yaml')
        if not os.path.exists(y):
            _write_phonopy(fc, y, s, sy, {})
        R.update(phonons_ready=True, supercell=m['qgrid'])
    return R
