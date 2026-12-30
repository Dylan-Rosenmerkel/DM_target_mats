"""Reads the results of Quantum ESPRESSO: its text output, or data-file-schema.xml."""

import os
import re
import xml.etree.ElementTree as ET

import numpy as np

from .engines import qe_output
from .records import ImportProblem, grid_of, is_path, known, record
from .units import BOHR, HARTREE, RYDBERG

QE_XC = {
    'PBE': 'PBE',
    'SLA PW PBE PBE': 'PBE',
    'SLA PW PBX PBC': 'PBE',
    'PBESOL': 'PBEsol',
    'SLA PW PSX PSC': 'PBEsol',
    'PZ': 'LDA',
    'LDA': 'LDA',
    'SLA PZ NOGX NOGC': 'LDA',
    'SLA PW NOGX NOGC': 'LDA',
    'PW91': 'PW91',
    'SLA PW GGX GGC': 'PW91',
    'BLYP': 'BLYP',
    'SLA LYP B88 BLYP': 'BLYP',
    'REVPBE': 'revPBE',
    'SLA PW REVX PBC': 'revPBE',
    'WC': 'WC',
    'SCAN': 'SCAN',
    'R2SCAN': 'r2SCAN',
    'TPSS': 'TPSS',
    'M06L': 'M06-L',
    'TB09': 'TB09',
    'HSE': 'HSE06',
    'PBE0': 'PBE0',
    'B3LYP': 'B3LYP',  # with another fit of the uniform gas, which moves gaps by 0.003 eV and all levels by 0.1 eV
    'B3LYP-V1R': 'B3LYP',
    'GAUPBE': 'Gau-PBE',
    'GAUP': 'Gau-PBE',
    'HF': 'EXX',
    'VDW-DF': 'vdW-DF',
    'VDW-DF2': 'vdW-DF2',
    'VDW-DF-CX': 'vdW-DF-cx',
    'VDW-DF-OBK8': 'optB88-vdW',
    'VDW-DF-OB86': 'optB86b-vdW',
    'VDW-DF2-B86R': 'rev-vdW-DF2',
    'VDW-DF3-OPT1': 'vdW-DF3-opt1',
    'RVV10': 'rVV10',
}
QE_D3 = ('grimme-d3', 'dft-d3')
D3_KIND = {'3': 'D3zero', '4': 'D3'}  # dftd3_version; without it pw.x takes 3, the older damping
QE_VDW = {
    'grimme-d2': 'D2',
    'dft-d': 'D2',
    'ts': 'TS',
    'ts-vdw': 'TS',
    'tkatchenko-scheffler': 'TS',
    'mbd': 'MBD',
    'mbd_vdw': 'MBD',
    'many-body-dispersion': 'MBD',
    'xdm': 'XDM',
}
QE_HYBRID = {'HSE06': (0.25, 0.106), 'PBE0': (0.25, None)}  # share of exact exchange, screening (1/Bohr)
LIBXC = {(-263, -267): 'SCAN', (-497, -498): 'r2SCAN', (-208, -231): 'TB09'}


def qe_functional(text, extra=''):
    """(id or None, text). `extra`: dispersion or Hubbard, named the way Studio does."""
    t = ' '.join(re.sub(r'[+]', ' ', text.split('(')[0]).upper().split())
    base = QE_XC.get(t)
    if t.startswith('XC-') or 'L-' in t:  # XC-000I-000I-000I-000I-263L-267L: libxc numbers
        base = LIBXC.get(tuple(-int(n) for n in re.findall(r'(\d+)L', t) if int(n)))
    return known(f'{base}+{extra}' if extra and base else base), (
        text.strip() + (' + ' + extra if extra else '')
    )


def _added_xml(out):
    """What comes on top of the functional, from the output part of the XML file: (such as 'U' or 'D3', {element: Hubbard U in eV})."""
    added, U = ['U'] if out.find('dft/dftU') is not None else [], {}
    if vdw := (out.findtext('dft/vdW/vdw_corr') or '').strip().lower():
        version = (out.findtext('dft/vdW/dftd3_version') or '3').strip()
        added.append(
            D3_KIND.get(version, 'D3 of version ' + version) if vdw in QE_D3 else QE_VDW.get(vdw, vdw)
        )
    for u in out.findall('dft/dftU/Hubbard_U'):
        if value := float(u.text) * HARTREE:
            U[_element(u.get('specie', ''))] = round(value, 6)
    return '+'.join(added), U


def _added_text(t):
    """The same from the text output."""
    added = ['U'] if re.search(r'Hubbard (?:projectors|\w+ parameters)|Simplified (?:LDA|DFT)\+U', t) else []
    if 'DFT-D3 Dispersion' in t:
        added.append('D3 (the text output does not say which damping, data-file-schema.xml does)')
    elif 'mbdlib' in t:  # MBD starts from the quantities of TS and prints their names too
        added.append('MBD')
    elif 'TS-vdW initialization' in t:
        added.append('TS')
    elif 'Dispersion Correction' in t:
        added.append('D2')
    U = re.findall(r'^\s+U\((\w+)-\w+\)\s*=\s*([\d.]+)', t, re.M)
    return '+'.join(added), {_element(a): float(u) for a, u in U}


def _usual_hybrid(r, fraction, screening=None):
    """QE names a hybrid after its family. With another share of exact exchange or another range it is not the one Studio knows."""
    share, reach = QE_HYBRID.get(r['functional'], (None, None))
    changed = share and fraction is not None and abs(fraction - share) > 1e-4
    if changed or reach and screening is not None and abs(screening - reach) > 1e-3:
        r['functional'] = None
        r['functional_text'] += f' with {100 * fraction:g} % exact exchange' + (
            f' and a screening of {screening:g} per Bohr' if screening else ''
        )


def qe_xml(path):
    """data-file-schema.xml, which has every number in full precision."""
    root = ET.parse(path).getroot()
    x = qe_output.read_xml(path)
    inp, out = root.find('input'), root.find('output')
    kind = (inp.findtext('control_variables/calculation') or 'scf').strip()
    r = record('Quantum ESPRESSO', path, engine='qe')
    v = root.find('general_info/creator')
    r['version'] = v.get('VERSION', '') if v is not None else ''
    from ase import Atoms

    symbols = [_element(s) for s in x['symbols']]
    r['at'] = Atoms(symbols, cell=x['cell'], positions=x['positions'], pbc=True)
    r['ecut'] = float(out.findtext('basis_set/ecutwfc')) * HARTREE
    extra, r['U'] = _added_xml(out)
    r['functional'], r['functional_text'] = qe_functional(out.findtext('dft/functional') or '?', extra)
    share, reach = (out.findtext('dft/hybrid/' + k) for k in ('exx_fraction', 'screening_parameter'))
    _usual_hybrid(r, share and float(share), reach and float(reach))
    b = out.find('band_structure')
    r['soc'] = (out.findtext('magnetization/spinorbit') or b.findtext('spinorbit') or '').strip() == 'true'
    r['spin'] = x['lsda']
    s = b.find('smearing')
    r['smearing'] = float(s.get('degauss')) * HARTREE if s is not None else 0.0
    occ = np.array([[float(v) for v in k.findtext('occupations').split()] for k in b.findall('ks_energies')])
    if x['lsda']:
        n = occ.shape[1] // 2
        occ = np.stack([occ[:, :n], occ[:, n:]])
    else:
        occ = occ[None]
    r['states'] = dict(
        {k: x[k] for k in ('e', 'kfrac', 'weights', 'fermi', 'nel', 'noncolin', 'lsda')}, occ=occ
    )
    mp = b.find('starting_k_points/monkhorst_pack')
    if mp is not None:
        r['kgrid'] = [int(mp.get(f'nk{i}')) for i in (1, 2, 3)]
    else:
        r['path'] = kind == 'bands' or is_path(x['kfrac'], x['weights'])
        r['kgrid'] = None if r['path'] else grid_of(x['kfrac'], r['at'], x['weights'])
    q = out.find('dft/hybrid/qpoint_grid')
    q = q is not None and [int(q.get(f'nqx{i}') or 1) for i in (1, 2, 3)]
    if q and r['kgrid'] and q != r['kgrid']:
        r['notes'].append(
            {
                'level': 'warn',
                'title': 'Exact exchange',
                'text': f'It was sampled at {" × ".join(map(str, q))} momenta (nqx1, nqx2, nqx3), for {" × ".join(map(str, r["kgrid"]))} k-points. '
                'Gaps are then too large, often by more than 1 eV.',
            }
        )
    if kind not in ('bands', 'nscf'):
        r['energy'] = x['energy']
        r['forces'] = x['forces'].tolist() if 'forces' in x else None
        c = out.findtext('convergence_info/scf_conv/convergence_achieved')
        r['scf_ok'] = None if c is None else c.strip() == 'true'
        if x.get('moment') is not None and x['lsda']:
            r['moment'] = x['moment']
    if kind in ('relax', 'vc-relax'):

        def vec(e):
            return np.array(e.text.split(), float)

        for step in root.findall('step') + [out]:
            st = step.find('atomic_structure')
            cell = np.array([vec(st.find('cell/' + a)) for a in ('a1', 'a2', 'a3')]) * BOHR
            pos = np.array([vec(a) for a in st.find('atomic_positions')]) * BOHR
            f = step.find('forces')
            r['frames'].append(
                {
                    'cell': cell.tolist(),
                    'pos': (pos @ np.linalg.inv(cell)).tolist(),
                    'e': float(step.findtext('total_energy/etot')) * HARTREE,
                    'fmax': float(np.linalg.norm(vec(f).reshape(-1, 3), axis=1).max()) * HARTREE / BOHR
                    if f is not None
                    else None,
                }
            )
        r['cell_relax'] = kind == 'vc-relax'
        t = inp.findtext('control_variables/forc_conv_thr')
        r['fmax'] = float(t) * HARTREE / BOHR if t else None
        c = out.findtext('convergence_info/opt_conv/convergence_achieved')
        r['converged'] = None if c is None else c.strip() == 'true'
    t = root.find('timing_info/total/wall')
    r['seconds'] = float(t.text) if t is not None else None
    return r


def _element(name):
    """'Sn1', 'Fe_up' or 'PB' -> chemical symbol."""
    from ase.data import chemical_symbols

    m = re.match(r'[A-Za-z]{1,2}', name.strip())
    s = (m[0] if m else 'X').capitalize()
    return s if s in chemical_symbols else s[:1]


def qe_out(path):
    """Text output of pw.x: scf, nscf, bands, relax or vc-relax."""
    with open(path, encoding='utf-8', errors='replace') as f:
        t = f.read()
    r = record('Quantum ESPRESSO', path, engine='qe', finished='JOB DONE' in t)

    def last(pattern, default=None, kind=float):
        m = re.findall(pattern, t)
        return kind(m[-1]) if m else default

    r['version'] = last(r'Program PWSCF v\.(\S+)', '', str)
    alat = last(r'lattice parameter \(alat\)\s*=\s*([\d.]+)')
    axes = re.search(r'crystal axes:.*\n((?:\s*a\(\d\) = \(.*\n){3})', t)
    sites = re.search(r'site n\.\s+atom\s+positions \(alat units\)\n((?:.*tau\(.*\n)+)', t)
    if not (alat and axes and sites):
        raise ImportProblem('This Quantum ESPRESSO output breaks off before the crystal is described.')
    cell = np.array(re.findall(r'-?\d+\.\d+', axes[1]), float).reshape(3, 3) * alat * BOHR
    names, pos = [], []
    for line in sites[1].splitlines():
        names.append(_element(line.split()[1]))
        pos.append([float(v) for v in re.findall(r'-?\d+\.\d+', line.split('=')[-1])[:3]])
    from ase import Atoms

    at = Atoms(names, cell=cell, positions=np.array(pos) * alat * BOHR, pbc=True)
    r['ecut'] = (
        last(r'kinetic-energy cutoff\s*=\s*([\d.]+)', None)
        and last(r'kinetic-energy cutoff\s*=\s*([\d.]+)') * RYDBERG
    )
    extra, r['U'] = _added_text(t)
    r['functional'], r['functional_text'] = qe_functional(
        last(r'Exchange-correlation= *(.+)', '?', str), extra
    )
    _usual_hybrid(r, last(r'EXX-fraction\s*=\s*([\d.]+)'))
    r['soc'] = 'with spin-orbit' in t
    noncol = r['soc'] or 'Noncollinear calculation' in t or 'Non-collinear' in t
    r['spin'] = 'SPIN UP' in t or bool(re.search(r'Starting magnetic structure', t)) and not noncol
    r['smearing'] = last(r'smearing, width \(Ry\)=\s*([\d.]+)', 0.0) * RYDBERG
    moving = 'BFGS Geometry Optimization' in t
    fixed = 'Band Structure Calculation' in t  # nscf or bands: no energy, no forces
    E = [float(v) * RYDBERG for v in re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', t)]
    if E and not fixed:
        r['energy'] = E[-1]
        r['scf_ok'] = 'convergence NOT achieved' not in t
    if moving:
        r['frames'], at = _qe_frames(t, at)
        r['cell_relax'] = 'CELL_PARAMETERS' in t
        r['converged'] = 'bfgs converged' in t if r['finished'] else False
        v = last(r'force convergence thresh\.\s*=\s*([\d.E+-]+)')
        r['fmax'] = v * RYDBERG / BOHR if v else None
    f = qe_output.last_forces(t, len(at))
    if f is not None and not fixed:
        r['forces'] = f.tolist()
    if r['spin']:
        r['moment'] = last(r'total magnetization\s+=\s+(-?[\d.]+)')
    r['at'] = at
    w = re.findall(r'PWSCF\s+:.*CPU\s+(.+?)\s*WALL', t)
    if w:
        unit = {'d': 86400, 'h': 3600, 'm': 60, 's': 1}
        r['seconds'] = sum(float(a) * unit[b] for a, b in re.findall(r'([\d.]+)\s*([dhms])', w[-1]))
    _qe_states(t, r, noncol, last)
    return r


def _qe_frames(t, at):
    """Every step of a relaxation. The geometry printed after a step belongs to the next one."""
    from ase.units import Bohr

    out = []
    cell, pos = at.cell[:].copy(), at.get_scaled_positions(wrap=False)
    for b in re.split(r'(?=\n!\s+total energy)', t)[1:]:
        f = re.findall(r'atom\s+\d+ type\s+\d+\s+force =\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)', b)[
            : len(at)
        ]
        p = re.search(r'P=\s*(-?[\d.]+)', b)
        out.append(
            {
                'cell': cell.tolist(),
                'pos': pos.tolist(),
                'e': float(re.search(r'!\s+total energy\s+=\s+(-?[\d.]+)', b)[1]) * RYDBERG,
                'fmax': float(np.linalg.norm(np.array(f, float), axis=1).max()) * RYDBERG / BOHR
                if f
                else None,
                **({'pressure_GPa': float(p[1]) / 10} if p else {}),
            }
        )
        c = re.search(
            r'CELL_PARAMETERS\s*[({]?\s*(\w+)\s*(?:=\s*([\d.]+))?\s*[)}]?\n((?:\s*(?:-?[\d.]+\s+){2}-?[\d.]+\s*\n){3})',
            b,
        )
        if c:
            scale = {'angstrom': 1.0, 'bohr': Bohr, 'alat': float(c[2] or 1) * Bohr}[c[1].lower()]
            cell = np.array(c[3].split(), float).reshape(3, 3) * scale
        a = re.search(r'ATOMIC_POSITIONS\s*[({]?\s*(\w+)\s*[)}]?\n((?:\s*[A-Za-z]\S*\s+-?[\d.]+.*\n)+)', b)
        if a:
            q = np.array([line.split()[1:4] for line in a[2].splitlines()[: len(at)]], float)
            if a[1].lower() == 'crystal':
                pos = q
            else:
                alat = re.search(r'lattice parameter \(alat\)\s*=\s*([\d.]+)', t)
                scale = {'angstrom': 1.0, 'bohr': Bohr, 'alat': float(alat[1]) * Bohr}[a[1].lower()]
                pos = q * scale @ np.linalg.inv(cell)
    at = at.copy()
    if out:  # the structure that the last energy and forces belong to
        at.set_cell(out[-1]['cell'])
        at.set_scaled_positions(out[-1]['pos'])
    return out, at


def _qe_states(t, r, noncol, last):
    """Eigenvalues printed at the end of a run. pw.x leaves them out for more than 100 k-points unless verbosity is 'high'."""
    end = max(t.rfind('End of self-consistent calculation'), t.rfind('End of band structure calculation'))
    block = t[end:] if end >= 0 else ''
    hits = list(
        re.finditer(
            r'\n\s+k =\s*(.+?)\s*\(\s*\d+ PWs\)\s+bands \(ev\):\s*\n\n((?:[ \t]*-?[\d.*][^\n]*\n)+)', block
        )
    )
    number = re.compile(r'-?\d+\.\d+')
    if not hits:
        why = (
            "Quantum ESPRESSO prints them only with verbosity = 'high' when there are many k-points. "
            'The file data-file-schema.xml in the .save folder always has them: open that one'
        )
        if r['energy'] is None:
            raise ImportProblem(f'{os.path.basename(r["file"])} holds no band energies. {why} instead.')
        if end >= 0:
            r['notes'].append(
                {
                    'level': 'info',
                    'title': 'No band energies in this file',
                    'text': f'{why} together with this output.',
                }
            )
        return
    alat = last(r'lattice parameter \(alat\)\s*=\s*([\d.]+)') * BOHR
    k = np.array([[float(v) for v in number.findall(m[1])[:3]] for m in hits]) / alat
    e = [[float(v) for v in number.findall(m[2])] for m in hits]
    n = min(map(len, e))
    e = np.array([v[:n] for v in e])
    lsda = 'SPIN UP' in block and 'SPIN DOWN' in block
    # the list at the start has more digits than the headings, but pw.x prints it only for up to 100 k-points
    intro = t.split('number of k points=')[-1].split('cryst. coord.')[0]
    listed = re.findall(r'k\(\s*\d+\) = \((.*?)\), wk =\s*([\d.]+)', intro)
    w = np.array([v[1] for v in listed], float)
    if len(listed) == len(k):
        k = np.array([[float(v) for v in number.findall(v[0])] for v in listed]) / alat
    if lsda:
        half = len(e) // 2
        e, k = np.stack([e[:half], e[half:]]), k[:half]
    else:
        e = e[None]
    w = w[: len(k)] if len(w) >= len(k) else np.ones(len(k)) / len(k)
    fermi = last(r'the Fermi energy is\s+(-?[\d.]+) ev')
    up = re.findall(r'highest occupied, lowest unoccupied level \(ev\):\s+(-?[\d.]+)\s+(-?[\d.]+)', t)
    top = last(r'highest occupied level \(ev\):\s+(-?[\d.]+)')
    if fermi is None:
        fermi = (float(up[-1][0]) + float(up[-1][1])) / 2 if up else top
    cell = r['at'].cell[:]
    x = {
        'e': e,
        'occ': None,
        'kfrac': k @ cell.T,  # k in units of 2 pi per Angstrom
        'weights': w,
        'fermi': fermi,
        'nel': last(r'number of electrons\s+=\s+([\d.]+)'),
        'noncolin': noncol,
        'lsda': lsda,
    }
    if r['cell_relax']:  # k-points are printed in units of the starting cell's lattice parameter: still right
        x['kfrac'] = np.round(x['kfrac'], 4)
    r['states'] = x
    r['spin'] = lsda
    r['path'] = is_path(x['kfrac'], w)
    if not r['path']:
        r['kgrid'] = grid_of(np.round(x['kfrac'], 4), r['at'], w)
