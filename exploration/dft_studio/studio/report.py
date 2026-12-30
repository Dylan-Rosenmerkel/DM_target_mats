"""What a paper needs to say about a run: a methods paragraph, the references behind it, and BibTeX.

Every sentence is made from the settings and results of the run itself, so it states what was done and nothing else. The text of
methods() holds references as [@key]; collect() numbers them in order of appearance, over one run or several.
"""

import glob
import math
import os
import re

from . import conduct, config, dot_levels, heat, library, own_functionals, run_pages, runner, stability
from . import methods as M
from . import structures as S
from .engines import gpaw_dots
from .files import read_json


def _aps(authors, title, volume, page, year, journal='Phys. Rev. B'):
    """Physical Review: the DOI follows from volume and page."""
    code = re.sub(r'[ .]', '', journal)
    return authors, title, journal, volume, page, year, f'10.1103/{code}.{volume}.{page}'


# key: authors ('others' for et al.), title, journal, volume, page or article number, year, DOI
WORKS = {
    'gpaw': (
        'J. J. Mortensen and others',
        'GPAW: An open Python package for electronic structure calculations',
        'J. Chem. Phys.',
        '160',
        '092503',
        2024,
        '10.1063/5.0182685',
    ),
    'ase': (
        'A. H. Larsen and others',
        'The atomic simulation environment - a Python library for working with atoms',
        'J. Phys.: Condens. Matter',
        '29',
        '273002',
        2017,
        '10.1088/1361-648X/aa680e',
    ),
    'paw': _aps('P. E. Blöchl', 'Projector augmented-wave method', '50', '17953', 1994),
    'qe2009': (
        'P. Giannozzi and others',
        'QUANTUM ESPRESSO: a modular and open-source software project for quantum simulations of materials',
        'J. Phys.: Condens. Matter',
        '21',
        '395502',
        2009,
        '10.1088/0953-8984/21/39/395502',
    ),
    'qe2017': (
        'P. Giannozzi and others',
        'Advanced capabilities for materials modelling with Quantum ESPRESSO',
        'J. Phys.: Condens. Matter',
        '29',
        '465901',
        2017,
        '10.1088/1361-648X/aa8f79',
    ),
    'abinit': (
        'X. Gonze and others',
        'The Abinit project: Impact, environment and recent developments',
        'Comput. Phys. Commun.',
        '248',
        '107042',
        2020,
        '10.1016/j.cpc.2019.107042',
    ),
    'vasp': _aps(
        'G. Kresse and J. Furthmüller',
        'Efficient iterative schemes for ab initio total-energy calculations using a plane-wave basis set',
        '54',
        '11169',
        1996,
    ),
    'vasp_paw': _aps(
        'G. Kresse and D. Joubert',
        'From ultrasoft pseudopotentials to the projector augmented-wave method',
        '59',
        '1758',
        1999,
    ),
    'oncv': _aps(
        'D. R. Hamann', 'Optimized norm-conserving Vanderbilt pseudopotentials', '88', '085117', 2013
    ),
    'dojo': (
        'M. J. van Setten and M. Giantomassi and E. Bousquet and M. J. Verstraete and D. R. Hamann and X. Gonze and G.-M. Rignanese',
        'The PseudoDojo: Training and grading a 85 element optimized norm-conserving pseudopotential table',
        'Comput. Phys. Commun.',
        '226',
        '39',
        2018,
        '10.1016/j.cpc.2018.01.012',
    ),
    'mp': _aps(
        'H. J. Monkhorst and J. D. Pack', 'Special points for Brillouin-zone integrations', '13', '5188', 1976
    ),
    'tetrahedron': _aps(
        'P. E. Blöchl and O. Jepsen and O. K. Andersen',
        'Improved tetrahedron method for Brillouin-zone integrations',
        '49',
        '16223',
        1994,
    ),
    'dudarev': _aps(
        'S. L. Dudarev and G. A. Botton and S. Y. Savrasov and C. J. Humphreys and A. P. Sutton',
        'Electron-energy-loss spectra and the structural stability of nickel oxide: An LSDA+U study',
        '57',
        '1505',
        1998,
    ),
    'spglib': (
        'A. Togo and K. Shinohara and I. Tanaka',
        'Spglib: a software library for crystal symmetry search',
        'Sci. Technol. Adv. Mater. Methods',
        '4',
        '2384822',
        2024,
        '10.1080/27660400.2024.2384822',
    ),
    'phonopy': (
        'A. Togo and I. Tanaka',
        'First principles phonon calculations in materials science',
        'Scr. Mater.',
        '108',
        '1',
        2015,
        '10.1016/j.scriptamat.2015.07.021',
    ),
    'phono3py': (
        'A. Togo and L. Chaput and T. Tadano and I. Tanaka',
        'Implementation strategies in phonopy and phono3py',
        'J. Phys. Condens. Matter',
        '35',
        '353001',
        2023,
        '10.1088/1361-648X/acd831',
    ),
    'symfc': (
        'A. Seko and A. Togo',
        'Projector-based efficient estimation of force constants',
        'Phys. Rev. B',
        '110',
        '214302',
        2024,
        '10.1103/PhysRevB.110.214302',
    ),
    'dfpt': (
        'S. Baroni and S. de Gironcoli and A. Dal Corso and P. Giannozzi',
        'Phonons and related crystal properties from density-functional perturbation theory',
        'Rev. Mod. Phys.',
        '73',
        '515',
        2001,
        '10.1103/RevModPhys.73.515',
    ),
    'birch': _aps(
        'F. Birch', 'Finite Elastic Strain of Cubic Crystals', '71', '809', 1947, journal='Phys. Rev.'
    ),
    'response': _aps(
        'J. Yan and J. J. Mortensen and K. W. Jacobsen and K. S. Thygesen',
        'Linear density response function in the projector augmented wave method: Applications to solids, surfaces, and interfaces',
        '83',
        '245122',
        2011,
    ),
    'gw': _aps(
        'F. Hüser and T. Olsen and K. S. Thygesen',
        'Quasiparticle GW calculations for solids, molecules, and two-dimensional materials',
        '87',
        '235132',
        2013,
    ),
    'migdal': (
        'S. Knapen and J. Kozaczuk and T. Lin',
        'Migdal Effect in Semiconductors',
        'Phys. Rev. Lett.',
        '127',
        '081805',
        2021,
        '10.1103/PhysRevLett.127.081805',
    ),
    'mlwf': _aps(
        'N. Marzari and D. Vanderbilt',
        'Maximally localized generalized Wannier functions for composite energy bands',
        '56',
        '12847',
        1997,
    ),
    'lopezsancho': (
        'M. P. Lopez Sancho and J. M. Lopez Sancho and J. Rubio',
        'Highly convergent schemes for the calculation of bulk and surface Green functions',
        'J. Phys. F: Met. Phys.',
        '15',
        '851',
        1985,
        '10.1088/0305-4608/15/4/009',
    ),
    'wannierhall': _aps(
        'X. Wang and J. R. Yates and I. Souza and D. Vanderbilt',
        'Ab initio calculation of the anomalous Hall conductivity by Wannier interpolation',
        '74',
        '195118',
        2006,
    ),
    'spinhall': _aps(
        'J. H. Ryoo and C.-H. Park and I. Souza',
        'Computation of intrinsic spin Hall conductivities from first principles using maximally localized Wannier functions',
        '99',
        '235113',
        2019,
    ),
    'lowdin': (
        'P.-O. Löwdin',
        'A note on the quantum-mechanical perturbation theory',
        'J. Chem. Phys.',
        '19',
        '1396',
        1951,
        '10.1063/1.1748067',
    ),
    'wannier90': (
        'G. Pizzi and others',
        'Wannier90 as a community code: new features and applications',
        'J. Phys.: Condens. Matter',
        '32',
        '165902',
        2020,
        '10.1088/1361-648X/ab51ff',
    ),
    'bader': (
        'M. Yu and D. R. Trinkle',
        'Accurate and efficient algorithm for Bader charge integration',
        'J. Chem. Phys.',
        '134',
        '064111',
        2011,
        '10.1063/1.3553716',
    ),
    'tersoff': (
        'J. Tersoff and D. R. Hamann',
        'Theory of the scanning tunneling microscope',
        'Phys. Rev. B',
        '31',
        '805',
        1985,
        '10.1103/PhysRevB.31.805',
    ),
    'redhead': (
        'P. A. Redhead',
        'Thermal desorption of gases',
        'Vacuum',
        '12',
        '203',
        1962,
        '10.1016/0042-207X(62)90978-8',
    ),
    'wulff': (
        'G. Wulff',
        'Zur Frage der Geschwindigkeit des Wachsthums und der Auflösung der Krystallflächen',
        'Z. Kristallogr.',
        '34',
        '449',
        1901,
        '10.1524/zkri.1901.34.1.449',
    ),
    'hirshfeld': (
        'F. L. Hirshfeld',
        'Bonded-atom fragments for describing molecular charge densities',
        'Theor. Chim. Acta',
        '44',
        '129',
        1977,
        '10.1007/BF00549096',
    ),
    'elf': (
        'A. D. Becke and K. E. Edgecombe',
        'A simple measure of electron localization in atomic and molecular systems',
        'J. Chem. Phys.',
        '92',
        '5397',
        1990,
        '10.1063/1.458517',
    ),
    'o2': _aps(
        'L. Wang and T. Maxisch and G. Ceder',
        'Oxidation energies of transition metal oxides within the GGA+U framework',
        '73',
        '195107',
        2006,
    ),
    'parity': _aps(
        'L. Fu and C. L. Kane', 'Topological insulators with inversion symmetry', '76', '045302', 2007
    ),
    'flow': _aps(
        'A. A. Soluyanov and D. Vanderbilt',
        'Computing topological invariants without inversion symmetry',
        '83',
        '235401',
        2011,
    ),
    'allen': _aps(
        'P. B. Allen and R. C. Dynes',
        'Transition temperature of strong-coupled superconductors reanalyzed',
        '12',
        '905',
        1975,
    ),
    'phase': (
        'T. Koretsune and R. Arita',
        'Efficient method to calculate the electron-phonon coupling constant and superconducting transition temperature',
        'Comput. Phys. Commun.',
        '220',
        '239',
        2017,
        '10.48550/arXiv.1610.09441',
    ),
    'defects': _aps(
        'S. Lany and A. Zunger',
        'Assessment of correction methods for the band-gap problem and for finite-size effects in supercell defect calculations: Case studies for ZnO and GaAs',
        '78',
        '235104',
        2008,
    ),
    'gpneb': (
        'O.-P. Koistinen and F. B. Dagbjartsdóttir and V. Ásgeirsson and A. Vehtari and H. Jónsson',
        'Nudged elastic band calculations accelerated with Gaussian process regression',
        'J. Chem. Phys.',
        '147',
        '152720',
        2017,
        '10.48550/arXiv.1706.04606',
    ),
    'neb': (
        'G. Henkelman and B. P. Uberuaga and H. Jónsson',
        'A climbing image nudged elastic band method for finding saddle points and minimum energy paths',
        'J. Chem. Phys.',
        '113',
        '9901',
        2000,
        '10.1063/1.1329672',
    ),
    'vineyard': (
        'G. H. Vineyard',
        'Frequency factors and isotope effects in solid state rate processes',
        'J. Phys. Chem. Solids',
        '3',
        '121',
        1957,
        '10.1016/0022-3697(57)90059-8',
    ),
    'bath': (
        'G. Bussi and D. Donadio and M. Parrinello',
        'Canonical sampling through velocity rescaling',
        'J. Chem. Phys.',
        '126',
        '014101',
        2007,
        '10.1063/1.2408420',
    ),
    'similar': (
        'A. P. Bartók and M. C. Payne and R. Kondor and G. Csányi',
        'Gaussian approximation potentials: The accuracy of quantum mechanics, without the electrons',
        'Phys. Rev. Lett.',
        '104',
        '136403',
        2010,
        '10.1103/PhysRevLett.104.136403',
    ),
    'onthefly': (
        'R. Jinnouchi and F. Karsai and G. Kresse',
        'On-the-fly machine learning force field generation: Application to melting points',
        'Phys. Rev. B',
        '100',
        '014105',
        2019,
        '10.1103/PhysRevB.100.014105',
    ),
}
PROGRAM = {
    'gpaw': ('GPAW', r'\|___\|_\|[^\n]*\n[^\n]*?- (\d[\w.]+)|- (\d+\.\d+\.\w+)\n', '[@gpaw,ase]'),
    'qe': ('Quantum ESPRESSO', r'Program \w+ v\.([\w.]+)', '[@qe2009,qe2017]'),
    'abinit': ('ABINIT', r'\.Version\s+([\w.]+)', '[@abinit]'),
    'builtin': ('the plane-wave program that is part of DFT Studio', r'(?!)', ''),
    'vasp': ('VASP', r'vasp\.([\w.]+)', '[@vasp,vasp_paw]'),
}
DIGITS = ('no', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten')


def version(folder, engine):
    """The version of the program as its own output states it, or ''."""
    if engine not in PROGRAM:
        return ''
    for f in (
        'gpaw.txt',
        'scf.out',
        'log',
        'OUTCAR',
        *sorted(os.path.basename(x) for x in glob.glob(folder + '/*.out')),
    ):
        path = os.path.join(folder, f)
        if not os.path.isfile(path):
            continue
        with open(path, encoding='utf-8', errors='replace') as h:
            m = re.search(PROGRAM[engine][1], h.read(4000))
        if m:
            return next(g for g in m.groups() if g)
    return ''


def _grid(n):
    return ' × '.join(str(int(v)) for v in n)


def _list(words):
    words = [str(w) for w in words]
    return words[0] if len(words) == 1 else ', '.join(words[:-1]) + ' and ' + words[-1]


def _count(n, noun, plural=None):
    return f'{DIGITS[n] if n <= 10 else n} {noun if n == 1 else plural or noun + "s"}'


def _method(job, folder):
    """Program, basis, cores."""
    p, eng = job['params'], job['engine']
    from_file = job.get('imported') or {}
    if eng not in PROGRAM:  # nothing is known about how that program works
        program = from_file.get('program')
        known = program and not program.endswith((' file', ' trajectory'))
        return f'The calculation was done with {program if known else "another program"}.'
    name, _, cite = PROGRAM[eng]
    v = version(folder, eng) or from_file.get('version')
    paw = eng in ('gpaw', 'vasp')
    how = 'the projector augmented-wave method [@paw]' if paw else 'plane waves and pseudopotentials'
    out = f'Density functional theory calculations were done with {name}{" " + v if v else ""}{" " + cite if cite else ""}, which uses {how}.'
    if p.get('ecut'):
        ry = '' if paw else f' ({p["ecut"] / 13.605693:.0f} Ry)'
        out += f' The orbitals were expanded in plane waves up to {p["ecut"]:g} eV{ry}.'
    inner = (read_json(os.path.join(folder, 'results.json')) or {}).get('datasets') if eng == 'gpaw' else None
    if inner:
        kept = _list([f'{n} electrons of {e}' for e, n in inner.items()])
        out += f' The datasets of GPAW were used, except that {kept} were treated as valence electrons, with datasets generated from the recipes of GPAW.'
    pseudo = (job.get('meta') or {}).get('pseudo_info') or {}
    if pseudo:
        files = sorted({x['file'] for x in pseudo.values() if x.get('file')})
        paths = ' '.join(str(x) for x in ((job.get('meta') or {}).get('pseudos') or {}).values()).lower()
        cite = ' [@dojo]' if 'dojo' in paths else ' [@oncv]' if 'oncv' in paths else ''
        out += f' {"Pseudopotential" if len(files) == 1 else "Pseudopotentials"}{cite}: {_list(files)}.'
    return out


def _functional_keys(i):
    """References of a functional: 'PBE+U' stands for PBE and for the +U."""
    keys = []
    for one in dict.fromkeys([i.split('+')[0], i]):
        f = M.CUSTOM if one == 'libxc' else next((x for x in M.FUNCTIONALS if x['id'] == one), None)
        if f and f.get('ref'):
            keys.append(next((k for k, w in WORKS.items() if w[-1] == f['ref'][1]), 'xc:' + one))
    return keys


def _functional(job):
    p = job['params']
    if p['functional'] == 'unknown':
        said = (job.get('imported') or {}).get('functional')
        return f'Exchange and correlation, as read from the file: {said}.' if said else ''
    f = M.functional_of(p)
    name = ' + '.join(M.custom_check(p.get('xc'))) + ' of libxc' if p['functional'] == 'libxc' else f['name']
    if f.get('own'):
        name = own_functionals.sentence(f['definition'])
    out = f'Exchange and correlation were described by {name}'
    keys = _functional_keys(p['functional'])
    if keys:
        out += f' [@{",".join(keys)}]'
    U = {e: u for e, u in (p.get('U') or {}).items() if u}
    if U and f.get('needs_U'):
        shells = [f'{u:g} eV on the {M.HUBBARD_L.get(e, "d")} shell of {e}' for e, u in U.items()]
        out += f' with an effective Hubbard U of {_list(shells)}'
    return out + '.'


def _sampling(job, metal=True):
    p = job['params']
    if job.get('molecule'):
        return 'The molecule was placed in a periodic box and sampled at the Γ point.'
    if not p.get('kpts'):
        return ''
    # Studio puts every grid on zero momentum; a file from elsewhere may have a shifted one
    centred = (
        'Γ-centred '
        if job['engine'] in ('gpaw', 'qe', 'builtin', 'abinit') and not job.get('imported')
        else ''
    )
    out = f'The Brillouin zone was sampled on a {centred}grid of {_grid(p["kpts"])} k-points [@mp]'
    if job['goal'] == 'dynamics':
        from .engines import gpaw_dynamics

        k = gpaw_dynamics.grid(p, gpaw_dynamics.repeat(job['structure'], p.get('options') or {}))
        out = f'The Brillouin zone of the repeated cell was sampled on a grid of {_grid(k)} k-points [@mp]'
    if job['engine'] == 'qe' and p.get('smearing', 0) > 0.03 or job['engine'] == 'builtin':
        kind = 'cold (Marzari-Vanderbilt)'
    else:
        kind = 'Gaussian' if job['engine'] == 'vasp' else 'Fermi-Dirac'
    if job['engine'] == 'builtin' and not metal:  # the filled bands are filled
        return out + '.'
    if job.get('imported'):  # the files say how wide, not which kind
        return out + (f' with a smearing of {p["smearing"]:g} eV.' if p.get('smearing') else '.')
    fixed = job['goal'] == 'dfpt' and ((p.get('options') or {}).get('fields', True))
    return out + (
        '.' if fixed or not p.get('smearing') else f' with {kind} smearing of {p["smearing"]:g} eV.'
    )


def _exchange(r):
    q = r.get('exchange_grid')
    return f'The exact exchange was sampled at {_grid(q)} momenta.' if q else ''


def _spin(job):
    p, out = job['params'], []
    if p.get('spin') and job['goal'] != 'magnetic':
        start = job['structure'].get('moments') or []
        kind = 'antiparallel' if start and min(start) < 0 < max(start) else 'parallel'
        out.append(
            f'The total spin was fixed at {_count(int(p["unpaired"]), "unpaired electron")}.'
            if p.get('unpaired')
            else f'The calculation was spin-polarised and started from {kind} moments.'
        )
    if p.get('soc'):
        out.append(
            'Spin-orbit coupling was added to the converged bands without further self-consistency.'
            if job['engine'] == 'gpaw'
            else 'Spin-orbit coupling was included self-consistently.'
        )
    return ' '.join(out)


def _relax(p, o, r, x, job):
    what = 'The cell and the atoms were' if p.get('relax_cell') else 'The atoms were'
    out = f'{what} relaxed' + (f' until no force exceeded {p["fmax"]:g} eV/Å' if p.get('fmax') else '')
    if not p.get('relax_cell') or job.get('imported'):
        return out + '.'
    held = S.layer_height(S.from_dict(job['structure']))
    return (
        out
        + ', keeping the symmetry of the crystal'
        + (' and the height of the empty space.' if held else '.')
    )


def _everywhere(r):
    """How the built-in engine finds the bands at all momenta."""
    b = r.get('reduced_basis')
    if not b:
        return ''
    return (
        f'The bands were computed from {b["functions"]} functions that span the exact states at {_count(b["momenta"], "momentum", "momenta")}; '
        f'the residual of the full Hamiltonian bounds the error of this step to about {b["error_meV"]:.1g} meV.'
    )


def _bands(p, o, r, x, job):
    if job['engine'] != 'builtin':
        fixed = 'The bands along lines of high symmetry were computed with the converged density held fixed.'
        return fixed if job['goal'] == 'bands' else ''
    out, f = _everywhere(r), r.get('film')
    if f:
        n = len(f['energies'])
        out += (
            f' The bands of the strained crystal were interpolated between {_count(n, "full calculation")} with a polynomial of the '
            f'Hamiltonian in a common basis of {f["functions"]} functions.'
        )
    return out


def _dos(p, o, r, x, job):
    if job['engine'] == 'qe':
        return 'The density of states was integrated with the tetrahedron method [@tetrahedron].'
    if job['engine'] == 'builtin':
        return (
            _everywhere(r)
            + f' The density of states was broadened with a Gaussian of {float(o.get("width") or 0.05):g} eV.'
        )
    return f'The density of states was broadened with a Gaussian of {float(o.get("width", 0.1)):g} eV.'


def _eos(p, o, r, x, job):
    e = r.get('eos') or {}
    n = len(e.get('V') or []) or int(o.get('npoints', 7))
    return (
        f'The total energy was computed at {_count(n, "volume")}, the lattice constant varying by '
        f'±{100 * float(o.get("range", 0.04)):g} %, and fitted with the Birch-Murnaghan equation of state [@birch].'
    )


def _optics(p, o, r, x, job):
    q = r.get('optics') or {}
    out = 'The dielectric function was computed in the random-phase approximation with local fields'
    out += ' [@response]' if job['engine'] == 'gpaw' else ''
    if q.get('mesh'):
        out += f', summed over {_grid(q["mesh"])} momenta,'
    out += f' and a broadening of {q["eta"]:g} eV' if q.get('eta') else ''
    if q.get('scissor'):
        out += f'. Empty bands were shifted up by {q["scissor"]:.2f} eV to reproduce the gap'
    more, t = '', q.get('table')
    if t:
        more = (
            f'The loss function at finite momentum, up to {t["qmax"]:.1f} Å⁻¹, was computed on a mesh of {_grid(t["mesh"])} momenta in the random-phase '
            'approximation and with the adiabatic local kernel.'
        )
    return ' '.join(x for x in (out + '.', more, _everywhere(r)) if x)


def _phonons(p, o, r, x, job):
    n = r.get('supercell') or o.get('supercell') or [2, 2, 2]
    d = float(o.get('displacement', 0.02))
    return (
        f'Force constants were obtained by displacing atoms by {d:g} Å in a {_grid(n)} supercell and processed with '
        'phonopy [@phonopy].'
    )


def _heat(p, o, r, x, job):
    q = r.get('heat') or {}
    out = f'The energy of the resting crystal was computed at {_count(len(q.get("sizes") or heat.SIZES), "size")}'
    out += f' and its vibrations at {_count(len(q.get("files") or [0, 0, 0]), "size")}. ' + _phonons(
        p, o, r, x, job
    )
    return (
        out
        + ' At every temperature the size with the lowest free energy was taken (quasi-harmonic approximation). '
        'Gr\u00fcneisen parameters follow from first-order perturbation theory of the dynamical matrix.'
    )


def _conduct(p, o, r, x, job):
    q, y = r.get('conduct') or {}, x.get('conduct') or {}
    out = _phonons(p, o, r, x, job)
    out += (
        f' Forces between three atoms up to {q.get("reach", 0):g} Å apart were fitted with symfc [@symfc] to the forces in {_count(q.get("snapshots") or 0, _grid(q.get("shaken") or [1, 1, 1]) + " supercell")} '
        f'with every atom displaced by {float(o.get("kick") or conduct.KICK):g} Å at random. '
    )
    if 'meshes' not in y:
        return out
    out += f'The linearised Boltzmann equation of the phonons with three-phonon and isotope scattering was solved with phono3py [@phono3py] on a {_grid(y["meshes"][-1])} mesh'
    if not y['exact']:
        return out + ' in the relaxation-time approximation.'
    return out + (
        f' in the relaxation-time approximation, and scaled with the ratio to the direct solution on a {_grid(y["meshes"][y["exact"] - 1])} mesh.'
        if y['exact'] < len(y['meshes'])
        else ' (direct solution).'
    )


def _elastic(p, o, r, x, job):
    d = float(o.get('strain', 0.006))
    return (
        f'The elastic constants are the slopes of the stress against strains of ±{100 * d:g} %, with the atoms relaxed '
        'at each strain. '
        + (
            'They are given for each length of the edge of the layer (stress times the height of the cell).'
            if (x.get('elastic') or {}).get('layer')
            else 'The bulk and shear moduli are averages of the Voigt and Reuss bounds.'
        )
    )


def _slab(p, o, r, x, job):
    face = ''.join(str(v) for v in (job.get('extra') or {}).get('hkl') or [])
    return (
        f'The {"(" + face + ") " if face else ""}surface was modelled by a periodic slab with vacuum. '
        + (
            ''
            if (x.get('slab') or {}).get('even', True)
            else 'Its two faces differ; a dipole layer in the vacuum lets each have its own vacuum level. '
        )
        + 'Energies are measured from the vacuum level, the band edges of the bulk placed by the average electrostatic potential.'
    )


def _stm(p, o, r, x, job):
    face = ''.join(str(v) for v in (job.get('extra') or {}).get('hkl') or [])
    s = x.get('stm') or {}
    return (
        (f'The ({face}) surface was modelled by a periodic slab with vacuum. ' if face else '')
        + ('The atoms were relaxed. ' if s.get('relaxed') else '')
        + 'Images of a scanning tunnelling microscope were computed in the approximation of Tersoff and Hamann [@tersoff]: the current is proportional to the '
        'density, at the position of the tip, of the states between the Fermi level and the bias voltage'
        + ('.' if s.get('metal', True) else '; the voltage is measured from the band edges.')
    )


def _adsorb(p, o, r, x, job):
    s, q = x.get('adsorb') or {}, (job.get('extra') or {}).get('adsorb') or {}
    if not s:
        return ''
    face = ''.join(str(v) for v in (job.get('extra') or {}).get('hkl') or [])
    what = f'the ({face}) surface, modelled by a periodic slab' if face else 'a single layer'
    n = ' × '.join(str(v) for v in q['repeat'])
    one = len(q['places'][0]['positions']) == 1
    out = (
        f'The adsorption of {"atomic " if one else ""}{s["guest"]} was studied on {what} with a {n} surface cell, in which the copies are {s["apart"]:.1f} Å apart. '
        f'{_count(len(s["places"]), "site").capitalize()} served as the start.'
    )
    if s.get('relaxed'):
        out += ' All atoms were relaxed' + (
            f' except {len(q["held"])} in the lower half of the slab, which kept their bulk positions.'
            if q['held']
            else '.'
        )
    out += (
        f' Adsorption energies are referred to the clean surface and {"a free atom" if one else "a free molecule"} in a box'
        + (', spin-polarised' if s.get('unpaired') else '')
        + (f', and in addition to half a molecule of {s["guest"]}2' if s.get('pair') else '')
        + '. A dipole layer in the vacuum separates the periodic images. Vibrations are not included.'
    )
    if s.get('leaves'):
        out += ' The desorption temperature follows from the formula of Redhead [@redhead] with an attempt frequency of 10^13 s^-1 and a heating rate of 1 K/s'
        out += f'; two atoms leave together, as {s["guest"]}2.' if s.get('together') else '.'
    return out


def _facets(p, o, r, x, job):
    s = x.get('facets') or {}
    L = s.get('faces') or []
    if not L:
        return ''
    out = (
        f'Each of the {_count(len(L), "surface")} was modelled by a periodic slab of whole crystal cells, {min(f["thickness"] for f in L):.0f} to '
        f'{max(f["thickness"] for f in L):.0f} Å thick, with {float(o.get("vacuum") or 12):g} Å of vacuum. Surface energies are referred to a bulk cell with the same '
        'orientation and the same k-points in the plane.'
    )
    out += (
        ' All atoms of the slabs were relaxed.'
        if s.get('relaxed')
        else ' The atoms were kept at their bulk positions.'
    )
    if any(not f['even'] for f in L):
        out += ' For slabs with two different sides the mean of both energies is given, and a dipole layer in the vacuum separates the periodic images.'
    if s.get('body'):
        out += ' The equilibrium shape follows from the Wulff construction [@wulff].'
    return out


def _interface(p, o, r, x, job):
    e = job.get('extra') or {}
    names = f'{e["nameA"]} and {e["nameB"]}' if e.get('nameA') else 'the two materials'
    return (
        f'The interface was modelled by a periodic superlattice of {names}. Band offsets follow from the averaged '
        'electrostatic potential on both sides and the band edges of the separate bulk crystals.'
    )


def _defect(p, o, r, x, job):
    n = len(job['structure']['atoms'])
    out = f'The defect was placed in a periodic cell of {n} atoms{", which were then relaxed" if o.get("relax") else ""}.'
    if not any(q['q'] if isinstance(q, dict) else q for q in (job.get('extra') or {}).get('charges') or []):
        return out
    return out + (
        ' Charged states were corrected for their periodic images '
        'with the screened Makov-Payne term in the form of Lany and Zunger [@defects].'
    )


def _dfpt(p, o, r, x, job):
    d = r.get('dfpt') or {}
    out = 'Vibrations were computed with density-functional perturbation theory [@dfpt]'
    out += f' on a {_grid(d["qgrid"])} grid of momenta' if d.get('qgrid') else ''
    if d.get('born'):
        out += ', with the Born charges and the electronic dielectric tensor for the splitting of longitudinal and transverse modes'
    return out + '.'


def _tc(p, o, r, x, job):
    c = r.get('coupling') or {}
    out = 'Phonons and their coupling to the electrons at the Fermi level were computed with density-functional perturbation theory [@dfpt]'
    if c.get('qgrid'):
        out += f' on a {_grid(c["qgrid"])} grid of phonon momenta and a {_grid(c["fine"])} grid for the electrons'
    out += '.'
    if c.get('phase'):
        out += (
            ' The average over the Fermi surface was corrected for the finite smearing with the number of electron pairs on a dense '
            'grid [@phase].'
        )
    return out + (
        ' The transition temperature follows from the isotropic Eliashberg equations and, for comparison, from the formula of Allen '
        'and Dynes [@allen].'
    )


def _tddft(p, o, r, x, job):
    if job['engine'] == 'qe':
        return 'The loss function at finite momentum was computed with time-dependent density-functional perturbation theory.'
    t = r.get('tddft') or {}
    kernels = [k for k in t.get('kernels') or {} if k != 'RPA']
    out = ''
    if t:
        out = (
            'The density response was computed within time-dependent density functional theory [@response], '
        )
        out += (
            f'with the kernels {_list(kernels)} and'
            if len(kernels) > 1
            else f'with the {kernels[0]} kernel and'
            if kernels
            else 'in'
        )
        out += ' the random-phase approximation' + (' for comparison' if kernels else '')
        out += f', {t["nbands"]} bands and {t["ecut"]:g} eV for local fields.' if t.get('nbands') else '.'
    if t.get('excitons'):
        out += (
            f' Excitons are solutions of the Bethe-Salpeter equation in the Tamm-Dancoff approximation with {o.get("bse_valence") or 4} filled and '
            f'{o.get("bse_conduction") or 4} empty bands'
            + (
                '; the Coulomb interaction was cut off between periodic copies of the layer'
                if t['excitons'].get('layer')
                else ''
            )
            + '.'
        )
    if r.get('casida'):
        out += ' Excitation energies and oscillator strengths of the molecule are solutions of the Casida equation.'
    return out.strip()


def _plasmon(p, o, r, x, job):
    t = r.get('tddft') or {}
    lines = (r.get('plasmon') or {}).get('lines') or []
    out = 'The density response was computed in the random-phase approximation [@response] and with the adiabatic local kernel'
    if t.get('nbands'):
        out += f', with {t["nbands"]} bands and {t["ecut"]:g} eV for local fields'
    out += '.'
    if lines:
        names = [f'⟨{a["name"]}⟩' for a in lines]  # square brackets would read like citations
        out += f' Momenta run along {_list(names)}, in steps of the k-point grid.'
    if (x.get('plasmon') or {}).get('layer'):
        return out + ' The Coulomb interaction was cut off between periodic copies of the layer.'
    return out + (
        ' The complex dielectric function was recovered from the loss with the Kramers-Kronig relation; a peak counts as a plasmon if the real '
        'part of the dielectric function passes through zero next to it. Surface and sphere follow from the long-wavelength dielectric function.'
    )


def _wannier(p, o, r, x, job):
    w = r.get('wannier') or {}
    n = w.get('num_wann')
    out = 'Maximally localised Wannier functions [@mlwf] were constructed with Wannier90 [@wannier90]'
    return out + (f': {_count(int(n), "function")} per cell.' if n else '.')


def _edges(p, o, r, x, job):
    w, e = r.get('wannier') or {}, (r.get('edges') or [{}])[0]
    out = f'The bands were turned into a tight-binding model of {w.get("num_wann", 0)} atomic orbitals per cell with Wannier90 [@wannier90]'
    if e.get('layer') is None:
        return out + '.'
    thing, piece = ('edge', 'ribbons') if e['layer'] else ('surface', 'slabs')
    return out + (
        f', kept on their atoms and as symmetric as the crystal. States at the {thing} of half a {"layer" if e["layer"] else "crystal"} follow from the Green function '
        f'of its outermost layers, found by repeated doubling [@lopezsancho]; {piece} give their bands and the share of each state on the {thing}. Atoms at the '
        f'{thing} keep their places in the crystal, and its open bonds are not saturated.'
    )


def _berry(p, o, r, x, job):
    w, b = r.get('wannier') or {}, r.get('berry') or {}
    if r.get('patches'):
        return _patches(r['patches'], b)
    out = (
        f'The bands were turned into a tight-binding model of {w.get("num_wann", 0)} atomic orbitals per cell with Wannier90 [@wannier90], kept on their '
        'atoms and as symmetric as the crystal. The Berry curvature follows from the energies and positions between these orbitals [@wannierhall]'
    )
    if not b:
        return out + '.'
    if b.get('none'):
        out += '; inversion and time reversal make it vanish at every momentum'
    out += '.'
    if b.get('spin'):
        out += ' Spins are expectation values of the Pauli matrices, taken between the same orbitals.'
    h = b.get('spin_hall')
    if h:
        out += (
            f' The spin Hall conductivity is the sum over the filled states with the spin current (s v + v s)/2 between the bands of the model [@spinhall], '
            f'on {_grid(h["grid"])} momenta.'
        )
    return out


def _patches(x, b):
    """The same from the built-in engine, which needs no orbitals."""
    first, n = x['states']
    out = (
        f'The curvature comes from the exact states at {_grid(x["grid"])} momenta ({x["momenta"]} of them distinct by symmetry). Around each of them the {n} bands nearest to '
        'the gap or the Fermi level were expanded to second order in the momentum, with all other states folded in [@lowdin]'
    )
    out += '; inversion and time reversal make it vanish at every momentum.' if b.get('none') else '.'
    if b.get('spin'):
        out += ' Spins are expectation values of the Pauli matrices.'
    if h := b.get('spin_hall'):
        out += (
            ' The spin Hall conductivity is the sum over the filled states and all empty ones with the spin current (s v + v s)/2 [@spinhall], '
            f'on {_grid(h["grid"])} momenta. The distances of the bands were averaged over a cell of that mesh; the uncertainty follows from a mesh of half the density.'
        )
    return out


def _hamiltonian(job, r):
    """The whole paragraph: nothing of the usual one applies to a model."""
    x, e = r.get('hamiltonian') or {}, (r.get('edges') or [{}])[0]
    orbitals = _count(x.get('number') or 0, 'orbital')
    base = job['extra'].get('base')
    if base:
        parent = (
            read_json(os.path.join(config.JOBS, base, 'job.json'))
            or read_json(os.path.join(config.EXAMPLES, base, 'job.json'))
            or {}
        )
        f = M.functional_of(parent['params'])['name'] if parent.get('params') else ''
        out = (
            f'The tight-binding Hamiltonian of {orbitals} per cell from an earlier run'
            if parent.get('goal') == 'hamiltonian'
            else f'The tight-binding model of {orbitals} per cell that Wannier90 [@wannier90] made from an earlier calculation'
            + (f' with the functional {f}' if f else '')
        )
        out += (
            f' ("{parent["name"]}")' if parent.get('name') else ''
        ) + f' was changed as follows: {job["title"]}. The electrons did not respond to the change.'
    else:
        out = f'The electrons were described by a tight-binding Hamiltonian of {orbitals} per cell: {job["title"]}.'
    chosen = [
        f'{v["name"]} = {o:g}'
        for k, v in _options_of(job).items()
        if isinstance(o := v['chosen'], (int, float)) and not isinstance(o, bool)
    ]
    if chosen:
        out += f' Parameters: {"; ".join(chosen)}.'
    if x.get('paired'):
        out += ' Pairing was treated in the mean field of Bogoliubov and de Gennes.'
    names = {v['name'] for v in x.get('invariants') or []}
    counted = [
        n
        for n in ('Chern number', 'Z2 number', 'Strong Z2 number')
        if n in names and not (n == 'Chern number' and x.get('reversal'))
    ]
    if counted:
        out += f' The {counted[0]} follows from the way the centres of the filled electrons move through the zone [@flow].'
    if e.get('layer') is not None:
        thing = 'edge' if e['layer'] else 'surface'
        out += f' States at an {thing}' if thing == 'edge' else f' States at a {thing}'
        out += ' come from the Green function of the outermost layers of half a crystal, found by repeated doubling [@lopezsancho].'
    b = r.get('berry') or {}
    if b and not b.get('none'):
        out += ' The Berry curvature follows from the energies and positions of the orbitals [@wannierhall].'
    if b.get('spin_hall'):
        out += (
            ' The spin Hall conductivity uses the spin current (s v + v s)/2 between the bands [@spinhall].'
        )
    return out


def _program(job, on=''):
    """What a calculation that the user added did."""
    chosen = '; '.join(f'{v["name"]}: {v["chosen"]}' for v in _options_of(job).values() if v['chosen'] != '')
    out = f'The calculation "{job["title"]}" is a program of our own{on}'
    return out + (f', with these settings: {chosen}.' if chosen else '.')


def _own(job):
    """The paragraph of the finished run, and what was made of it."""
    from . import own_calculations, result_sections

    j, r, d = own_calculations.parent(job)
    if not j:
        return _program(job, ' that works on the results of an earlier run')
    first = methods(j, r, result_sections.sections(j, r, d)['extra'], d)
    return f'{first} {_program(job, " that works on these results")}'


def _options_of(job):
    """The options of a file, each with the value of this run."""
    from . import own_calculations, own_hamiltonians

    kind = own_hamiltonians if job['goal'] == own_hamiltonians.GOAL else own_calculations
    about = kind.read(job['extra']['source'])['options']
    return {k: {**v, 'chosen': job['extra']['options'].get(k, v['value'])} for k, v in about.items()}


def _ribbon(p, o, r, x, job):
    i = (job.get('extra') or {}).get('info') or {}
    name = i.get('name') or f'({"".join(map(str, i.get("plane") or []))})'
    size = S.from_dict(job['structure']).cell.lengths()
    out = (
        f'A ribbon with {name} edges, {i.get("rows")} rows or {i.get("width", 0):.1f} \u00c5 wide, was cut out of a single layer and repeated with '
        f'periods of {size[1]:.1f} and {size[2]:.1f} \u00c5 across it and across the layer.'
    )
    if i.get('hydrogen'):
        out += ' Hydrogen saturates the cut bonds.'
    if o.get('relax', True):
        out += f' All atoms were relaxed until the largest force was below {p["fmax"]:g} eV/\u00c5, at the period of the layer.'
    if o.get('edge_moments'):
        out += ' Three arrangements were compared for these positions: moments at the two edges parallel, opposite, and none.'
    out += ' The energy of an edge is that of the ribbon less that of as much of the layer' + (
        ' and of hydrogen molecules' if i.get('hydrogen') else ''
    )
    out += ', divided by twice the period.'
    if i.get('rims') and i['rims'][0] != i['rims'][1]:
        out += ' A dipole layer in the empty space cancels the field between periodic copies.'
    return out


def _dots(p, o, r, x, job):
    i = (job.get('extra') or {}).get('info') or {}
    plan = gpaw_dots.plan(job)
    ways = {
        'orbitals': 'a double-zeta polarised basis of atomic orbitals',
        'waves': f'plane waves up to {p["ecut"]:g} eV',
    }
    out = f'A {dot_levels.NAMES.get(i.get("shape"), "")} dot {i.get("width", 0):.3g} \u00c5 wide, {i.get("core")}, was cut out of the crystal'
    if i.get('closing'):
        out += f' and its surface closed with {i["closing"]}' + (
            ', one atom on every cut bond.'
            if i.get('how') == 'bonds'
            else ', chosen so that the formal charges of all atoms add up to zero.'
        )
    else:
        out += '. Its surface was left open.'
    if i.get('film') == 'single':
        out += ' It stands alone in a periodic cell with empty space on all sides.'
    else:
        out += f' The dots form a {"simple cubic" if i["film"] == "solid" else i["film"]} lattice with {i["period"]:.2f} \u00c5 between their centres.'
    if plan['relax']:
        out += f' All atoms were relaxed until the largest force was below {p["fmax"]:g} eV/\u00c5, with {ways[plan["relax"]]}.'
    out += f' Levels and the gap of the crystal were calculated with {ways[plan["levels"]]}. The two were lined up through the electrostatic potential at the atoms without cut bonds.'
    if i.get('film') == 'single':
        out += (
            ' Absorption is that of independent electrons, from the dipoles between filled and empty levels.'
        )
    return out


def _gw(p, o, r, x, job):
    g = r.get('gw') or {}
    out = (
        'Quasiparticle energies were computed in one-shot GW (G0W0) on top of these orbitals [@gw], with '
        + (
            'the full frequency dependence of the screening'
            if o.get('frequencies') == 'full'
            else 'a plasmon-pole model'
        )
    )
    if g.get('ecut'):
        out += f' and plane waves up to {g["ecut"]:g} eV for the screening'
        if g.get('extrapolated'):
            out += ', extrapolated to infinite cutoff from three cutoffs'
    return out + '.'


def _migdal(p, o, r, x, job):
    m = r.get('migdal') or {}
    out = (
        'The probability of the Migdal effect was computed to first order in the velocity of the recoiling ion [@migdal], from the matrix '
        'elements of the gradient of its potential, screened in the random-phase approximation and evaluated with the all-electron partial '
        'waves of the PAW method, instead of the published sum over independent momenta'
    )
    if m.get('bands'):
        out += f'. {m["bands"]} bands and plane waves up to {m["screen"]:g} 1/A entered the screening'
        if m['scissor'] > 0:
            out += f'; the empty bands were shifted by {m["scissor"]:.2f} eV'
    return out + '.'


def _transport(p, o, r, x, job):
    t = r.get('transport') or {}
    out = 'Conductivity, Seebeck coefficient and masses follow from the linearised Boltzmann equation in the relaxation-time approximation'
    if t:
        mesh = f'on a mesh of {_grid(t["mesh"])} points that was refined near the {"Fermi level" if t["metal"] else "band edges"}'
        if job['engine'] == 'builtin':
            out += f'. {_everywhere(r)} Energies and velocities were taken from them {mesh}'
        else:
            out += (
                f'. The energies and velocities between the k-points of the electron cycle were computed with the Hamiltonian in the basis of {t["bands"]} states of the nearest '
                f'k-point (k.p method with the projectors of the PAW method at every momentum), {mesh}'
            )
        if t['soc']:
            out += ', with spin-orbit coupling'
        y = x.get('transport') or {}
        if y.get('gap_origin') == 'measured':
            out += f'. The number of carriers uses the measured gap of {y["gap"]:.2f} eV'
    return out + '.'


def _barrier(p, o, r, x, job):
    b, e = r.get('barrier') or {}, job.get('extra') or {}
    n = len(b['s']) - 2 if b.get('s') else 5
    out = (
        f'The lowest path between the two relaxed ends was found with the climbing-image nudged elastic band method [@neb] with {_count(n, "picture")} between them, '
        f'in a cell of {len(job["structure"]["atoms"])} atoms'
    )
    if e.get('charge'):
        out += f' with the charge {e["charge"]:+d} e'
    out += '.'
    if b.get('learned'):
        out += (
            f' The forces of the search were learned on the way from {b["learned"]["calls"]} DFT calculations [@similar,gpneb]; '
            'the ends and the pass were converged with the forces of DFT itself.'
        )
    if b.get('dense'):
        out += f' The energies of the start, the pass and the end were then computed again on a grid of {_grid(b["dense"]["kpts"])} k-points.'
    v = x.get('barrier') or {}
    if v.get('how') == 'computed':
        out += ' The attempt frequency follows from the vibrations of the moving atom at the start and on the pass, with all other atoms held still [@vineyard].'
    elif v:
        out += f' The rate assumes {v["tries"]:.1g} attempts per second.'
    return out


def _dynamics(p, o, r, x, job):
    m = r.get('md') or {}
    if not m:
        return 'The motion of the atoms was followed with molecular dynamics.'
    time_ = max(0, m['done'] - m['settle']) * m['step_fs'] / 1000
    out = (
        f'Molecular dynamics of {m["atoms"]} atoms ({_grid(m["repeat"])} cells) with a time step of {m["step_fs"]:g} fs. '
        f'After {m["settle"] * m["step_fs"] / 1000:g} ps of warm-up, averages were taken over {time_:.1f} ps '
        + (
            f'at {m["temperature"]:g} K with a stochastic velocity-rescaling thermostat [@bath].'
            if m['thermostat']
            else 'at constant energy.'
        )
    )
    if m['learned']:
        out += (
            f' The forces were learned during the run with a sparse Gaussian process on rotation-invariant descriptions of the surroundings of each atom [@similar,onthefly]; '
            f'DFT was called for {m["calls"]} of {m["done"]} steps, whenever an atom met unfamiliar surroundings.'
        )
        c = m.get('confirmed')
        if c:
            error = math.sqrt(sum(q[2] ** 2 for q in c) / len(c))
            size = math.sqrt(sum(q[3] ** 2 for q in c) / len(c))
            out += (
                f' On {len(c)} arrangements computed with DFT afterwards, the learned forces have a root-mean-square error of {error:.3f} eV/Å, '
                f'{100 * error / size:.1f} % of the size of the forces.'
            )
    if r.get('phonons_from') == 'learned':
        out += (
            f' Phonons and the thermal motion with zero-point energy were estimated from the learned forces on displaced atoms in the same '
            f'{_grid(m["repeat"])} cell with phonopy [@phonopy].'
        )
    return out


def _topology(p, o, r, x, job):
    t = r.get('topology') or {}
    ways = []
    if t.get('points'):
        ways.append('the parities of the filled bands at the time-reversal invariant momenta [@parity]')
    if t.get('planes'):
        ways.append('the flow of the Wannier charge centres [@flow]')
    return f'The Z2 invariants were determined from {_list(ways) if ways else "the filled bands"}, with spin-orbit coupling.'


def _magnetic(p, o, r, x, job):
    m = x.get('magnetic') or {}
    n = len(m.get('names') or [])
    out = (
        f'{_count(n, "collinear arrangement").capitalize()} of the moments {"was" if n == 1 else "were"} compared'
        if n
        else 'Collinear arrangements of the moments were compared'
    )
    out += ', each with the ferromagnet in the same cell and with the same k-points.'
    J = (m.get('exchange') or {}).get('J') or []
    if J:
        out += (
            f' The energies were mapped onto a Heisenberg model with couplings to {_count(len(J), "shell")} of neighbours, solved in the mean-field '
            'and the spherical approximation for the ordering temperature and in linear spin-wave theory for the magnons.'
        )
    if m.get('axis'):
        out += ' The preferred axis includes spin-orbit coupling, added to the converged bands, and the dipole field of the moments.'
    return out


def _stability(p, o, r, x, job):
    s = x.get('stability') or {}
    L = s.get('phases') or []
    n = sum(y['role'] == 'competitor' for y in L)
    out = 'The formation energy is the total energy against the elements in their standard forms'
    if n:
        out += f', and the energy above the convex hull includes {_count(n, "competing compound")}'
    out += ', all with the same functional and cutoff and a comparable density of k-points. '
    out += (
        'The atoms were relaxed in cells of the measured size.'
        if o.get('relax')
        else 'Crystals were kept at their measured structures; free molecules were relaxed.'
    )
    if s.get('corrected'):
        out += f' The corrected value raises the energy of O2 by {stability.O2_CORRECTION} eV [@o2].'
    return out + ' Vibrations are not included.'


SAY = {
    'relax': _relax,
    'scf': _bands,
    'bands': _bands,
    'dos': _dos,
    'eos': _eos,
    'optics': _optics,
    'phonons': _phonons,
    'heat': _heat,
    'conduct': _conduct,
    'elastic': _elastic,
    'slab': _slab,
    'interface': _interface,
    'facets': _facets,
    'stm': _stm,
    'adsorb': _adsorb,
    'defect': _defect,
    'dfpt': _dfpt,
    'tc': _tc,
    'tddft': _tddft,
    'plasmon': _plasmon,
    'wannier': _wannier,
    'edges': _edges,
    'berry': _berry,
    'ribbon': _ribbon,
    'dots': _dots,
    'gw': _gw,
    'topology': _topology,
    'transport': _transport,
    'barrier': _barrier,
    'dynamics': _dynamics,
    'magnetic': _magnetic,
    'stability': _stability,
    'migdal': _migdal,
    'converge': lambda *a: (
        'The cutoff and the k-point grid were varied one at a time until energy and gap no longer changed.'
    ),
}


def _structure(job):
    """Where the structure came from, as far as the run knows."""
    try:
        m = library.get(job.get('material_id') or '')
    except (KeyError, ValueError):
        m = {}
    at = S.from_dict(job['structure'])
    if job.get('molecule'):
        return ''
    info = S.analyse(at) if len(at) < 300 else {}
    out = f'The cell holds {_count(len(at), "atom")}'
    if info.get('sg_symbol'):
        out += f' (space group {info["sg_symbol"]}, determined with spglib [@spglib])'
    return out + (
        f'. Structure: {m["ref"].rstrip(".")}.' if isinstance(m.get('ref'), str) and m['ref'] else '.'
    )


def _fermi(r):
    return (
        f'The Fermi surface was cut from the energies on the {_grid(r["fermi"]["grid"])} grid after cubic spline interpolation to a denser one, '
        'with the Fermi level placed so that it encloses all electrons; Fermi velocities and plasma frequencies are integrals over it.'
    )


def _charges(folder):
    """Only for a run whose bonds and charges somebody has looked at."""
    C = read_json(os.path.join(folder, 'charges.json')) if folder else None
    if not C:
        return ''
    out = (
        'Charges of the atoms are the electrons of the free atom minus those in its Bader volume; the borders were found from the valence density '
        'plus the inner shells of free atoms and integrated with the method of Yu and Trinkle [@bader]. '
        'Hirshfeld charges share the density in the ratio of the free atoms [@hirshfeld].'
    )
    if any('elf' in b for b in C['bonds']):
        out += ' Bonds were judged by the electron localisation function where two atoms meet [@elf].'
    return out


def methods(job, r, extra, folder):
    """The paragraph, with references as [@key]. A functional that WORKS does not list has the key 'xc:' + its id."""
    p = job['params']
    if job['goal'] == 'hamiltonian':
        return _hamiltonian(job, r)
    if job['engine'] == 'own':
        return _own(job)
    say = SAY.get(job['goal'])
    parts = [
        _method(job, folder),
        _functional(job),
        _sampling(job, (r.get('gap') or {}).get('metal')),
        _exchange(r),
        _spin(job),
        _structure(job),
        say(p, p.get('options') or {}, r, extra, job) if say else '',
        _fermi(r) if extra.get('fermi') else '',
        _charges(folder),
        _program(job) if job['goal'].startswith('own_') else '',
    ]
    return ' '.join(x for x in parts if x)


def _work(key):
    """{text, doi, bib} of one reference."""
    if key.startswith('xc:'):
        text, doi = (M.get(M.FUNCTIONALS, key[3:]) if key[3:] != 'libxc' else M.CUSTOM)['ref']
        label = 'functional-' + re.sub(r'[^A-Za-z0-9]+', '-', key[3:]).strip('-').lower()
        return {
            'text': text,
            'doi': doi or '',
            'bib': f'@misc{{{label},\n  note = {{{text}}},\n  doi = {{{doi or ""}}}\n}}',
        }
    authors, title, journal, volume, page, year, doi = WORKS[key]
    names = [a.strip() for a in authors.split(' and ')]
    if names[-1] == 'others':
        who = names[0] + ' et al.'
    else:
        who = names[0] + ' et al.' if len(names) > 3 else _list(names)
    bib = '\n'.join(
        [
            f'@article{{{key},',
            f'  author = {{{authors}}},',
            f'  title = {{{{{title}}}}},',
            f'  journal = {{{journal}}},',
            f'  volume = {{{volume}}},',
            f'  pages = {{{page}}},',
            f'  year = {{{year}}},',
            f'  doi = {{{doi}}}',
            '}',
        ]
    )
    return {'text': f'{who}, {journal} {volume}, {page} ({year})', 'doi': doi, 'bib': bib}


def number(texts):
    """Replace [@a,b] by [1, 2], counting over all texts. -> (texts, keys in order)"""
    keys = []

    def one(m):
        for k in m[1].split(','):
            if k not in keys:
                keys.append(k)
        return '[' + ', '.join(str(n) for n in sorted(keys.index(k) + 1 for k in m[1].split(','))) + ']'

    return [re.sub(r'\[@([^\]]+)\]', one, t) for t in texts], keys


def collect(ids):
    """The report of one run or several: {runs: [{id, methods}], references: [{text, doi}], bibtex}."""
    found = [run_pages.results(i) for i in ids]
    texts = [
        methods(d['job'], d['results'], d.get('extra') or {}, runner.folder(d['job']['id'])) for d in found
    ]
    texts, keys = number(texts)
    works = [_work(k) for k in keys]
    return {
        'runs': [{'id': d['job']['id'], 'methods': t} for d, t in zip(found, texts)],
        'references': [{'text': w['text'], 'doi': w['doi']} for w in works],
        'bibtex': '\n\n'.join(w['bib'] for w in works) + '\n',
    }
