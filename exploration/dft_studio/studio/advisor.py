"""Recommends settings for a structure and a goal, each with its reason, and warns about combinations that give wrong physics."""

import math

import numpy as np
from ase.data import atomic_numbers

from . import config
from . import methods as M
from . import structures as S

QUALITY = {  # k spacing (1/A, including 2 pi), plane-wave cutoff (eV) for PAW (GPAW) and norm-conserving (QE, ABINIT)
    'quick': {
        'name': 'Quick look',
        'dk': 0.35,
        'paw': 350,
        'nc': 680,
        'conv': 1e-6,
        'fmax': 0.05,
        'note': 'Rough shapes, and a check that everything works. Not for numbers.',
    },
    'standard': {
        'name': 'Standard',
        'dk': 0.20,
        'paw': 500,
        'nc': 1088,
        'conv': 1e-8,
        'fmax': 0.02,
        'note': 'Good enough for most conclusions, once a convergence test agrees.',
    },
    'tight': {
        'name': 'Tight',
        'dk': 0.12,
        'paw': 700,
        'nc': 1224,
        'conv': 1e-10,
        'fmax': 0.005,
        'note': 'Publication settings: stress, small energy differences, narrow gaps.',
    },
}
NARROW = 0.5  # eV
PAW = ('gpaw', 'vasp')  # these need a lower cutoff than the norm-conserving pseudopotentials of the others
PERTURBABLE = (
    'LDA',
    'PBE',
    'PBEsol',
    'WC',
    'revPBE',
    'PW91',
    'BLYP',
)  # functionals with second derivatives in ph.x
HEAVY = ('Pb', 'Bi', 'Tl', 'Hg', 'Po')


def kgrid(cell, dk, flat=None):
    """Points per direction so that the spacing along each reciprocal vector is at most dk (1/A, with 2 pi). flat: axis with vacuum."""
    b = 2 * np.pi * np.linalg.norm(np.linalg.inv(np.asarray(cell)), axis=0)
    n = [max(1, int(math.ceil(x / dk - 1e-6))) for x in b]
    if flat is not None:
        n[flat] = 1
    return n


def spacing_factor(kind, metal, goal):
    """How much wider than for a plain ground state of a semiconductor the k-point spacing may be, or how much narrower it must be.

    Forces on displaced atoms: 1.4 times the spacing keeps them within 0.1 % in Si and GaAs. In Al the error is 3 % already at the usual
    spacing of a metal, so metals get no such discount (speed/force_grid.py).
    """
    x = 0.7 if metal else 1.6 if kind in ('molecular', 'porous') else 1.0
    if goal in ('phonons', 'defect') and not metal:
        x *= 1.4
    return x * {'dos': 0.6, 'optics': 0.75, 'tddft': 0.75}.get(goal, 1)


NONMETAL = {
    'H',
    'He',
    'C',
    'N',
    'O',
    'F',
    'Ne',
    'S',
    'P',
    'Cl',
    'Ar',
    'Se',
    'Br',
    'Kr',
    'I',
    'Xe',
    'B',
    'Si',
    'Ge',
    'As',
}


def character(at, slab=False):
    """'molecule' (alone in a box), 'molecular' (crystal of separate molecules or chains), 'layered', 'porous' or 'solid', plus the layer gap."""
    from . import tools as T

    if slab or len(at) > 600:
        return 'solid', None
    fill = float(np.sum(4 / 3 * math.pi * T.vdw(at.get_chemical_symbols()) ** 3)) / at.get_volume()
    d = S.bonded_units(at)
    els = set(at.get_chemical_symbols())
    if d == [0] and fill < 0.35:
        return 'molecule', None
    if max(d) <= 1 and els <= NONMETAL:
        return 'molecular', None
    g = S.layered(at) if len(at) > 1 else None
    if g and g < 8:
        return 'layered', g
    return ('porous' if fill < POROUS_FILL and len(at) > 12 else 'solid'), None


POROUS_FILL = 1.25  # sum of van der Waals spheres / cell volume (overlaps counted twice): frameworks lie below, dense solids at 1.5 to 3


def advise(at, goal='scf', quality='standard', gap=None, slab=False, computed=False):
    """-> {params, cutoffs: {engine: eV}, reasons: [{key, text}], functionals: {id: {fit, why}}, ...}."""
    els = sorted(set(at.get_chemical_symbols()))
    Z = max(atomic_numbers[e] for e in els)
    q = QUALITY[quality]
    metal = gap is not None and gap < 1e-3
    narrow = gap is not None and 1e-3 <= gap < NARROW
    kind, layer = character(at, slab)
    vdw = {
        'layered': f'Layered crystal (empty gap of {layer} A between layers): PBE misses the attraction between the layers, so use a van der Waals functional.',
        'molecular': 'Separate molecules held together by weak forces. Plain PBE lets such crystals fall apart, so a van der Waals term is needed.',
        'porous': 'Open framework: large parts of the walls only touch through weak forces, so include a van der Waals term.',
    }.get(kind)
    mag = [e for e in els if e in ('Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Eu', 'Gd', 'Er')]
    localized = [e for e in mag if set(els) & {'O', 'F', 'Cl', 'S', 'N'}]
    R = []

    def say(k, t):
        return R.append({'key': k, 'text': t})

    # functional
    if goal in ('scf', 'bands', 'dos'):
        if localized:
            f = 'PBE+U'
            say(
                'functional',
                f'{", ".join(localized)} with {"/".join(sorted(set(els) & {"O", "F", "Cl", "S", "N"}))}: localised d or f electrons. Plain PBE often makes these metallic, so PBE+U is the usual first step.',
            )
        else:
            f = 'PBE'
            say(
                'functional',
                'PBE for the first look and for band shapes. Then repeat the ground state with TB09 or HSE06 for the size of the gap.',
            )
    elif goal in ('relax', 'eos', 'phonons', 'elastic'):
        if vdw:
            f = 'vdW-DF-cx' if kind == 'layered' else 'PBE+D3'
            say('functional', vdw)
        elif kind == 'molecule':
            f = 'PBE'
            say('functional', 'A single molecule: PBE bond lengths are good to about 0.01 A.')
        else:
            f = 'PBEsol'
            say(
                'functional',
                "PBEsol gives the best lattice constants per unit of computer time in this project's tests (Si +0.14 %, GaAs +0.13 %), and good lattices give good vibrations and stiffness.",
            )
    elif goal == 'optics':
        f = 'TB09'
        say(
            'functional',
            'TB09 opens the gap to a realistic value, so the absorption starts at the right energy.',
        )
        if kind == 'molecule':
            f = 'PBE'
            R.pop()
            say(
                'functional',
                'TB09 has no meaning with empty space around the molecule, so PBE is used. The gap comes out too small.',
            )
    elif goal == 'tddft':
        f = 'PBE'
        say(
            'functional',
            'PBE orbitals with the matching local kernel. The excitation energies of molecules then come out within a few tenths of an eV.'
            if kind == 'molecule'
            else 'PBE orbitals; give the true gap in the options and Studio shifts the empty bands to match it before the response is computed.',
        )
    elif goal == 'wannier':
        f = 'PBE'
        say('functional', 'The shape of the orbitals hardly depends on the functional, so PBE is enough.')
    elif goal == 'dfpt':
        f = 'PBE' if vdw else 'PBEsol'
        say(
            'functional',
            'Plain PBE: perturbation theory here has no van der Waals term. Keep the measured cell, or use the Phonons goal, which includes one.'
            if vdw
            else 'PBEsol gives the best lattice constants for its cost, and vibrations follow the lattice.',
        )
    elif goal in ('slab', 'interface'):
        f = 'PBE'
        say(
            'functional',
            'PBE is reliable for the electrostatic line-up. Correct the band edges afterwards with HSE06 on the bulk crystals, which is far cheaper than a hybrid slab.',
        )
    elif goal == 'defect':
        f = 'PBE'
        say(
            'functional',
            'PBE for the first map of the levels. Its gap is too small, so levels may sit too close to the band edges; confirm deep levels with HSE06.',
        )
    else:
        f = 'PBE'
        say(
            'functional',
            'Converge cutoff and k-points with PBE. The same settings then carry over to the more expensive functionals (check meta-GGAs once more).',
        )
    dk = q['dk'] * spacing_factor(kind, metal, goal)
    if kind == 'molecule':
        say('kpts', 'One molecule in a box: a single k-point is exact, because nothing repeats.')
    elif metal:
        say('kpts', 'Metal or semimetal: the Fermi surface needs a denser k-point grid.')
    elif narrow:
        dk *= 0.8
        say(
            'kpts',
            f'Narrow gap ({gap:g} eV): bands curve sharply near the edges, so the grid is denser than usual.',
        )
    elif kind in ('molecular', 'porous'):
        say(
            'kpts', 'Molecules or a large framework: the bands are nearly flat, so fewer k-points are enough.'
        )
    else:
        say(
            'kpts',
            f'Spacing of at most {dk:.2g} per Angstrom between k-points, along every direction of the reciprocal cell.',
        )
    if goal == 'dos':
        say('kpts', 'Densities of states need more k-points than energies do.')
    k = [1, 1, 1] if kind == 'molecule' else kgrid(at.cell[:], dk, 2 if slab else None)
    if goal in ('optics', 'tddft') and kind != 'molecule':
        k = [n + n % 2 for n in k]
    e = q['paw']
    if goal in ('eos', 'elastic') or (goal == 'relax' and quality != 'quick'):
        e = max(e, 600 if quality != 'quick' else 450)
        say(
            'ecut',
            'Stress and volumes need a higher cutoff than energies do (otherwise the cell shrinks artificially).',
        )
    soc = Z >= 49 and goal in ('scf', 'bands')
    if Z >= 49:
        h = [x for x in els if atomic_numbers[x] >= 49]
        say(
            'soc',
            f'{", ".join(h)}: spin-orbit coupling shifts the band edges by roughly 0.1 eV or more.'
            + ('' if soc else ' It is not included for this goal; add it to the final band edges.'),
        )
    engine = 'gpaw'
    if goal == 'dfpt':
        engine = 'qe'
        say(
            'engine',
            'Quantum ESPRESSO: its ph.x computes the response to fields and displacements directly. It needs one pseudopotential file per element.',
        )
    elif soc and [x for x in els if x in HEAVY]:
        say(
            'engine',
            'GPAW with the ZORA form of spin-orbit coupling. For an element this heavy, confirm the gap once with Quantum ESPRESSO, which treats it self-consistently.',
        )
    else:
        say('engine', 'GPAW: every element is included, and it can answer every question here.')
    if mag:
        say(
            'spin',
            f'{", ".join(mag)} can carry a magnetic moment. The run starts from a ferromagnetic guess; other orders need a larger cell.',
        )
    w = 0.1 if metal else 0.01 if (gap or 0) > NARROW or kind in ('molecule', 'molecular') else 0.02
    say(
        'smearing',
        M.SMEARING_HELP
        + (' Metal: 0.1 eV.' if metal else ' Kept small here so that it does not blur the gap.'),
    )
    ratio = {}
    for r in M.FUNCTIONALS:
        fit, why = 'ok', r['short']
        if r.get('no_energy') and goal in M.NEEDS_ENERGY:
            fit, why = (
                'no',
                'Has no total energy or forces (or no meaning with vacuum), so it cannot be used for this goal.',
            )
        elif r.get('hybrid') and goal in (
            'bands',
            'dos',
            'optics',
            'interface',
            'eos',
            'relax',
            'slab',
            'phonons',
            'elastic',
        ):
            fit, why = (
                'no',
                'Hybrids are offered for the "Ground state and gap" and "Defect" goals here. Band lines and slabs would need a separate, much more expensive route.',
            )
        elif r['id'] in ('TB09',) and goal in ('bands', 'dos'):
            fit, why = (
                'no',
                'A band line at fixed density silently loses this potential. Use "Ground state and gap", which reads the gap from the SCF grid.',
            )
        elif goal == 'dfpt' and r['id'] not in PERTURBABLE:
            fit, why = 'no', 'Perturbation theory is only set up for plain LDA and GGA functionals.'
        elif goal in ('tddft', 'wannier') and (
            r.get('hybrid') or r['id'] in ('TB09', 'GLLB-SC') and goal == 'wannier'
        ):
            fit, why = (
                'no',
                'The later steps of this goal start from a fixed density, which this functional does not allow.',
            )
        elif r['id'] == f:
            fit, why = 'best', next(x['text'] for x in R if x['key'] == 'functional')
        elif r['id'] in ('HSE06', 'TB09', 'GLLB-SC') and goal == 'scf':
            fit, why = 'good', 'Good choice for the size of the gap.'
        elif r['id'] == 'HSE06' and goal == 'defect':
            fit, why = 'good', 'The standard for final defect levels. Expect 50 to 100 times the PBE time.'
        elif (
            (
                vdw
                and goal in ('relax', 'eos', 'phonons', 'elastic')
                and (
                    r.get('disp') or r['id'].startswith(('vdW', 'optB', 'rev-vdW', 'BEEF', 'SCAN+rVV', 'rVV'))
                )
            )
            or r['id'] == 'r2SCAN'
            and goal in ('relax', 'eos', 'bands', 'scf', 'phonons', 'elastic')
        ):
            fit = 'good'
        elif r.get('needs_U') and not mag and not set(els) & set(M.HUBBARD_L):
            fit, why = 'no', 'No d- or f-element here that would need a Hubbard U.'
        elif r.get('hybrid') and metal:
            fit, why = 'avoid', 'Exact exchange is wrong for metals.'
        elif vdw and goal in ('relax', 'eos', 'phonons', 'elastic') and r['id'] in ('PBE', 'LDA', 'PBEsol'):
            fit, why = (
                'avoid',
                'No van der Waals attraction: the distance between layers or molecules will be wrong, or right by accident.',
            )
        ratio[r['id']] = {'fit': fit, 'why': why}
    cutoffs = {x: e if x in PAW else q['nc'] for x in ('gpaw', 'vasp', 'qe', 'abinit')}
    p = {
        'functional': f,
        'engine': engine,
        'quality': quality,
        'ecut': cutoffs[engine],
        'kpts': k,
        'smearing': w,
        'conv': q['conv'],
        'fmax': q['fmax'],
        'soc': bool(soc),
        'spin': bool(mag),
        'U': {x: M.HUBBARD_U[x] for x in localized} if f == 'PBE+U' else {},
        'relax_cell': bool(computed) and kind != 'molecule' if goal == 'relax' else False,
    }
    return {
        'params': p,
        'cutoffs': cutoffs,
        'reasons': R,
        'functionals': ratio,
        'layer_gap': layer,
        'character': kind,
        'quality': {k_: {'name': v['name'], 'note': v['note']} for k_, v in QUALITY.items()},
    }


def physics(gap_eV, density=None):
    """Dark-matter numbers that follow from the gap alone. Halo: v_E 232 + v_esc 544 km/s, as in src/dmtargets/constants.py."""
    if not gap_eV or gap_eV <= 0:
        return None
    v = (232.0 + 544.0) / 299792.458
    return {
        'gap_eV': gap_eV,
        'm_min_scatter_keV': 2 * gap_eV / v**2 / 1e3,
        'm_min_absorb_eV': gap_eV,
        'T_floor_K': gap_eV / (125 * 8.617333e-5),
        'below_si': gap_eV < 1.17,
    }


def validate(at, p, goal):
    """Problems with a chosen parameter set: [{level: error|warn, text}]. Errors block launching."""
    out = []

    def E(t):
        return out.append({'level': 'error', 'text': t})

    def W(t):
        return out.append({'level': 'warn', 'text': t})

    try:
        f, en = M.functional(p['functional']), M.get(M.ENGINES, p['engine'])
    except KeyError as e:
        E(f'unknown functional or engine {e}')
        return out
    if f['id'] not in en['functionals']:
        E(f'{f["name"]} is not available with {en["name"]} in Studio.')
    if goal not in en['goals']:
        E(f'{en["name"]} does not support this goal in Studio.')
    if f['id'] == 'libxc':
        try:
            M.custom_check(p.get('xc'))
        except ValueError as e:
            E(f'{e}'[:1].upper() + f'{e}'[1:] + '.')
    adv = advise(at, goal, slab=goal == 'slab')['functionals'].get(f['id'], {'fit': 'ok', 'why': ''})
    if adv['fit'] == 'no':
        E(f'{f["name"]}: {adv["why"]}')
    elif adv['fit'] == 'avoid':
        W(f'{f["name"]}: {adv["why"]}')
    if (
        en['id'] == 'qe'
        and f['id'] in M.NEEDS_LIBXC
        and config.qe_bin()
        and not config.qe_has_libxc(config.qe_bin())
    ):
        E(
            f'{f["name"]} needs a Quantum ESPRESSO built with libxc; the one found here has none. Use GPAW, or point Settings to another build.'
        )
    if p.get('soc') and f['id'] in ('r2SCAN', 'TB09') and en['id'] == 'qe':
        E(
            'Quantum ESPRESSO cannot combine spin-orbit coupling with a meta-GGA. Use GPAW, or switch spin-orbit off.'
        )
    o = p.get('options') or {}
    kernels = o.get('kernels') or []
    kind = character(at, goal == 'slab')[0]
    if goal == 'tddft':
        if (
            en['id'] == 'gpaw'
            and any(k in ('LR', 'Bootstrap', 'BSE') for k in kernels)
            and kind != 'molecule'
            and not (o.get('scissor') or o.get('gap_target'))
        ):
            W(
                'The kernels with electron-hole attraction need a corrected gap. Give the true gap in the options; without it the spectrum comes out too low.'
            )
        if kind == 'molecule' and any(k in ('LR', 'Bootstrap', 'BSE') for k in kernels):
            W(
                'For a single molecule only RPA and ALDA are computed; the other kernels are made for crystals.'
            )
        if 'BSE' in kernels and len(at) > 12:
            W(
                f'The Bethe-Salpeter equation grows with the sixth power of the size: {len(at)} atoms may need days and tens of GB.'
            )
        if p.get('spin'):
            E('Spin polarisation is not supported for this goal.')
        if en['id'] == 'qe' and kind == 'molecule':
            E('For a single molecule use GPAW: it removes the interaction between the periodic copies.')
    if goal == 'dfpt':
        if p.get('spin'):
            E('Spin polarisation is not supported for this goal in Studio.')
        if o.get('fields', True) and any(
            int(v) * n > 60 for v, n in zip(o.get('qgrid') or [1], p.get('kpts') or [1])
        ):
            W('Momentum grid times k-point grid is very dense: the run may take days.')
    if goal == 'wannier':
        if p.get('spin'):
            E('Wannier functions of magnetic crystals are not set up in Studio.')
        if p.get('soc') and en['id'] != 'qe':
            E('Wannier functions with spin-orbit coupling need Quantum ESPRESSO here.')
        if not config.wannier90():
            W(
                'wannier90.x was not found on this computer. Install it (conda install -c conda-forge wannier90) or download the inputs and run them elsewhere.'
            )
    if p.get('soc') and goal not in ('scf', 'bands') and not (goal == 'wannier' and en['id'] == 'qe'):
        W(
            'Spin-orbit coupling is only applied to the band energies of "Ground state" and "Band structure" runs. This goal ignores it.'
        )
    if p.get('soc') and en['id'] == 'abinit':
        E('Spin-orbit coupling is not set up for ABINIT in Studio. Use GPAW or Quantum ESPRESSO.')
    if p.get('soc') and p.get('spin'):
        E('Spin-orbit coupling together with magnetism is not supported in Studio yet. Run them separately.')
    rare = sorted(set(at.get_chemical_symbols()) & M.LANTHANIDES)
    if en['id'] == 'gpaw' and f['id'] == 'GLLB-SC' and rare:
        E(f'GPAW has no GLLB-SC dataset for {", ".join(rare)}. Use TB09 or HSE06 for the gap.')
    if f.get('needs_U') and not p.get('U'):
        E('PBE+U needs at least one element with a U value.')
    for e in p.get('U') or {}:
        if e not in M.HUBBARD_L:
            E(f'No Hubbard channel is set up for {e}.')
    k = p.get('kpts') or []
    if len(k) != 3 or any(int(x) < 1 or int(x) > 60 for x in k):
        E('The k-point grid needs three whole numbers between 1 and 60.')
    if goal == 'slab' and len(k) == 3 and int(k[2]) != 1:
        W('A slab needs only one k-point along the vacuum direction (the third number).')
    if not 100 <= float(p.get('ecut', 0)) <= 3000:
        E('The cutoff must be between 100 and 3000 eV.')
    elif en['id'] in ('qe', 'abinit') and p['ecut'] < 540:
        W(
            f'A cutoff of {p["ecut"]:g} eV ({p["ecut"] / 13.6057:.0f} Ry) is too low for most norm-conserving pseudopotentials. 60-90 Ry is typical.'
        )
    if not 0 < float(p.get('smearing', 0)) <= 1:
        E('The smearing width must be between 0 and 1 eV.')
    if len(at) > 150:
        W(f'{len(at)} atoms: expect days on a workstation. Consider a cluster (use "Download bundle").')
    prim = S.primitive(at)
    if len(prim) < len(at) and goal not in ('slab', 'interface', 'defect'):
        W(
            f'This cell is {len(at) // len(prim)} times larger than the primitive cell. The primitive cell gives the same physics much faster.'
        )
    md = S.min_distance(at)
    if md and md['ratio'] < 0.55:
        E(f'{md["pair"][0]} and {md["pair"][1]} are only {md["d"]:.2f} A apart. Fix the structure first.')
    return out
