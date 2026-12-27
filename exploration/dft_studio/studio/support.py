"""Which functional works for which question with which program, and why not where it does not.

The combinations that are allowed here were run on a real material (tests/run_functionals.py). The page and the check before a launch both read
the answer from refusal()."""

from . import methods as M

# functionals with second derivatives in ph.x. Checked on silicon: the vibration at zero momentum is within 1 cm-1 of the one from
# displaced atoms for each of them
PERTURBABLE = (
    'LDA',
    'PBE',
    'PBEsol',
    'WC',
    'RPBE',
    'revPBE',
    'PW91',
    'BLYP',
    'PBE+D3',
    'PBE+D3zero',
    'PBEsol+D3',
    'PBE+D2',
    'vdW-DF',
    'vdW-DF2',
    'vdW-DF-cx',
    'rev-vdW-DF2',
    'optB88-vdW',
    'optB86b-vdW',
    'vdW-DF3-opt1',
    'BEEF-vdW',
    'rVV10',
)
# Goals where pw.x computes states in the potential of a finished run
FIXED_POTENTIAL = ('bands', 'dos', *M.WANNIER)
CELL_FORCES = ('elastic',)  # goals that need the forces on the cell


def refusal(functional, engine, goal, p=None):
    """Why a program cannot answer a question with a functional, or '' when it can. p: the parameters, for what depends on the options."""
    f, name = functional, functional['name']
    hybrid, options = f.get('hybrid'), (p or {}).get('options') or {}
    if f['id'] == 'libxc' and engine != 'builtin' and (exact := M.exact_exchange((p or {}).get('xc'))):
        return f'{exact[0]} has exact exchange. From the libxc library only the built-in engine can take that; here the named hybrids work.'
    if f.get('no_energy') and goal in M.NEEDS_ENERGY:
        return (
            'Has no total energy or forces (or no meaning with vacuum), so it cannot be used for this goal.'
        )
    if goal == 'stability' and f.get('needs_U'):
        return 'Energies with and without a Hubbard U do not compare, and the metals that the energy is counted from must not have one.'
    if engine == 'gpaw':
        if hybrid and goal == 'transport':
            return (
                'The bands between the k-points are computed from a potential that is the same for every state, which a hybrid '
                'does not have. The built-in engine can do it.'
            )
        if f['id'] == 'GLLB-SC' and goal in ('transport', 'gw', 'migdal', 'topology'):
            return (
                'Its gap needs a jump of the potential that is not part of the band energies used here. '
                'TB09 gives realistic gaps without one.'
            )
        if hybrid and (goal in CELL_FORCES or goal == 'relax' and (p or {}).get('relax_cell')):
            return (
                'GPAW has no forces on the cell for hybrids. Use Quantum ESPRESSO'
                + ('' if goal in CELL_FORCES else ', or move the atoms only')
                + '.'
            )
        if hybrid and goal == 'tddft' and options.get('states'):
            return 'The list of excited states is set up for functionals without exact exchange. Set it to none in the options.'
        return ''
    if engine == 'qe':
        if goal in ('dfpt', 'tc') and f['id'] == 'PBE+MBD':
            return (
                'The program that computes these vibrations (ph.x) needs hours for this van der Waals term even in silicon. '
                'Use PBE+D3, or the goal "Phonons".'
            )
        if goal in ('dfpt', 'tc') and f['id'] not in PERTURBABLE:
            return (
                'The program that computes these vibrations (ph.x) has no second derivatives of this functional. '
                'The goal "Phonons" moves the atoms instead and works with it.'
            )
        if f['id'] == 'M06-L' and goal in ('phonons', 'relax'):
            return 'With M06-L the electrons do not settle in Quantum ESPRESSO once the atoms leave their symmetric places. GPAW can use it.'
        if goal == 'tddft' and f.get('needs_U'):
            return 'The program that computes this response (turbo_eels.x) has no Hubbard U. GPAW has.'
        if goal == 'tddft' and not (f['group'].startswith('Local') or f.get('disp')):
            return f'The program that computes this response (turbo_eels.x) knows LDA and GGA functionals only. GPAW can use {name}.'
    if engine == 'builtin':
        from .engines import builtin

        if f['id'] == 'M06-L' and goal in M.SLABS:
            return 'Around empty space M06-L lets electrons gain energy without limit, so the cycle of a surface does not settle. Use r²SCAN.'
        if f['id'] == 'EXX' and goal == 'interface':
            return 'With exact exchange alone the electrons of the test interface had not settled after 60 rounds. HSE06 and PBE0 work.'
        return builtin.refusal(p or {})
    if engine == 'qe' and goal in FIXED_POTENTIAL and (hybrid or f['id'] == 'TB09'):
        return f'Quantum ESPRESSO cannot compute further states for {name} once the ground state is found. GPAW can.'
    return ''


def refusals(functional, goal):
    """{program: reason} for the programs that know the functional and the goal but not both together."""
    out = {}
    for e in M.ENGINES:
        if M.knows(e, functional) and M.answers(e, goal):
            why = refusal(functional, e['id'], goal)
            if why:
                out[e['id']] = why
    return out


def possible(functional, goal):
    """The programs that can answer a question with a functional."""
    no = refusals(functional, goal)
    return [e['id'] for e in M.ENGINES if M.knows(e, functional) and M.answers(e, goal) and e['id'] not in no]
