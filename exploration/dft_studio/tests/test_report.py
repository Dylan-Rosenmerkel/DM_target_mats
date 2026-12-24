"""The methods paragraph and its references say what a run did, and nothing it did not do."""

import json
import os
import re

import pytest

from studio import config, report

EXAMPLES = sorted(os.listdir(config.EXAMPLES))


@pytest.mark.parametrize('name', EXAMPLES)
def test_every_example_has_a_paragraph(name):
    d = report.collect([name])
    text = d['runs'][0]['methods']
    with open(os.path.join(config.EXAMPLES, name, 'job.json')) as f:
        job = json.load(f)
    if job['goal'] == 'hamiltonian':  # a model has no cutoff, but parameters
        assert 'tight-binding Hamiltonian of' in text and 'Parameters: ' in text
        assert 'density functional' not in text.lower()
    else:
        assert f'{job["params"]["ecut"]:g} eV' in text
    assert text.endswith('.')
    assert not re.search(r'@|\bNone\b|\bnan\b|\{|\}|  |\.\.', text), text
    cited = {int(n) for m in re.findall(r'\[([\d, ]+)\]', text) for n in m.split(',')}
    assert cited == set(
        range(1, len(d['references']) + 1)
    )  # every reference is used, and every number exists
    assert len({r['doi'] for r in d['references']}) == len(d['references'])
    assert d['bibtex'].count('@') == len(d['references']) and d['bibtex'].count('{') == d['bibtex'].count('}')


def test_only_metals_have_a_fermi_surface():
    said = {n: 'The Fermi surface was cut' in report.collect([n])['runs'][0]['methods'] for n in EXAMPLES}
    assert said['example-Cu-dos'] and said['example-MgB2-tc'] and not said['example-Si-bands']


def test_numbers_run_over_several_runs():
    d = report.collect(['example-Si-bands', 'example-BN-dfpt'])
    first, second = (r['methods'] for r in d['runs'])
    assert '[1, 2]' in first and 'Quantum ESPRESSO 7.6 [7, 8]' in second
    assert 'PBE [4]' in first and 'PBE [4]' in second  # the same work keeps its number


def job(goal='scf', engine='gpaw', **params):
    s = {
        'cell': [[0, 2.2, 2.2], [2.2, 0, 2.2], [2.2, 2.2, 0]],
        'atoms': [['Mn', 0, 0, 0], ['O', 0.5, 0.5, 0.5]],
    }
    p = {
        'functional': 'PBE',
        'ecut': 500,
        'kpts': [6, 6, 6],
        'smearing': 0.02,
        'fmax': 0.02,
        'U': {},
        **params,
    }
    return {'goal': goal, 'engine': engine, 'params': p, 'structure': s, 'extra': {}, 'meta': {}}


@pytest.mark.parametrize(
    'j, r, has, lacks',
    [
        (
            job(functional='PBE+U', U={'Mn': 3.9}, spin=True),
            {},
            ['3.9 eV on the d shell of Mn', 'parallel moments'],
            ['Spin-orbit'],
        ),
        (job(U={'Mn': 3.9}), {}, [], ['Hubbard', 'moments', '@dudarev']),
        (
            job('scf', 'qe', smearing=0.27, soc=True),
            {},
            ['37 Ry', 'cold', 'included self-consistently'],
            ['@paw'],
        ),
        (job('scf', 'qe'), {}, ['Fermi-Dirac'], ['cold']),
        (job('relax', relax_cell=True), {}, ['The cell and the atoms', '0.02 eV/Å'], []),
        (job('relax'), {}, ['The atoms were relaxed'], ['cell and']),
        (
            job('gw'),
            {'gw': {'ecut': 80, 'extrapolated': True}},
            ['plasmon-pole', '80 eV', 'extrapolated'],
            ['full frequency'],
        ),
        (
            job('gw', options={'frequencies': 'full'}),
            {'gw': {'ecut': 80}},
            ['full frequency'],
            ['extrapolated', 'plasmon'],
        ),
        (job('topology'), {'topology': {'planes': [1]}}, ['@flow'], ['@parity']),
        (job('defect'), {}, ['periodic cell of 2 atoms'], ['Lany']),
    ],
)
def test_sentences(tmp_path, j, r, has, lacks):
    text = report.methods(j, r, {}, str(tmp_path))
    assert all(x in text for x in has) and not any(x in text for x in lacks), text


def test_what_is_said_about_a_file_from_elsewhere(tmp_path):
    """Only what the file says: no kind of smearing, no centre of the grid, no way of working of an unknown program."""

    def text(engine, program, said, **params):
        j = job('scf', engine, **{'functional': 'unknown', 'smearing': 0.2, **params})
        j['imported'] = {'program': program, 'version': '6.4', 'functional': said, 'notes': []}
        return report.methods(j, {}, {}, str(tmp_path))

    t = text('qe', 'Quantum ESPRESSO', 'PBE + something')
    assert 'Quantum ESPRESSO 6.4' in t and 'as read from the file: PBE + something.' in t
    assert 'a smearing of 0.2 eV' in t and not any(
        x in t for x in ('Fermi-Dirac', 'cold', 'centred', 'recognised')
    )
    t = text('other', 'ORCA', '', kpts=None, ecut=None)
    assert t.startswith('The calculation was done with ORCA.') and 'plane waves' not in t
    assert 'done with another program' in text('other', 'ASE trajectory', '', kpts=None, ecut=None)


def test_a_relaxed_layer_keeps_its_empty_space(tmp_path):
    from ase.build import graphene

    from studio import structures as S

    j = job('relax', relax_cell=True)
    assert 'empty space' not in report.methods(j, {}, {}, str(tmp_path))
    layer = graphene(vacuum=7)
    layer.pbc = True
    assert 'the height of the empty space' in report.methods(
        dict(j, structure=S.to_dict(layer)), {}, {}, str(tmp_path)
    )


def test_version_comes_from_the_output(tmp_path):
    assert report.version(str(tmp_path), 'qe') == ''
    (tmp_path / 'scf.out').write_text('\n     Program PWSCF v.7.6 starts on 23Dec2026\n')
    assert report.version(str(tmp_path), 'qe') == '7.6'
    (tmp_path / 'log').write_text('.Version 10.0.3 of ABINIT, released Apr 2024.\n')
    assert report.version(str(tmp_path), 'abinit') == '10.0.3'


def test_physical_review_dois():
    """The DOI of a Physical Review paper is made of journal, volume and page."""
    for key, (authors, _, journal, volume, page, year, doi) in report.WORKS.items():
        assert ',' not in authors, key  # BibTeX wants 'and' between names
        assert doi.startswith('10.') and 1900 < year < 2030, key
        if journal.startswith('Phys. Rev.'):
            assert doi == f'10.1103/{journal.replace(". ", "").replace(".", "")}.{volume}.{page}', key
