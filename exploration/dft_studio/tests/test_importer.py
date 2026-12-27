"""Opening results that were computed elsewhere: readers, grouping, and Studio runs that come back."""

import gzip
import io
import json
import os
import pathlib
import shutil
import subprocess
import tarfile
import zipfile

import numpy as np
import pytest

from studio import dm, importer, read_qe, read_vasp, readers, records, run_list, run_pages, runner, workflow
from studio import methods as M
from studio import structures as S

DFT = os.path.join(os.path.dirname(__file__), '..', '..', '..', 'dft')
SOC = os.path.join(DFT, 'SrSn2As2', 'runs', 'scf_soc.out')
FINE = os.path.join(DFT, 'SrSn2As2', 'runs', 'fine_soc.out')
RELAX = os.path.join(DFT, 'SrSn2As2', 'relax', 'relax.out')


# ---------------------------------------------------------------- a small vasprun.xml, written like VASP does
def rows(a, tag='v'):
    return ''.join(f'<{tag}>' + ' '.join(f'{x:.8f}' for x in r) + f'</{tag}>\n' for r in a)


def vasprun(at, k, e, occ, fermi, incar='', kpoints='', extra='', *, steps=1, energy=-10.0, partial=None):
    """e, occ: [spin][k][band]. `steps`: ionic steps, the energy falls by 0.1 eV in each."""
    sy = at.get_chemical_symbols()
    geometry = (
        f'<crystal><varray name="basis">{rows(at.cell[:])}</varray></crystal>'
        f'<varray name="positions">{rows(at.get_scaled_positions())}</varray>'
    )
    eig = ''.join(
        f'<set comment="spin {s + 1}">'
        + ''.join(
            f'<set comment="kpoint {i + 1}">{rows(np.c_[e[s][i], occ[s][i]], "r")}</set>'
            for i in range(len(k))
        )
        + '</set>'
        for s in range(len(e))
    )
    calc = ''
    for n in range(steps):
        E = energy - 0.1 * n
        F = np.zeros((len(at), 3)) + 0.1 / 10**n * np.array([[1, 0, 0]])
        calc += (
            f'<calculation><scstep><energy><i name="e_fr_energy">{E - 0.02}</i><i name="e_0_energy">{E}</i></energy></scstep>'
            f'<structure>{geometry}</structure><varray name="forces">{rows(F)}</varray>'
            f'<varray name="stress">{rows(np.eye(3) * 10)}</varray>'
            f'<energy><i name="e_fr_energy">{E - 0.02}</i></energy><time name="totalsc">  1.00  2.50</time>'
        )
        if n == steps - 1:
            calc += f'<eigenvalues><array><set>{eig}</set></array></eigenvalues><dos><i name="efermi">{fermi}</i>{extra}</dos>'
            calc += partial or ''
        calc += '</calculation>\n'
    return f"""<?xml version="1.0" encoding="ISO-8859-1"?>
<modeling><generator><i name="program" type="string">vasp </i><i name="version" type="string">6.4.2  </i></generator>
<incar></incar>
<kpoints>{kpoints}<varray name="kpointlist">{rows(k)}</varray>
<varray name="weights">{rows(np.ones((len(k), 1)) / len(k))}</varray></kpoints>
<parameters><i name="ENMAX">400.0</i><i type="int" name="NELM">60</i><i name="SIGMA">0.05</i><i type="int" name="ISMEAR">0</i>
<i type="string" name="GGA">--</i>{incar}</parameters>
<atominfo><array name="atoms"><set>{''.join(f'<rc><c>{s} </c><c> 1</c></rc>' for s in sy)}</set></array>
<array name="atomtypes"><set><rc><c>2</c><c>{sy[0]}</c><c>28.0</c><c>4.0</c><c> PAW_PBE {sy[0]} 05Jan2001 </c></rc></set></array></atominfo>
<structure name="initialpos">{geometry}</structure>
{calc}</modeling>"""


MESH = '<generation param="Gamma"><v type="int" name="divisions">4 4 4</v></generation>'


def bands(k, gap=0.6, n=4):
    """Two flat-bottomed groups of bands with extrema at Gamma, `gap` apart."""
    k2 = (np.asarray(k) ** 2).sum(axis=1)[:, None]
    e = np.concatenate([-k2 - 0.1 * np.arange(n), gap + k2 + 0.1 * np.arange(n)], axis=1)
    return e[None], np.r_[np.ones(n), np.zeros(n)][None, None].repeat(len(k), axis=1)


@pytest.fixture
def path_k():
    return (
        np.linspace([0.5, 0.5, 0.5], [0, 0, 0], 15).tolist()
        + np.linspace([0.05, 0, 0.05], [0.5, 0, 0.5], 10).tolist()
    )


def test_vasp_scf_and_bands_become_one_run(work, si, path_k, tmp_path):
    k = [[0, 0, 0], [0.25, 0, 0], [0.5, 0.5, 0.0]]
    a, b = tmp_path / 'scf' / 'vasprun.xml', tmp_path / 'bands' / 'vasprun.xml'
    for p in (a, b):
        p.parent.mkdir()
    a.write_text(vasprun(si, k, *bands(k), 0.3, kpoints=MESH))
    b.write_text(
        vasprun(
            si,
            path_k,
            *bands(path_k),
            0.3,
            '<i type="int" name="ICHARG">11</i>',
            '<generation param="listgenerated"/>',
        )
    )
    r = importer.add([str(a), str(b)])
    assert len(r['ids']) == 1 and not r['skipped']
    d = run_pages.results(r['ids'][0])
    q, p = d['results'], d['job']['params']
    assert d['job']['goal'] == 'bands' and d['state']['status'] == 'done' and 'analysis_error' not in d
    assert (p['functional'], p['ecut'], p['kpts'], p['smearing']) == ('PBE', 400, [4, 4, 4], 0.05)
    assert q['energy_eV'] == pytest.approx(-10.0)  # the value extrapolated to zero smearing
    assert q['gap_path']['gap'] == pytest.approx(0.6) and q['gap_path']['k_vbm'] == [0, 0, 0]
    assert [t[1] for t in q['bands']['ticks']] == ['L', 'G', 'X']
    assert q['path_vs_scf_eV'] < 1e-9
    assert {'vasprun.xml', '2-vasprun.xml'} <= {f['name'] for f in d['files']}


def test_vasp_relaxation_dos_and_optics(work, si, tmp_path):
    k = [[0, 0, 0], [0.25, 0, 0]]
    w = np.linspace(0, 40, 800)
    eps = 1 + 150 / (4.0**2 - w**2 - 0.5j * w)  # one oscillator at 4 eV

    def table(y):
        return '<array><set>' + rows(np.c_[w, y, y, y / 2, 0 * y, 0 * y, 0 * y], 'r') + '</set></array>'

    optics = f'<dielectricfunction comment="density-density"><imag>{table(eps.imag)}</imag><real>{table(eps.real)}</real></dielectricfunction>'
    E = np.linspace(-5, 5, 11)
    dos = f'<total><array><set><set comment="spin 1">{rows(np.c_[E, E * 0 + 2, E + 5], "r")}</set></set></array></total>'
    dos += (
        '<partial><array><field>energy</field><field>s</field><field>py</field><field>pz</field><field>px</field><set>'
        + ''.join(
            f'<set comment="ion {i}"><set comment="spin 1">{rows(np.c_[E, E * 0 + 0.1, E * 0 + 0.2, E * 0 + 0.2, E * 0 + 0.2], "r")}</set></set>'
            for i in (1, 2)
        )
        + '</set></array></partial>'
    )
    p = tmp_path / 'vasprun.xml.gz'
    incar = (
        '<i type="int" name="NSW">30</i><i type="int" name="IBRION">2</i><i type="int" name="ISIF">3</i><i name="EDIFFG">-0.02</i>'
        '<i type="logical" name="LOPTICS"> T  </i><i name="CSHIFT">0.1</i>'
    )
    p.write_bytes(
        gzip.compress(vasprun(si, k, *bands(k), 0.3, incar, MESH, dos, steps=3, partial=optics).encode())
    )
    d = run_pages.results(importer.add([str(p)], name='From the cluster')['ids'][0])
    q = d['results']
    assert 'analysis_error' not in d, d['analysis_error']
    assert d['job']['goal'] == 'optics' and d['job']['name'] == 'From the cluster'
    x = q['relax']
    assert [f['e'] for f in x['frames']] == pytest.approx([-10, -10.1, -10.2])
    assert (
        x['target'] == 0.02
        and x['cell']
        and q['converged']
        and x['frames'][-1]['fmax'] == pytest.approx(0.001)
    )
    assert x['frames'][0]['pressure_GPa'] == pytest.approx(1.0)  # 10 kB
    assert q['dos']['parts']['Si p'][0] == pytest.approx(1.2) and q['dos']['parts']['Si s'][
        0
    ] == pytest.approx(0.2)
    top = q['gap']['vbm'] if not q['gap'].get('metal') else q['gap']['fermi']
    assert np.allclose(np.array(q['dos']['e']) + top, E)  # the zero is the top of the filled bands
    o = q['optics']['directions']
    assert set(o) == {'x', 'y', 'z'}
    assert np.allclose(o['x']['elf'], (-1 / eps).imag, atol=1e-6)
    assert {s['id'] for s in d['sections']} >= {'gap', 'relax'} and any(
        s['id'].startswith('optics') for s in d['sections']
    )


@pytest.mark.parametrize('top', [60, 15])
def test_rates_from_a_vasp_dielectric_function(work, tmp_path, top):
    """The dielectric function of the silicon example, written the way VASP does, must give the rates of the example itself.
    A file that stops below the plasmon at 17 eV cannot do that, and the Rate Lab has to say so."""
    r, j = (run_pages.results('example-Si-optics')[k] for k in ('results', 'job'))
    w, x = np.array(r['optics']['w']), r['optics']['directions']['x']
    part = w <= top

    def table(name):
        y, zero = np.array(x[name])[part], 0 * w[part]
        return f'<array><set>{rows(np.c_[w[part], y, y, y, zero, zero, zero], "r")}</set></array>'

    optics = f'<dielectricfunction comment="density-density"><imag>{table("eps2")}</imag><real>{table("eps1")}</real></dielectricfunction>'
    k = [[0, 0, 0], [0.25, 0, 0]]
    p = tmp_path / 'vasprun.xml'
    p.write_text(
        vasprun(
            S.from_dict(j['structure']),
            k,
            *bands(k, r['gap']['direct_gap']),
            0.3,
            '<i type="logical" name="LOPTICS"> T  </i>',
            MESH,
            partial=optics,
        )
    )
    jid = importer.add([str(p)])['ids'][0]
    here, there = (dm.run({'model': 'dark_photon', 'source': 'job:' + i}) for i in (jid, 'example-Si-optics'))
    # The runs know different gaps, so their pages start at different masses
    mass, F = (
        np.geomspace(1e6, 1e9, 12),
        dm.form('dark_photon', {}),
    )
    a, b = (np.array([dm.rate(dm.load('job:' + i), m, F) for m in mass]) for i in (jid, 'example-Si-optics'))
    assert (b > 0).sum() > 9 and there['warning'] is None
    if top == 60:
        assert a == pytest.approx(b, rel=1e-2) and here['warning'] is None
    else:
        e, seen = np.array(x['eps1']) + 1j * np.array(x['eps2']), part & (w > 0)
        loss = (-1 / e[seen]).imag / w[seen]
        share = 2 / np.pi * np.trapezoid(loss, w[seen]) / (1 - 1 / e[0].real)
        assert 0.3 < share < 0.4 and a[-1] < 0.5 * b[-1]
        assert f'stops at 15 eV and covers {100 * share:.0f} %' in here['warning']


def test_vasp_file_that_breaks_off(work, si, tmp_path):
    k = [[0, 0, 0], [0.25, 0, 0]]
    t = vasprun(
        si,
        k,
        *bands(k),
        0.3,
        '<i type="int" name="NSW">30</i><i type="int" name="IBRION">2</i>',
        MESH,
        steps=3,
    )
    p = tmp_path / 'vasprun.xml'
    p.write_text(t[: t.index('<calculation>', t.index('<calculation>') + 1) + 500])
    d = run_pages.results(importer.add([str(p)])['ids'][0])
    assert d['state']['status'] == 'failed' and d['results']['energy_eV'] == pytest.approx(-10.0)
    atoms, end = t.index('<atominfo>'), t.index('</structure>')
    for stop in (300, atoms + 60, t.index('</atominfo>') - 5, t.index('initialpos') + 60, end - 40, end):
        p.write_text(t[:stop])
        with pytest.raises(importer.ImportProblem, match='breaks off'):
            importer.add([str(p)])


def test_magnetic_edges(si):
    k = np.zeros((2, 3))
    e = np.array([[[-1.0, 0.0, 2.0]] * 2, [[-0.5, 1.5, 3.0]] * 2])
    x = {
        'e': e,
        'occ': np.array([[[1, 1, 0]] * 2, [[1, 0, 0]] * 2]),
        'kfrac': k,
        'weights': [0.5, 0.5],
        'fermi': 0.0,  # exactly on the highest filled state
        'nel': 3,
        'noncolin': False,
        'lsda': True,
    }
    g = records.band_edges(x)
    assert (g['vbm'], g['cbm'], g['gap'], g['fermi']) == (0.0, 1.5, 1.5, 0.0)
    assert records.band_edges(dict(x, occ=np.array([[[1, 1, 0], [1, 0, 0]], [[1, 0, 0]] * 2])))['metal']


@pytest.mark.parametrize(
    ('incar', 'titles', 'want'),
    [
        ({'GGA': 'PE'}, [], 'PBE'),
        ({'GGA': 'PS'}, [], 'PBEsol'),
        ({'GGA': '--'}, ['PAW Si 02Apr1999'], 'LDA'),
        ({'GGA': '--'}, ['PAW_PBE Si 05Jan2001'], 'PBE'),
        ({'GGA': 'PE', 'LHFCALC': True, 'AEXX': 0.25, 'HFSCREEN': 0.2}, [], 'HSE06'),
        ({'GGA': 'PE', 'LHFCALC': True, 'AEXX': 0.25, 'HFSCREEN': 0.0}, [], 'PBE0'),
        ({'GGA': 'PE', 'LHFCALC': True, 'AEXX': 0.32, 'HFSCREEN': 0.2}, [], None),
        ({'GGA': 'PE', 'METAGGA': 'R2SCAN'}, [], 'r2SCAN'),
        ({'GGA': 'PE', 'METAGGA': 'MBJ'}, [], 'TB09'),
        ({'GGA': 'PE', 'IVDW': 12}, [], 'PBE+D3'),
        ({'GGA': 'PE', 'LDAU': True}, [], 'PBE+U'),
        ({'GGA': 'MK', 'LUSE_VDW': True, 'PARAM2': 1.0}, [], 'optB86b-vdW'),
        ({'GGA': 'ZZ'}, [], None),
        ({'GGA': 'LIBXC', 'LIBXC1': 106, 'LIBXC2': 131}, [], 'BLYP'),
        ({'GGA': 'LIBXC', 'LIBXC1': 'GGA_X_B88'}, [], None),
        # Studio must not drop what it does not know in this combination
        # the constant of rVV10 is not the one fitted to SCAN
        ({'GGA': 'PE', 'METAGGA': 'SCAN', 'LUSE_VDW': True}, [], None),
        ({'GGA': 'PE', 'METAGGA': 'SCAN', 'LUSE_VDW': True, 'BPARAM': 15.7}, [], 'SCAN+rVV10'),
        ({'GGA': 'PE', 'METAGGA': 'SCAN', 'LUSE_VDW': True, 'BPARAM': 15.7, 'IVDW_NL': 1}, [], None),
        ({'GGA': 'ML', 'LUSE_VDW': True}, [], 'vdW-DF2'),
        ({'GGA': 'ML', 'LUSE_VDW': True, 'IVDW_NL': 2}, [], 'rVV10'),
        ({'GGA': 'PE', 'LUSE_VDW': True, 'IVDW_NL': 2}, [], None),
        ({'GGA': 'PE', 'METAGGA': 'R2SCAN', 'IVDW': 13}, [], None),
        ({'GGA': 'PE', 'METAGGA': 'SCAN', 'LDAU': True}, [], None),
        ({'GGA': 'PE', 'LDAU': True, 'IVDW': 12}, [], None),
        ({'GGA': 'PE', 'LHFCALC': True, 'HFSCREEN': 0.2, 'IVDW': 12}, [], None),
    ],
)
def test_vasp_functionals(incar, titles, want):
    assert read_vasp.vasp_functional(incar, titles)[0] == want


@pytest.mark.parametrize('f', [f for f in M.FUNCTIONALS if f['vasp']], ids=lambda f: f['id'])
def test_vasp_reads_what_studio_writes(f):
    assert read_vasp.vasp_functional(f['vasp'], [])[0] == f['id']


def test_vasp_names_what_it_added():
    text = read_vasp.vasp_functional({'GGA': 'PE', 'METAGGA': 'SCAN', 'LUSE_VDW': True, 'IVDW': 12}, [])[1]
    assert 'SCAN' in text and 'LUSE_VDW' in text and 'IVDW = 12' in text


def test_vasp_hubbard_and_the_fifth_d_orbital(si, tmp_path):
    """U counts less J; the last d orbital is called x2-y2 in some versions and dx2 in others."""
    k = [[0, 0, 0], [0.25, 0, 0]]
    E = np.linspace(-5, 5, 11)
    names = ['s', 'py', 'pz', 'px', 'dxy', 'dyz', 'dz2', 'dxz', 'x2-y2']
    one = rows(np.c_[E, np.ones((len(E), 9))], 'r')
    dos = f'<total><array><set><set comment="spin 1">{rows(np.c_[E, E * 0 + 18, E + 5], "r")}</set></set></array></total>'
    dos += '<partial><array>' + ''.join(f'<field> {n}</field>' for n in ['energy', *names])
    dos += '<set>' + f'<set><set comment="spin 1">{one}</set></set>' * 2 + '</set></array></partial>'
    U = '<i type="logical" name="LDAU"> T  </i><i type="int" name="LDAUTYPE">2</i><v type="int" name="LDAUL">1</v><v name="LDAUU">4.0</v><v name="LDAUJ">0.5</v>'
    p = tmp_path / 'vasprun.xml'
    p.write_text(vasprun(si, k, *bands(k), 0.3, U, MESH, dos))
    r = read_vasp.vasprun(str(p))
    assert r['U'] == {'Si': 3.5} and r['functional'] == 'PBE+U'
    assert {o: v[0] for o, v in r['dos']['parts'].items()} == {'Si s': 2, 'Si p': 6, 'Si d': 10}


def test_which_dispersion_and_which_u_in_espresso():
    """Outputs of pw.x 7.6. Its D3 has the older damping (version 3) unless the input asks for version 4; only the XML file says so."""
    from xml.etree import ElementTree as ET

    def xml(inside):
        return read_qe._added_xml(ET.fromstring(f'<output><dft>{inside}</dft></output>'))

    d3 = '<vdW><vdw_corr>dft-d3</vdw_corr><dftd3_version>{}</dftd3_version></vdW>'
    assert xml('') == ('', {})
    assert [xml(d3.format(v))[0] for v in (3, 4)] == ['D3zero', 'D3']
    assert [xml(f'<vdW><vdw_corr>{v}</vdw_corr></vdW>')[0] for v in ('ts-vdw', 'mbd_vdw', 'grimme-d2')] == [
        'TS',
        'MBD',
        'D2',
    ]
    u = '<dftU><Hubbard_U specie="Si" label="3p">3.674932217565494E-002</Hubbard_U></dftU>'
    assert xml(u + d3.format(4)) == ('U+D3', {'Si': 1.0})

    text = read_qe._added_text
    known = read_qe.qe_functional
    assert text('     DFT-D3 Dispersion         =      -0.04430392 Ry')[0].startswith('D3 (')
    assert known('PBE', text('     DFT-D3 Dispersion         =      -0.04430392 Ry')[0])[0] is None
    assert text('   TS-vdW initialization\n     Dispersion Correction     =      -0.02 Ry')[0] == 'TS'
    assert (
        text('   TS-vdW initialization\n mbdlib: K-point grid\n     Dispersion Correction  = -0.03 Ry')[0]
        == 'MBD'
    )
    assert text('     Dispersion Correction     =      -0.03338435 Ry')[0] == 'D2'
    u = '     Hubbard projectors: ortho-atomic\n     Hubbard parameters of DFT+U (Dudarev formulation) in eV:\n     U(Si-3p) =  1.0000\n'
    assert text(u) == ('U', {'Si': 1.0})


def test_hubbard_in_a_gpaw_file():
    assert readers._gpaw_u({'Ni': ':d,6.0'}) == {'Ni': 6.0} and readers._gpaw_u('paw') == {}
    assert readers._gpaw_u({'default': 'paw', 0: '1:d,3.5,0'}) == {'0': 3.5} and readers._gpaw_u(None) == {}


@pytest.mark.parametrize(
    ('text', 'extra', 'want'),
    [
        ('PBE', '', 'PBE'),
        ('SLA+PW+PBX+PBC', '', 'PBE'),
        ('PBE', 'D3', 'PBE+D3'),
        ('PBE', 'U', 'PBE+U'),
        ('XC-000I-000I-000I-000I-497L-498L', '', 'r2SCAN'),
        ('XC-000I-000I-000I-000I-001L-002L', '', None),
        ('something new', '', None),
    ],
)
def test_qe_functionals(text, extra, want):
    assert read_qe.qe_functional(text, extra)[0] == want


def test_a_hybrid_with_other_settings_keeps_its_own_name():
    """pw.x calls it HSE whatever its share of exact exchange is."""
    for share, reach, want in (
        (0.25, 0.106, 'HSE06'),
        (0.25, None, 'HSE06'),
        (0.35, 0.106, None),
        (0.25, 0.2, None),
    ):
        r = records.record('Quantum ESPRESSO', 'x', functional='HSE06', functional_text='HSE')
        read_qe._usual_hybrid(r, share, reach)
        assert r['functional'] == want
        assert ('exact exchange' in r['functional_text']) == (want is None)
    r = records.record('Quantum ESPRESSO', 'x', functional='PBE', functional_text='PBE')
    read_qe._usual_hybrid(r, None)
    assert r['functional'] == 'PBE'


# ---------------------------------------------------------------- k-points
def test_grid_is_recognised_only_when_certain(si, gaas):
    from ase.dft.kpoints import monkhorst_pack

    k = monkhorst_pack((4, 4, 4)) + 0.125
    assert records.grid_of(k, si) == [4, 4, 4]
    assert records.grid_of(k[:-1], si) is None
    assert records.grid_of(k + 0.05, si) is None
    # the two-by-two-by-two grid of silicon reduced by symmetry shows no division along the first vector
    k = [[0, 0, 0], [0, 0, 0.5], [0, 0.5, 0.5]]
    assert records.grid_of(k, si, [0.25, 1.0, 0.75]) == [2, 2, 2]


def test_path_or_grid(path_k):
    from ase.dft.kpoints import monkhorst_pack

    assert records.is_path(path_k)
    assert not records.is_path(monkhorst_pack((4, 4, 4)))
    assert not records.is_path([[0, 0, 0], [0.5, 0, 0]])
    rng = np.random.default_rng(1)
    assert not records.is_path(rng.random((40, 3)))


def test_line_axis_with_a_jump(si):
    k = [*np.linspace([0, 0, 0], [0.5, 0, 0.5], 10), *np.linspace([0.5, 0.5, 0.5], [0, 0, 0], 10)]
    x, ticks = records.line_axis(k, si.cell)
    assert [t[1] for t in ticks] == ['G', 'X', 'L', 'G']
    assert ticks[1][0] == ticks[2][0] == x[9] == x[10]  # the jump has no length
    # lengths in reciprocal space: Gamma-X is 1/a, X to L is not drawn, L-Gamma is sqrt(3)/2a
    assert x[9] == pytest.approx(1 / 5.431) and x[-1] - x[10] == pytest.approx(np.sqrt(3) / 2 / 5.431)


# ---------------------------------------------------------------- Quantum ESPRESSO, on outputs of this project
def test_qe_text_output(work):
    r = importer.add([SOC, FINE])
    d = run_pages.results(r['ids'][0])
    q, p = d['results'], d['job']['params']
    assert len(r['ids']) == 1 and d['job']['goal'] == 'bands'
    assert (p['functional'], p['kpts'], p['soc'], d['job']['formula']) == ('PBE', [8, 8, 8], True, 'SrSn2As2')
    assert p['ecut'] == pytest.approx(80 * 13.6057, abs=0.1)
    assert q['energy_eV'] == pytest.approx(-807.91527 * 13.605693, abs=0.2)
    assert q['path_vs_scf_eV'] < 0.001
    assert q['gap_path']['gap'] == pytest.approx(0.0881) and q['bands_soc']['electrons_per_band'] == 1
    assert [t['title'] for t in d['trust'] if t['level'] == 'bad'] == []


def test_qe_relaxation_that_was_cut_off(work):
    r = read_qe.qe_out(RELAX)
    assert len(r['frames']) == 14 and not r['finished'] and r['converged'] is False
    assert np.allclose(r['at'].get_scaled_positions(wrap=False), r['frames'][-1]['pos'])
    e = [f['e'] for f in r['frames']]
    assert e[-1] < e[0] and r['frames'][-1]['fmax'] < r['frames'][0]['fmax']
    d = run_pages.results(importer.add([RELAX])['ids'][0])
    assert d['job']['goal'] == 'relax' and d['state']['status'] == 'failed' and d['sections']


def test_a_folder_of_calculations(work):
    r = importer.add([os.path.join(DFT, 'SrSn2As2', 'runs', 'sensitivity')], name='Sensitivity')
    J = run_list.listing()
    assert len(r['ids']) == len(J) == 5 and len({j['group'] for j in J}) == 1
    assert {j['group_name'] for j in J} == {'Sensitivity'}
    text = run_pages.sheet(J[0]['group'])
    assert len(text['jobs']) == 5 and 'PBE, 1088.46 eV, 6x6x6 k' in {s['by'] for s in text['sections']}


# ---------------------------------------------------------------- other programs
def test_any_program_that_ase_reads(work, si, tmp_path):
    from ase.calculators.singlepoint import SinglePointCalculator
    from ase.io import write

    L = []
    for i in range(3):
        a = si.copy()
        a.positions[0, 0] += 0.02 * (2 - i)
        a.calc = SinglePointCalculator(a, energy=-10.0 - i, forces=[[0.2 - 0.1 * i, 0, 0], [0, 0, 0]])
        L.append(a)
    write(tmp_path / 'steps.extxyz', L)
    d = run_pages.results(importer.add([str(tmp_path / 'steps.extxyz')])['ids'][0])
    p = d['job']['params']
    assert d['job']['goal'] == 'relax' and d['job']['imported']['program'] == 'Extended XYZ file'
    assert p['kpts'] is None and p['ecut'] is None and p['functional'] == 'unknown'
    titles = {t['title'] for t in d['trust']}
    assert {'k-points not known', 'Functional not recognised', 'Computed elsewhere'} <= titles
    assert 'Run finished' not in titles  # nobody knows
    assert run_list.listing()[0]['headline'] == 'atoms moved by 0.040 A'
    run_pages.sheet(None)


def test_files_without_results(work, tmp_path, si):
    from ase.io import write

    write(tmp_path / 'POSCAR', si)
    (tmp_path / 'notes.txt').write_text('nothing here')
    (tmp_path / 'data.bin').write_bytes(bytes(1000))
    for f in ('POSCAR', 'notes.txt', 'data.bin'):
        with pytest.raises(importer.ImportProblem):
            importer.add([str(tmp_path / f)])
    with pytest.raises(importer.ImportProblem, match='None of these files'):
        importer.add([str(tmp_path)])
    with pytest.raises(importer.ImportProblem, match='no file or folder'):
        importer.add([str(tmp_path / 'missing')])
    assert run_list.listing() == []


# ---------------------------------------------------------------- Studio runs that come back
def draft(si, goal='scf', engine='gpaw', cutoff=300, **options):
    p = {
        'functional': 'PBE',
        'engine': engine,
        'ecut': cutoff,
        'kpts': [2, 2, 2],
        'smearing': 0.01,
        'conv': 1e-5,
        'fmax': 0.05,
        'options': options,
    }
    q = {
        'name': f'Si {goal}',
        'goal': goal,
        'structure': S.to_dict(si),
        'params': p,
        'cores': 1,
        'expert': True,
    }
    return runner.create(*workflow.prepare(q), start=False)


def elsewhere(jid, tmp_path, name='away'):
    """The unpacked bundle of a run, as on another computer."""
    z = tmp_path / 'bundle.zip'
    runner.bundle(jid, str(z))
    zipfile.ZipFile(z).extractall(tmp_path / name)
    return tmp_path / name / jid


def pack(folder, out):
    with tarfile.open(out, 'w:gz') as t:
        for f in sorted(folder.rglob('*')):
            if f.is_file():
                t.add(f, './' + str(f.relative_to(folder)))
    return str(out)


def test_several_runs_come_back_at_once(work, si, tmp_path):
    ids = [draft(si), draft(si)]
    folders = []
    for n, jid in enumerate(ids):
        (tmp_path / str(n)).mkdir()
        away = elsewhere(jid, tmp_path / str(n))
        (away / 'results.json').write_text(json.dumps({'energy_eV': -10.0 - n, 'finished': True}))
        folders.append(str(away))
    (tmp_path / 'notes.txt').write_text('not a result')
    r = importer.add([*folders, str(tmp_path / 'notes.txt')])
    assert r['ids'] == ids and [x.split(':')[0] for x in r['skipped']] == ['notes.txt']
    assert [run_pages.results(i)['results']['energy_eV'] for i in ids] == [-10.0, -11.0]


def test_a_run_comes_back(work, si, tmp_path):
    jid = draft(si)
    away = elsewhere(jid, tmp_path)
    (away / 'results.json').write_text(
        json.dumps({'energy_eV': -10.5, 'gap': {'gap': 0.6, 'metal': False}, 'finished': True})
    )
    (away / 'gpaw.txt').write_text('log')
    (away / 'calc.py').write_text('changed')
    f = pack(away, tmp_path / 'results.tgz')
    script = pathlib.Path(runner.folder(jid), 'calc.py')
    mine = script.read_text()
    assert importer.add([f])['ids'] == [jid]
    d = run_pages.results(jid)
    assert d['state']['status'] == 'done' and d['results']['energy_eV'] == -10.5
    assert script.read_text() == mine  # inputs are never replaced
    # in a Studio that does not know the run it becomes a new one, which cannot be started
    shutil.rmtree(runner.folder(jid))
    new = importer.add([f])['ids'][0]
    d = run_pages.results(new)
    assert d['job']['name'] == 'Si scf' and d['job']['imported'] and d['state']['status'] == 'done'
    s = os.path.join(runner.folder(new), 'state.json')
    with open(s, 'w') as h:
        json.dump({'status': 'failed'}, h)
    with pytest.raises(ValueError, match='computed elsewhere'):
        runner.launch(new)


def test_a_run_that_did_not_get_far(work, si, tmp_path):
    jid = draft(si)
    away = elsewhere(jid, tmp_path)
    with pytest.raises(importer.ImportProblem, match='did not get far enough'):
        importer.add([pack(away, tmp_path / 'results.tgz')])
    assert runner.state(runner.folder(jid))['status'] == 'draft'
    (away / 'results.json').write_text(json.dumps({'energy_eV': -10.5, 'finished': False}))
    importer.add([pack(away, tmp_path / 'results.tgz')])
    assert runner.state(runner.folder(jid))['status'] == 'failed'


def test_results_of_another_run_are_refused(work, si, gaas, tmp_path):
    a, b = draft(si), draft(gaas)
    away = elsewhere(a, tmp_path)
    (away / 'results.json').write_text(json.dumps({'energy_eV': -10.5, 'finished': True}))
    with pytest.raises(importer.ImportProblem, match='another run'):
        importer.add([pack(away, tmp_path / 'r.tgz')], into=b)


def test_vasp_results_for_an_exported_run(work, si, gaas, tmp_path):
    jid = draft(si, 'scf', 'vasp', 520)
    assert runner.state(runner.folder(jid))['status'] == 'exported'
    k = [[0, 0, 0], [0.25, 0, 0]]
    p = tmp_path / 'vasprun.xml'
    p.write_text(vasprun(gaas, k, *bands(k), 0.3, kpoints=MESH))
    with pytest.raises(importer.ImportProblem, match='but this run is'):
        importer.add([str(p)], into=jid)
    p.write_text(vasprun(si, k, *bands(k), 0.3, kpoints=MESH))
    assert importer.add([str(p)], into=jid)['ids'] == [jid]
    d = run_pages.results(jid)
    note = next(t for t in d['trust'] if t['title'] == 'Settings were changed before it ran')
    assert 'cutoff 400 instead of 520 eV' in note['text'] and '4x4x4 instead of 2x2x2' in note['text']
    assert d['state']['status'] == 'done' and d['job']['params']['ecut'] == 400


def test_unsafe_archives(work, tmp_path):
    p = tmp_path / 'bad.tgz'
    with tarfile.open(p, 'w:gz') as t:
        i = tarfile.TarInfo('../../escape.txt')
        i.size = 2
        t.addfile(i, io.BytesIO(b'hi'))
    with pytest.raises(importer.ImportProblem, match='outside its folder'):
        importer.add([str(p)])
    with tarfile.open(p, 'w:gz') as t:
        i = tarfile.TarInfo('link.out')
        i.type, i.linkname = tarfile.SYMTYPE, '/etc/passwd'
        t.addfile(i)
    with pytest.raises(importer.ImportProblem, match='None of these files'):
        importer.add([str(p)])


def test_an_archive_that_grows_too_large(work, tmp_path, monkeypatch):
    monkeypatch.setattr(importer, 'LIMIT', 1000)
    p = tmp_path / 'big.out.gz'
    p.write_bytes(gzip.compress(b'Program PWSCF' * 500))
    with pytest.raises(importer.ImportProblem, match='more than'):
        importer.add([str(p)])


def test_the_script_packs_its_results(work, si, tmp_path):
    """run.sh of an unpacked bundle, with stand-ins for mpirun and GPAW."""
    away = elsewhere(draft(si), tmp_path)
    tools = tmp_path / 'bin'
    tools.mkdir()
    (tools / 'mpirun').write_text('#!/bin/bash\nshift 2\nexec "$@"\n')
    (tools / 'gpaw').write_text(
        '#!/bin/bash\necho \'{"energy_eV": -10.5, "finished": true}\' > results.json; echo log > gpaw.txt; echo x > gs.gpw\nexit ${FAIL:-0}\n'
    )
    for f in tools.iterdir():
        f.chmod(0o755)
    env = dict(os.environ, PATH=f'{tools}:{os.environ["PATH"]}')
    for fail in ('0', '3'):  # the outputs are packed also when a step fails
        p = subprocess.run(
            ['bash', 'run.sh'], cwd=away, env=dict(env, FAIL=fail), capture_output=True, text=True
        )
        assert p.returncode == int(fail)
        with tarfile.open(away / 'results.tgz') as t:
            names = set(t.getnames())
        assert {'./results.json', './gpaw.txt', './job.json'} <= names and './gs.gpw' not in names
        assert not [f for f in os.listdir(away) if f.startswith('.results')]


# ---------------------------------------------------------------- through the server
def test_upload_and_open(base, si, tmp_path):
    import urllib.error
    import urllib.request

    from studio import server, server_uploads

    def post(path, data, token=server.TOKEN):
        q = urllib.request.Request(base + path, data=data, headers={'X-Studio': token}, method='POST')
        with urllib.request.urlopen(q) as h:
            return json.loads(h.read())

    with open(SOC, 'rb') as h:
        body = h.read()
    with pytest.raises(urllib.error.HTTPError) as e:
        post('/api/upload?name=a.out', body[:100], token='wrong')
    assert e.value.code == 403
    a = post('/api/upload?name=run/scf.out', body)['session']
    with open(FINE, 'rb') as h:
        assert post(f'/api/upload?name=../../run/scf.out&session={a}', h.read())['session'] == a
    held = [os.path.join(r, f) for r, _, fs in os.walk(server_uploads.folder(a)) for f in fs]
    assert len(held) == 2 and all(f.startswith(server_uploads.folder(a) + os.sep) for f in held)
    r = post('/api/open', json.dumps({'session': a, 'name': 'Up'}).encode())
    assert len(r['ids']) == 1 and run_pages.results(r['ids'][0])['job']['goal'] == 'bands'
    assert not os.path.exists(server_uploads.folder(a))
    for bad in ({'session': a}, {'session': '../..'}, {}, {'path': '/nowhere'}):
        with pytest.raises(urllib.error.HTTPError) as e:
            post('/api/open', json.dumps(bad).encode())
        assert e.value.code == 400
    with pytest.raises(urllib.error.HTTPError) as e:
        post('/api/job', json.dumps({'id': r['ids'][0], 'action': 'start'}).encode())
    assert 'computed elsewhere' in e.value.read().decode()
