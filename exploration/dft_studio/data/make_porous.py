"""Build data/porous.json: metal-organic frameworks (MOF), zeolitic imidazolate frameworks (ZIF), covalent organic frameworks (COF) and
zeolites, from the structure files shipped with RASPA 2 (Dubbeldam et al., Mol. Simul. 42, 81 (2016); MIT licence). Guests are already
removed there. Every entry keeps the reference written in its file. Reduced to the primitive cell so that DFT is as cheap as possible.
UiO-66 and ZIF-8 are
written in P1 there because the capping O or the methyl H are ordered at random, so their cells stay large. Left out: files with disorder or missing hydrogen, frameworks that are charged without their ions (LTA-4A, FAU-X, MOF-72 ...), duplicates.
Run (only to rebuild):  python data/make_porous.py <folder with the RASPA cif files>
"""

import os
import re
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
warnings.simplefilter('ignore')
import numpy as np
import spglib
from ase import Atoms

from studio import structures as S
from studio.files import write_json

CIF = sys.argv[1]
ZEO = [
    'AEL',
    'AFI_SI',
    'ATS',
    'BEA',
    'BOG_SI',
    'CFI',
    'CHA_SI',
    'CON',
    'DDR',
    'DON',
    'EMT',
    'ERI_SI',
    'FAU_SI',
    'FER',
    'GME',
    'ISV',
    'ITQ-1',
    'ITQ-12',
    'ITQ-29',
    'ITQ-3',
    'ITQ-7',
    'KFI',
    'LEV',
    'LTL_SI',
    'MAZ',
    'MEI',
    'MEL',
    'MFI_SI',
    'MFS',
    'MOR_SI',
    'MTW_SI',
    'OFF',
    'RHO',
    'SFF',
    'STF',
    'TON',
    'AlPO-5',
    'AlPO-17',
    'VFI',
]
MOF = {
    'MgMOF-74': 'Mg-MOF-74',
    'Zn-DOBDC': 'Zn-MOF-74',
    'Co-DOBDC': 'Co-MOF-74',
    'Ni-DOBDC': 'Ni-MOF-74',
    'MgMOF-74-extended-VASP': 'Mg2(dobpdc)',
    'IRMOF-1': 'MOF-5 (IRMOF-1)',
    'IRMOF-2': 0,
    'IRMOF-3': 0,
    'IRMOF-6': 0,
    'IRMOF-7': 0,
    'IRMOF-8': 0,
    'IRMOF-9': 0,
    'IRMOF-10': 0,
    'IRMOF-14': 0,
    'IRMOF-15': 0,
    'IRMOF-16': 0,
    'Cu-BTC': 'HKUST-1 (Cu-BTC)',
    'UIO-66': 'UiO-66 (dehydroxylated)',
    'MIL-47': 'MIL-47 (V)',
    'MIL-53(Cr)ht': 'MIL-53 (Cr), open',
    'MIL-53(Cr)lt': 'MIL-53 (Cr), narrow',
    'MIL-140A-DFT': 'MIL-140A',
    'MIL-140B-DFT': 'MIL-140B',
    'MIL-140C-DFT': 'MIL-140C',
    'ZnBDCdabco': 'Zn(bdc)(dabco)0.5',
    'ZnBDC': 'Zn(bdc)',
    'MOF-69c': 0,
    'CoBDP': 'Co(bdp)',
    'Cd3BTB2': 'Cd3(btb)2',
    'Co(2,6-NDP)': 0,
}
ZIF = [
    'ZIF-1',
    'ZIF-2',
    'ZIF-3',
    'ZIF-4',
    'ZIF-6',
    'ZIF-7',
    'ZIF-8',
    'ZIF-9',
    'ZIF-10',
    'ZIF-68',
    'ZIF-71',
    'ZIF-77',
    'ZIF-90',
]
COF = ['COF-1', 'COF-5', 'COF-102', 'COF-103', 'COF-108', 'COF-300']
OPEN = {'V', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu'}


def cite(t):
    def g(k):
        return (re.search(rf"^{k}\s+'?(.*?)'*\s*$", t, re.M) or [None, ''])[1].strip().strip("'")

    j = g('_citation_journal_abbrev')
    if not j:
        return ''
    a = g('_citation_author_name').split(',')[0]
    return f'{a} et al., {j} {g("_citation_journal_volume")}, {g("_citation_page_first")} ({g("_citation_year")})'


out = []
for kind, names in (('MOF', MOF), ('ZIF', ZIF), ('COF', COF), ('Zeolite', ZEO)):
    for n in names:
        with open(os.path.join(CIF, n + '.cif'), errors='replace') as f:
            t = f.read()
        at = S.parse(t, 'cif')
        for tol in (
            5e-2,
            1e-2,
            1e-3,
            1e-4,
        ):  # the loosest tolerance that keeps the composition and the volume per atom
            r = spglib.standardize_cell(
                (at.cell[:], at.get_scaled_positions(), at.numbers), to_primitive=True, symprec=tol
            )
            if r is None:
                continue
            p = Atoms(numbers=r[2], scaled_positions=r[1], cell=r[0], pbc=True)
            if (
                p.get_chemical_formula(empirical=True) == at.get_chemical_formula(empirical=True)
                and abs(p.get_volume() / len(p) / (at.get_volume() / len(at)) - 1) < 1e-4
            ):
                break
        else:
            print('skip', n)
            continue
        ds = spglib.get_symmetry_dataset((p.cell[:], p.get_scaled_positions(), p.numbers), symprec=tol)
        md = S.min_distance(p)
        nm = (
            (MOF.get(n) or n).replace('_SI', '')
            if kind == 'MOF'
            else n.replace('_SI', '')
            + ('' if kind != 'Zeolite' else (' zeolite' if 'PO' not in n and n != 'VFI' else ''))
        )
        if md['ratio'] < 0.72 or len(p) > 440:
            print('skip', n, len(p), md)
            continue
        d = S.to_dict(p)
        d['cell'] = np.round(d['cell'], 5).tolist()
        d['atoms'] = [[a[0], *[round(x, 5) for x in a[1:]]] for a in d['atoms']]
        out.append(
            dict(
                id='por-' + re.sub(r'[^A-Za-z0-9]+', '-', n).strip('-').lower(),
                name=nm,
                formula=S.formula(p),
                source='porous',
                proto_name=kind,
                spacegroup=int(ds.number),
                natoms=len(p),
                ref=cite(t) or 'reference not given in the RASPA file',
                magnetic=bool(set(p.get_chemical_symbols()) & OPEN) or None,
                **d,
            )
        )
        print(
            f'{nm:28s} {len(p):4d} atoms  sg {ds.number:3d} {ds.international:10s} tol {tol:g} min {md["ratio"]:.2f} {md["pair"]}  {out[-1]["ref"][:60]}',
            flush=True,
        )


def thiolate_layer(metal, a, cc=1.43, cs=1.74, apart=15.0):
    """One flat layer of M3(C6S6): benzene rings with six sulphur atoms, joined by metal atoms on a kagome lattice (space group 191).

    Built from bond lengths, since no measured structure of a single layer exists. a: the computed lattice constant."""
    ring = np.radians(30 + 60 * np.arange(6))
    x = [[a / 2, 0], [a / 4, a * 3**0.5 / 4], [-a / 4, a * 3**0.5 / 4]]
    x += [[r * np.cos(t), r * np.sin(t)] for r in (cc, cc + cs) for t in ring]
    return Atoms(
        [metal] * 3 + ['C'] * 6 + ['S'] * 6,
        positions=[[*p, 0.0] for p in x],
        cell=[a, a, apart, 90, 90, 120],
        pbc=True,
    )


# metallic, and reported to superconduct at 0.25 K as a crystal
layer = thiolate_layer('Cu', 8.80)
layer.wrap()
out.append(
    dict(
        id='por-cu-bht-layer',
        name='Cu-BHT, single layer',
        formula=S.formula(layer),
        source='porous',
        proto_name='MOF',
        spacegroup=191,
        natoms=len(layer),
        ref='built from bond lengths; lattice constant 8.80 A computed by Zhang et al., Nano Lett. (2017), doi:10.1021/acs.nanolett.7b02795',
        note='Relax the atoms before computing properties. The crystal is a stack of such layers, joined by Cu-S bonds.',
        magnetic=None,
        **S.to_dict(layer),
    )
)
write_json(os.path.join(HERE, 'porous.json'), out, indent=None, separators=(',', ':'))
print(len(out))
