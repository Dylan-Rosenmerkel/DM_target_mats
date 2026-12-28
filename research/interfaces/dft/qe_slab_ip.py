"""Absolute band edges (vs vacuum) from slab + bulk DFT (Quantum ESPRESSO, PBE, PseudoDojo fully-relativistic ONCV set).

Basic idea
----------
The band offset between two materials is the difference of their valence-band maxima on one common energy scale. The vacuum
level is such a scale: Ev(X) = -IP(X). A slab with vacuum on both sides gives the vacuum level, and its middle is bulk-like, so

    Ev_vac = [Ev - Vbar]_bulk + Vmacro_mid(slab) - V_vac(slab)          (all potentials: pp.x plot_num 11, V_loc + V_H)

[Ev - Vbar]_bulk : VBM relative to the cell-averaged potential of the bulk (same pseudopotentials, cutoff, lattice).
Vmacro_mid       : macroscopic average (box windows = layer period) of the slab potential at the slab centre.
V_vac            : the flat potential in the vacuum.

Spin-orbit coupling: the slabs run scalar-relativistic (lspinorb=.false.: the fully-relativistic pseudopotentials are averaged).
The SOC shift of the VBM relative to the average potential is taken from bulk: dSOC = [Ev - Vbar]_FR - [Ev - Vbar]_SR, and
added to Ev_vac.

Limits: this is the "natural" (Anderson-type) alignment. It omits the dipole of the actual A|B interface. That is small for van der
Waals interfaces, but it can be 0.1-0.3 eV for covalent ones. The Si/Ge(001) superlattice (qe_offset.py, dEv = 0.854 eV) checks
it: compare with Ev_vac(Ge) - Ev_vac(Si). PBE places Ev too high (IP too small) by a few tenths of an eV in all materials. Most
of that cancels in offsets taken against Si computed the same way, so results are reported as Ev_vac and as Ev - Ev(Si).
Conduction edges use experimental gaps (Ec = Ev + Eg_exp). PBE(+SOC) gaps are reported only as a check.

Usage:  python qe_slab_ip.py --mat Bi2Se3 --work $DMT_WORK/interfaces/ip --np 4
Result: <work>/<mat>/ip.json, merged into research/interfaces/results/dft_ip.json.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
from ase import Atoms
from ase.build import bulk, diamond100, surface
from ase.neighborlist import neighbor_list
from ase.spacegroup import crystal

RY = 13.605693122994
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(os.path.dirname(HERE), 'results', 'dft_ip.json')
ECUT = 70.0
VAC = 16.0

# experimental lattice data (A) and gaps (eV, low T): Si/Ge/InAs Madelung; SnTe Dimmock; Bi2Se3 / Bi2Te3 / Sb2Te3 Nakajima 1963
# lattices, gaps 0.30 / 0.15 / 0.21 (optical, low T); SrSn2As2 COD 1008468 + expt_z.json (gap: GW 0.036, see HANDOFF).
TETRADYMITE = {'Bi2Se3': ('Bi', 'Se', 4.143, 28.636, 0.4008, 0.2117, 0.30),
               'Bi2Te3': ('Bi', 'Te', 4.386, 30.497, 0.4001, 0.2095, 0.15),
               'Sb2Te3': ('Sb', 'Te', 4.264, 30.458, 0.3988, 0.2128, 0.21)}
ZB = {'GaP': 5.451, 'AlSb': 6.136, 'GaSb': 6.096, 'InP': 5.869, 'InSb': 6.479, 'GaAs': 5.653, 'AlAs': 5.661, 'ZnTe': 6.104, 'CdTe': 6.481, 'HgTe': 6.461,      # experimental lattice constants (A)
      'CdSe': 6.077, 'CdS': 5.818}   # zincblende polytypes (films are mostly wurtzite; ZB/WZ band edges differ by < ~0.1 eV)
EG_EXP = {'Si': 1.17, 'Ge': 0.74, 'InAs': 0.415, 'SnTe': 0.19, 'SrSn2As2': 0.04,
          'GaAs': 1.519, 'AlAs': 2.23, 'ZnTe': 2.39, 'CdTe': 1.606, 'HgTe': -0.30,
          'CdSe': 1.74, 'CdS': 2.42,   # wurtzite, room T (as data/type2_materials.json, the type-II screen)
          'SrCd2Sb2': 0.34,   # HSE06+SOC (Pike et al., Chem. Mater. 2025); optical 0.63 (unsettled)
          **{k: v[6] for k, v in TETRADYMITE.items()}}
# narrow-gap vdW absorbers (bulk; few-layer films are too thin to be a dark-matter target): (metal, chalcogen, a, c, z_X start,
# Eg_exp). PtS2: Furuseth et al. 1965 lattice; bulk gap 0.25 eV indirect (Zhao et al., Adv. Mater. 28, 2399 (2016)).
VDW = {'PtS2': ('Pt', 'S', 3.543, 5.039, 0.25, 0.25),
       'MoTe2': ('Mo', 'Te', 3.519, 13.964 / 2, None, 0.88)}   # 2H, COD cell (bulk_cell reads the CIF); period = 1 layer;
#                                                        Eg = bulk indirect gap (PL, Ruppert et al. Nano Lett. 2014)
EG_EXP.update({k: v[5] for k, v in VDW.items()})
BULK_RELAXED = {}           # mat -> bulk Atoms with relaxed internal coordinates (filled by main when --relax-bulk)
SMEAR_BULK = False          # cold smearing in bulk runs too (set for VDW materials: PBE may close their gaps)
EXTRA_SYS = ''              # e.g. ", vdw_corr='dft-d3'" (--vdw), added to every pw.x input


def env():
    qe = os.environ.get('QE_BIN', os.path.expanduser('~/opt/qe/bin'))
    mpi = os.environ.get('DMT_MPIRUN', 'mpirun --allow-run-as-root')
    pseudo = os.environ.get('IFX_PSEUDO_FR', os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')),
                                                          'interfaces', 'pseudo_fr'))
    return qe, mpi, pseudo


PSEUDO = {'Bi': 'Bi-d_r', 'Se': 'Se-d_r', 'Te': 'Te-d_r', 'Sb': 'Sb-d_r', 'In': 'In-d_r', 'As': 'As-d_r', 'Sn': 'Sn-d_r',
          'Sr': 'Sr-sp_r', 'Si': 'Si_r', 'Ge': 'Ge-d_r', 'H': 'H_r'}


def ensure_mat(mat):
    """Register on-the-fly materials. 'BST<y>' = (Bi(1-y)Sb(y))2Te3 in the virtual-crystal approximation (VCA): one cation
    pseudopotential V = (1-y) V_Bi + y V_Sb (QE virtual_v2.x, keeps SOC), Vegard lattice and internal parameters, gap
    interpolated linearly. The VCA describes the average (isovalent Bi/Sb) alloy; it misses alloy-disorder broadening and
    bowing, which for these isovalent cations are small compared with the 0.1-0.4 eV quantities at stake."""
    if not mat.startswith('BST') or mat in TETRADYMITE:
        return
    y = float(mat[3:])
    a0, b0 = TETRADYMITE['Bi2Te3'], TETRADYMITE['Sb2Te3']
    TETRADYMITE[mat] = ('Bi', 'Te', *[(1 - y) * p + y * q for p, q in zip(a0[2:], b0[2:])])
    EG_EXP[mat] = TETRADYMITE[mat][6]
    _, _, pseudo = env()
    name = f'BiSb_y{y:.2f}_r'
    f = os.path.join(pseudo, name + '.upf')
    if not os.path.exists(f):
        vx = os.environ.get('VIRTUAL_X', os.path.expanduser('~/opt/qe_xc/upflib/virtual_v2.x'))
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            inp = f"{os.path.join(pseudo, 'Bi-d_r.upf')}\n{os.path.join(pseudo, 'Sb-d_r.upf')}\n{1 - y}\n"
            subprocess.run(vx, shell=True, cwd=td, input=inp, text=True, check=True, capture_output=True)
            os.replace(os.path.join(td, 'NewPseudo.UPF'), f)
    PSEUDO['Bi'] = name           # the cation site carries the VCA pseudopotential (label stays 'Bi'; mass irrelevant unrelaxed)


# ----------------------------------------------------------------------------------------------------------------- structures
def tetradymite(mat):
    A, B, a, c, zA, zB, _ = TETRADYMITE[mat]
    return crystal([A, B, B], basis=[(0, 0, zA), (0, 0, 0), (0, 0, zB)], spacegroup=166, cellpar=[a, a, c, 90, 90, 120],
                   primitive_cell=False)


def srsn2as2():
    z = json.load(open(os.path.join(HERE, '..', '..', '..', 'dft', 'SrSn2As2', 'expt_z.json')))
    return crystal(['Sr', 'Sn', 'As'], basis=[(0, 0, 0), (0, 0, z['zSn']), (0, 0, z['zAs'])], spacegroup=166,
                   cellpar=[4.204, 4.204, 26.728, 90, 90, 120], primitive_cell=False)


def primitive(atoms):
    from ase.spacegroup import get_spacegroup  # noqa: F401  (spglib used below when available)
    try:
        import spglib
        lat, pos, num = spglib.find_primitive((atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers), symprec=1e-3)
        return Atoms(numbers=num, cell=lat, scaled_positions=pos, pbc=True)
    except Exception:
        return atoms


def bulk_cell(mat):
    from bpe_align import CIF, cell as cif_cell              # COD structures of the 2026-12-19 shortlist (FeSi2, Mg2Si, ...)
    if mat in CIF:
        return cif_cell(mat)
    if mat in ('Si', 'Ge'):
        return bulk(mat, 'diamond', a={'Si': 5.431, 'Ge': 5.658}[mat])
    if mat == 'InAs':
        return bulk('InAs', 'zincblende', a=6.058)
    if mat in ZB:                                            # bulk only (HSE edge shifts of the wide-screen bridge legs)
        return bulk(mat, 'zincblende', a=ZB[mat])
    if mat == 'SnTe':
        return bulk('SnTe', 'rocksalt', a=6.320)
    if mat in TETRADYMITE:
        return primitive(tetradymite(mat))
    if mat == 'SrSn2As2':
        return primitive(srsn2as2())
    if mat in VDW:                                           # 1T (CdI2-type) vdW crystals; internal z relaxed in bulk first
        A, X, a, c, z, _ = VDW[mat]
        return BULK_RELAXED.get(mat) or crystal([A, X], basis=[(0, 0, 0), (1 / 3, 2 / 3, z)], spacegroup=164,
                                                cellpar=[a, a, c, 90, 90, 120])
    if mat == 'SrCd2Sb2':                                    # PBE vc-relax (srcd2sb2_bulk.py), CaAl2Si2 type, 5 atoms
        return crystal(['Sr', 'Cd', 'Sb'], basis=[(0, 0, 0), (1 / 3, 2 / 3, 0.6316784), (1 / 3, 2 / 3, 0.2462225)],
                       spacegroup=164, cellpar=[4.709927, 4.709927, 7.724530, 90, 90, 120])
    raise KeyError(mat)


def passivate_H(slab, el, nn, dH):
    """Add H to under-coordinated surface atoms of a tetrahedral slab, along the missing bond directions."""
    while True:                              # drop atoms bonded once (a bad cut leaves them with 3 dangling bonds)
        i = neighbor_list('i', slab, nn * 1.15)
        cnt = np.bincount(i, minlength=len(slab))
        bad = [k for k in range(len(slab)) if cnt[k] < 2]
        if not bad:
            break
        del slab[bad]
    i, j, D = neighbor_list('ijD', slab, nn * 1.15)
    add = []
    for a in range(len(slab)):
        vec = D[i == a]
        if len(vec) >= 4:
            continue
        u = vec / np.linalg.norm(vec, axis=1)[:, None]
        if len(vec) == 3:                    # one dangling bond: opposite to the sum of the three bonds
            d = -u.sum(0); d /= np.linalg.norm(d)
            add.append(slab.positions[a] + dH * d)
    for p in add:
        slab += Atoms('H', positions=[p])
    return slab


def layer_cut(conv, n_period, period_c, gap_axis_tol=0.5):
    """Slab of n_period periods of a layered hexagonal cell, cut in its largest interlayer gap, with vacuum."""
    rep = conv.repeat((1, 1, math.ceil(n_period * period_c / conv.cell.lengths()[2]) + 1))
    z = rep.positions[:, 2]
    zs = np.sort(np.unique(np.round(z, 3)))
    gaps = np.diff(zs)
    g = np.argmax(gaps[: len(zs) // 3]) if len(zs) > 3 else 0
    z0 = zs[g] + 0.5 * gaps[g]
    keep = (z > z0) & (z < z0 + n_period * period_c)
    s = rep[keep]
    s.positions[:, 2] -= s.positions[:, 2].min()
    cell = s.cell.copy(); cell[2] = [0, 0, s.positions[:, 2].max() + VAC]
    s.set_cell(cell); s.center(axis=2); s.pbc = True
    return s


NQL = 4                     # tetradymite slab thickness (quintuple layers); --nql for convergence


TERM = 'halfSr'             # SrSn2As2 faces: 'halfSr' (stoichiometric) or 'As' (Sr-free, Sn2As2/As-terminated); --term
SURF = None                 # '001': Si/Ge(001)-H 2x1 monohydride instead of (111)-H (--surface)
NK = None                   # pw.x -nk (default min(np, 2)); --nk 1 cuts memory for big slabs (no per-pool FFT/Davidson copies)
MEM_GB = 0                  # --mem-gb: wait until this much RAM is available before each pw.x launch (shared 4-core box)


def wait_mem(gb, poll=60):
    """Block until MemAvailable >= gb (another lane may be using the RAM; an OOM kill loses the whole SCF)."""
    import time
    while gb > 0:
        avail = int(next(l for l in open('/proc/meminfo') if l.startswith('MemAvailable')).split()[1]) / 1e6
        if avail >= gb:
            return
        print(f'waiting for {gb} GB RAM (available {avail:.1f})', flush=True)
        time.sleep(poll)


def dimer001_slab(el, nlayers=16):
    """Symmetric (001)-H 2x1 monohydride slab of Si or Ge: the orientation of real CCD wafers (the thinned backside is (001)).
    Each surface atom pairs with its neighbour along its dangling bonds into a dimer and keeps one H, tilted ~21 deg away from
    its partner. An even number of layers puts the dangling bonds of both faces along the same axis (y here, since bonds alternate
    x/y from layer to layer), so one 1x2 cell holds one dimer per face. Starting geometry only: the slab is relaxed."""
    assert nlayers % 2 == 0
    a = {'Si': 5.431, 'Ge': 5.658}[el]
    d_dim, d_H = {'Si': (2.40, 1.48), 'Ge': (2.50, 1.53)}[el]
    s = diamond100(el, size=(1, 2, nlayers), a=a, vacuum=VAC / 2, orthogonal=True)
    z = np.round(s.positions[:, 2], 3)
    out, H = s.copy(), []
    for zz, up in ((z.max(), 1.0), (z.min(), -1.0)):
        idx = np.where(z == zz)[0]
        assert len(idx) == 2
        nxt = np.where(np.isclose(z, zz - up * a / 4, atol=0.01))[0]          # the layer bonded to this face
        dv = s.positions[nxt] - s.positions[idx[0]]
        dv -= np.round(dv / s.cell.lengths()) * s.cell.lengths() * [1, 1, 0]
        bonded = dv[np.linalg.norm(dv, axis=1) < 2.6]
        assert np.allclose(bonded[:, 1], 0, atol=0.01), 'face bonds must lie along x so that dangling bonds lie along y'
        iA, iB = sorted(idx, key=lambda i: s.positions[i, 1])
        delta = (s.positions[iB, 1] - s.positions[iA, 1] - d_dim) / 2
        out.positions[iA, 1] += delta; out.positions[iB, 1] -= delta
        th = math.radians(21.0)
        for i, sgn in ((iA, -1.0), (iB, 1.0)):                               # tilt away from the partner
            H.append(out.positions[i] + d_H * np.array([0.0, sgn * math.sin(th), up * math.cos(th)]))
    out += Atoms('H' * len(H), positions=H)
    out.center(vacuum=VAC / 2, axis=2)
    return out


def slab_cell(mat):
    """Returns (slab, macro-average windows in A)."""
    if mat in ('Si', 'Ge') and SURF == '001':
        return dimer001_slab(mat), [{'Si': 5.431, 'Ge': 5.658}[mat] / 4]
    if mat in ('Si', 'Ge'):
        a = {'Si': 5.431, 'Ge': 5.658}[mat]
        s = surface(bulk(mat, 'diamond', a=a), (1, 1, 1), 9, vacuum=VAC / 2)   # 9 x 2 planes -> 8 bilayers after the cut
        s = passivate_H(s, mat, a * math.sqrt(3) / 4, 1.48 if mat == 'Si' else 1.53)
        s.center(vacuum=VAC / 2, axis=2)
        return s, [a / math.sqrt(3)]
    if mat == 'InAs' or mat in ZB:
        # ase.build.surface takes Miller indices in the basis of the cell it is given: for the primitive fcc cell, cubic (110)
        # is (1,1,2) and cubic (001) is (1,1,0). (Passing (1,1,0) here built a POLAR InAs(001) slab: 1.4 eV ripple, vacuum field.)
        a = 6.058 if mat == 'InAs' else ZB[mat]                # other zincblendes: same nonpolar (110) cleavage slab
        s = surface(bulk(mat, 'zincblende', a=a), (1, 1, 2), 9, vacuum=VAC / 2)   # cubic (110): 1 cation + 1 anion per plane
        return s, [a * math.sqrt(2) / 4]
    if mat == 'SnTe':
        s = surface(bulk('SnTe', 'rocksalt', a=6.320), (1, 1, 0), 7, vacuum=VAC / 2)   # cubic (001), primitive 1x1: Sn + Te per plane
        return s, [6.320 / 2]
    if mat in TETRADYMITE:
        c = TETRADYMITE[mat][3]
        return layer_cut(tetradymite(mat), NQL, c / 3), [c / 3]
    if mat == 'SrSn2As2':
        return srsn2as2_slab(term=TERM), [26.728 / 3]
    if mat in VDW:
        c = VDW[mat][3]
        return layer_cut(bulk_cell(mat), NQL, c), [c]
    raise KeyError(mat)


def srsn2as2_slab(n_blocks=3, term='halfSr'):
    """Stoichiometric, Sr-half-terminated SrSn2As2(0001) slab in a 2x1 surface cell: n Sn2As2 blocks, n-1 full Sr layers inside,
    one Sr (half layer) on each face. Charge-neutral and non-polar on average (Sr2+ halves balance (Sn2As2)2-).
    term='As': both face Sr layers removed, so each face ends on the As plane of a Sn2As2 block (Sr-free, 4 electrons short of
    stoichiometry, i.e. hole-doped). Brackets the electropositive half-Sr surface dipole from the other side."""
    conv = srsn2as2().repeat((2, 1, 2))
    z = conv.positions[:, 2]
    sr = np.where(conv.get_chemical_symbols() == np.array('Sr'))[0] if False else \
        np.array([k for k, s in enumerate(conv.get_chemical_symbols()) if s == 'Sr'])
    zsr = np.sort(np.unique(np.round(z[sr], 3)))
    lo, hi = zsr[0], zsr[n_blocks]
    keep = (z > lo - 0.1) & (z < hi + 0.1)
    s = conv[keep]
    zz = s.positions[:, 2]
    sym = s.get_chemical_symbols()
    drop = []
    for zt in (lo, hi):
        idx = [k for k in range(len(s)) if sym[k] == 'Sr' and abs(zz[k] - zt) < 0.1]
        drop.extend(idx if term == 'As' else idx[:1])
    del s[drop]
    s.positions[:, 2] -= s.positions[:, 2].min()
    cell = s.cell.copy(); cell[2] = [0, 0, s.positions[:, 2].max() + VAC]
    s.set_cell(cell); s.center(axis=2); s.pbc = True
    return s


# ---------------------------------------------------------------------------------------------------------------------- QE
def run(tag, text, np_, wd, prog='pw.x'):
    qe, mpi, _ = env()
    inp, out, done = (os.path.join(wd, f'{tag}.{s}') for s in ('in', 'out', 'done'))
    if not os.path.exists(done):
        open(inp, 'w').write(text)
        if prog == 'pw.x':
            wait_mem(MEM_GB)
        if prog == 'pw.x' and np_ > 1:
            cmd = f'cd {wd} && {mpi} -np {np_} {qe}/{prog} -nk {NK or min(np_, 2)} -in {tag}.in > {tag}.out 2>&1'
        else:
            cmd = f'cd {wd} && {qe}/{prog} -in {tag}.in > {tag}.out 2>&1'
        rc = subprocess.run(cmd, shell=True).returncode
        if rc and not (prog == 'pw.x' and 'maximum number of steps has been reached' in open(out).read()):  # nstep cap: exit 3
            raise subprocess.CalledProcessError(rc, cmd)
        if prog == 'pw.x' and 'convergence NOT achieved' in open(out).read():   # pw.x exits 0 even then
            raise RuntimeError(f'{wd}/{tag}: SCF not converged')
        open(done, 'w').close()
    return open(out).read()


def zval(el):
    _, _, pseudo = env()
    import re
    txt = open(os.path.join(pseudo, PSEUDO[el] + '.upf')).read(20000)
    return float(re.search(r'z_valence="\s*([0-9.Ee+-]+)', txt).group(1))


def pw_text(tag, atoms, kpts, calc='scf', soc=False, slab=False, relax=False, extra_sys='', fixed=None, ctrl_extra=''):
    _, _, pseudo = env()
    extra_sys += EXTRA_SYS
    if not slab and 'nbnd' not in extra_sys:          # bulk: a few empty bands so the gap is reported
        ne = sum(zval(e) for e in atoms.get_chemical_symbols())
        extra_sys += f", nbnd={int(round(ne)) + 8 if soc else int(round(ne / 2)) + 4}"
    sym = atoms.get_chemical_symbols()
    els = sorted(set(sym), key=sym.index)
    from ase.data import atomic_masses, atomic_numbers
    sysx = ", noncolin=.true., lspinorb=.true." if soc else ''
    # no dipole correction: every slab here is (near-)symmetric, the two vacuum levels are checked (V_vac_hi vs V_vac_lo),
    # and the sawtooth field stalled the Ge(111)-H SCF at ~6e-4 Ry
    ctrl = ctrl_extra
    # slabs: small cold smearing. PBE closes or nearly closes the gaps of Ge, InAs, SnTe and the tellurides, and surface
    # states then stall a fixed-occupation SCF (Ge(111)-H: 52 iterations stuck at 1e-3 Ry). The VBM is still taken by band index.
    occ = "occupations='smearing', smearing='mv', degauss=0.005" if (slab or SMEAR_BULK) else "occupations='fixed'"
    t = [f"&control\n  calculation='{'relax' if relax else calc}', prefix='{tag}', outdir='./tmp_{tag}', pseudo_dir='{pseudo}',\n"
         f"  disk_io='nowf', {ctrl} forc_conv_thr={'3d-3' if slab else '1d-3'}, etot_conv_thr=1d-4\n/\n",
         f"&system\n  ibrav=0, nat={len(sym)}, ntyp={len(els)}, ecutwfc={ECUT}, {occ}, nosym=.false. {sysx} {extra_sys}\n/\n",
         f"&electrons\n  conv_thr={'1d-8' if slab else '1d-9'}, mixing_beta={0.15 if slab else 0.3}, mixing_mode='local-TF', mixing_ndim=12\n/\n"]
    if relax:
        t.append("&ions\n/\n")
    t.append('ATOMIC_SPECIES\n' + ''.join(f'  {e} {atomic_masses[atomic_numbers[e]]:.3f} {PSEUDO[e]}.upf\n' for e in els))
    t.append('CELL_PARAMETERS angstrom\n' + ''.join(f'  {v[0]:.10f} {v[1]:.10f} {v[2]:.10f}\n' for v in atoms.cell))
    fx = fixed if fixed is not None else [False] * len(sym)
    t.append('ATOMIC_POSITIONS angstrom\n' + ''.join(f'  {s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}' + (' 0 0 0' if f else '') + '\n'
                                                      for s, p, f in zip(sym, atoms.positions, fx)))
    t.append('K_POINTS automatic\n  ' + ' '.join(str(k) for k in kpts) + ' 0 0 0\n')
    return ''.join(t)


def kgrid(atoms, dens=30.0, slab=False):
    L = atoms.cell.lengths()
    k = [max(1, int(math.ceil(dens / l))) for l in L]
    if slab:
        k[2] = 1
    return k


def xml(wd, tag):
    return ET.parse(os.path.join(wd, f'tmp_{tag}', f'{tag}.save', 'data-file-schema.xml')).getroot()


def edges(wd, tag, soc):
    x = xml(wd, tag)
    ne = int(round(float(x.find('.//nelec').text)))
    nocc = ne if soc else ne // 2
    vb, cb = -1e9, 1e9
    for ks in x.iter('ks_energies'):
        ev = np.array(ks.find('eigenvalues').text.split(), float) * 2 * RY
        vb = max(vb, ev[nocc - 1])
        if len(ev) > nocc:
            cb = min(cb, ev[nocc])
    return vb, cb


def potential(wd, tag):
    txt = (f"&inputpp\n  prefix='{tag}', outdir='./tmp_{tag}', filplot='{tag}.pot', plot_num=11\n/\n"
           f"&plot\n  iflag=3, output_format=6, fileout='{tag}.cube', nfile=1, filepp(1)='{tag}.pot', weight(1)=1.0\n/\n")
    run(f'pp_{tag}', txt, 1, wd, prog='pp.x')
    from ase.io.cube import read_cube_data
    data, atoms = read_cube_data(os.path.join(wd, f'{tag}.cube'))
    return data * RY, atoms


def macro(planar, L, windows):
    """Macroscopic average: planar average convolved with box windows of exact width w (A), done in Fourier space
    (multiply by sinc(q w / 2)), so a window need not be a whole number of grid steps (a 1 % mismatch leaves ~0.1 eV
    ripple)."""
    n = len(planar)
    q = 2 * np.pi * np.fft.fftfreq(n, d=L / n)
    F = np.fft.fft(planar)
    for w in windows:
        F = F * np.sinc(q * w / (2 * np.pi))          # numpy sinc(x) = sin(pi x)/(pi x)
    return np.real(np.fft.ifft(F))


def resume_positions(wd, tag, atoms):
    """Container resets kill long relaxations: restart from the last ATOMIC_POSITIONS block written by any earlier,
    unfinished run (the outputs accumulate in <tag>.out.prev across restarts). The block is parsed directly, because ASE
    cannot read a truncated pw.x output."""
    out, prev, done = (os.path.join(wd, f'{tag}.{s}') for s in ('out', 'out.prev', 'done'))
    if os.path.exists(done):
        return atoms
    if os.path.exists(out):
        with open(prev, 'a') as f:
            f.write(open(out).read())
    if not os.path.exists(prev):
        return atoms
    lines = open(prev).read().splitlines()
    starts = [i for i, l in enumerate(lines) if l.startswith('ATOMIC_POSITIONS (angstrom)')]
    for i in reversed(starts):
        block = lines[i + 1: i + 1 + len(atoms)]
        try:
            pos = np.array([[float(x) for x in l.split()[1:4]] for l in block])
            syms = [l.split()[0] for l in block]
        except (ValueError, IndexError):
            continue
        if pos.shape == (len(atoms), 3) and syms == atoms.get_chemical_symbols():
            atoms = atoms.copy(); atoms.positions = pos
            break
    return atoms


def freeze_center(ideal, cur, n):
    """Fix the n central atomic planes at their ideal bulk positions (experimental lattice constant) so the slab interior is
    the bulk reference exactly. With every ion free, a slab whose in-plane cell is the experimental one expands along z where
    PBE wants a larger lattice (CdSe (110): interior planes 2.149 -> 2.21 A after 18 BFGS steps, 2026-12-21); its interior is
    then a strained crystal, not the cubic bulk whose Ev - Vbar is used. The outer planes keep their relaxed geometry,
    translated with the outermost frozen plane on their side. Returns (atoms, fixed flags)."""
    z = ideal.positions[:, 2]
    planes = []
    for i in np.argsort(z):
        if planes and z[i] - z[planes[-1][-1]] < 0.3:
            planes[-1].append(i)
        else:
            planes.append([i])
    c = len(planes) // 2
    lo, hi = c - n // 2, c - n // 2 + n - 1
    fixed = np.zeros(len(ideal), bool)
    for pl in planes[lo:hi + 1]:
        fixed[pl] = True
    pos = cur.positions.copy()
    for ref, members in ((planes[lo], [i for pl in planes[:lo] for i in pl]), (planes[hi], [i for pl in planes[hi + 1:] for i in pl])):
        pos[members] = cur.positions[members] - (cur.positions[ref] - ideal.positions[ref]).mean(axis=0)
    pos[fixed] = ideal.positions[fixed]
    out = cur.copy(); out.positions = pos
    return out, [bool(f) for f in fixed]


def clean(wd, tag):
    """Keep only the xml (band energies) of a finished run: the wavefunctions are not needed and the disk is small."""
    d = os.path.join(wd, f'tmp_{tag}')
    if not os.path.isdir(d):
        return
    for root, _, files in os.walk(d):
        for f in files:
            if not f.endswith('.xml'):
                os.remove(os.path.join(root, f))


# --------------------------------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mat', required=True)
    ap.add_argument('--work', default=os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'ip'))
    ap.add_argument('--np', type=int, default=4)
    ap.add_argument('--no-relax', action='store_true')
    ap.add_argument('--nql', type=int, default=4, help='tetradymite slab thickness; != 4 is stored as <mat>_<n>QL')
    ap.add_argument('--surface', choices=['111', '001'], help="Si/Ge: '001' = (001)-H 2x1 monohydride (stored as <mat>_001)")
    ap.add_argument('--term', default='halfSr', choices=['halfSr', 'As'], help="SrSn2As2 face termination (use with --label)")
    ap.add_argument('--freeze-center', type=int, default=0, help='fix the N central atomic planes at bulk positions '
                    '(zincblende (110) slabs whose PBE lattice exceeds the experimental one: CdSe, CdS)')
    ap.add_argument('--label', help='extra result key suffix for a geometry variant, e.g. InAs_ideal (own work dir)')
    ap.add_argument('--nk', type=int, help='pw.x k-point pools (default min(np, 2)); 1 = least memory')
    ap.add_argument('--mem-gb', type=float, default=0, help='wait for this much available RAM before each pw.x run')
    ap.add_argument('--sr', action='store_true', help='scalar-relativistic PseudoDojo set (<El>.upf in $IFX_PSEUDO_SR, default '
                    '$DMT_WORK/interfaces/pseudo), no SOC bulk run (dSOC_VBM = 0, flagged); for elements without an FR file')
    ap.add_argument('--vdw', action='store_true', help="Grimme D3 dispersion in every run (layered vdW crystals)")
    ap.add_argument('--relax-bulk', action='store_true', help='relax the internal bulk coordinates (fixed experimental cell) first')
    a = ap.parse_args()
    global NQL, SURF, NK, MEM_GB, TERM, EXTRA_SYS
    if a.sr:
        os.environ['IFX_PSEUDO_FR'] = os.environ.get('IFX_PSEUDO_SR', os.path.join(
            os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'pseudo'))
        for el in list(PSEUDO) + ['Pt', 'Pd', 'S', 'Cd', 'Zn', 'Hg', 'Ga', 'Al', 'P', 'Mo', 'Fe', 'Mg', 'Cr']:
            PSEUDO[el] = el
    global SMEAR_BULK
    SMEAR_BULK = a.mat in VDW
    if a.vdw:
        EXTRA_SYS = ", vdw_corr='dft-d3'"
    mat = a.mat; NQL = a.nql; SURF = a.surface; NK = a.nk; MEM_GB = a.mem_gb; TERM = a.term
    ensure_mat(mat)
    key = mat + (f'_{NQL}QL' if NQL != 4 else '') + (f'_{SURF}' if SURF == '001' else '') + (f'_{a.label}' if a.label else '')
    wd = os.path.join(a.work, key); os.makedirs(wd, exist_ok=True)
    res = dict(mat=key, nql=NQL, surface=SURF, label=a.label, term=TERM if mat == 'SrSn2As2' else None, ecut_Ry=ECUT, pseudo='PseudoDojo v0.4 PBE FR (ONCV)', Eg_exp=EG_EXP[mat])

    # 0. optional: relax the internal bulk coordinates at the fixed experimental cell (so slab interior and bulk agree)
    if a.relax_bulk:
        B0 = bulk_cell(mat)
        run('bulk_relax', pw_text('bulk_relax', B0, kgrid(B0, 48.0), relax=True), a.np, wd)
        from ase.io import read as aread
        B1 = aread(os.path.join(wd, 'bulk_relax.out'), format='espresso-out', index=-1)
        B0.positions = B1.positions
        BULK_RELAXED[mat] = B0
        res['bulk_relaxed_frac_z'] = [float(x) for x in B0.get_scaled_positions()[:, 2]]
        clean(wd, 'bulk_relax')
    res['pseudo'] = 'PseudoDojo v0.4 PBE SR (ONCV), no SOC' if a.sr else res['pseudo']
    res['vdw_corr'] = 'dft-d3' if a.vdw else None

    # 1. bulk, scalar-relativistic and with SOC: [Ev - Vbar]
    B = bulk_cell(mat)
    kb = kgrid(B, 48.0)
    for soc in ((False,) if a.sr else (False, True)):
        tag = f'bulk_{"fr" if soc else "sr"}'
        run(tag, pw_text(tag, B, kb, soc=soc), a.np, wd)
        if not os.path.exists(os.path.join(wd, f'{tag}.cube')):
            potential(wd, tag)
        v, _ = potential(wd, tag)
        vb, cb = edges(wd, tag, soc)
        res[f'{tag}_Ev_minus_Vbar'] = float(vb - v.mean())
        res[f'{tag}_gap_PBE'] = float(cb - vb)
        clean(wd, tag)
    res['dSOC_VBM'] = 0.0 if a.sr else res['bulk_fr_Ev_minus_Vbar'] - res['bulk_sr_Ev_minus_Vbar']
    res['soc_skipped'] = bool(a.sr)

    # 2. slab (scalar-relativistic; ions relaxed), potential lineup to vacuum
    S, windows = slab_cell(mat)
    res['slab_natoms'] = len(S); res['slab_formula'] = S.get_chemical_formula()
    tag = 'slab'
    ks = kgrid(S, 30.0, slab=True)
    S0 = S.copy()
    S = resume_positions(wd, tag, S)
    fixed = None
    if a.freeze_center and not a.no_relax:
        S, fixed = freeze_center(S0, S, a.freeze_center)
        res['slab_frozen_center_planes'] = a.freeze_center
    # Optional step cap (file <wd>/slab.maxsteps: total ionic steps across restarts, as in qe_offset.relax_capped). Written by
    # hand once consistent snapshots (slab_snapshot.py) show Ev_vac stable to a few meV while BFGS still crawls. At nstep BFGS
    # stops without moving the ions, so the density and positions on disk belong to the same step.
    prev, capf = os.path.join(wd, 'slab.out.prev'), os.path.join(wd, 'slab.maxsteps')
    done_steps = open(prev).read().count('\n!') if os.path.exists(prev) else 0
    ctrl = ''
    if not a.no_relax and os.path.exists(capf) and not os.path.exists(os.path.join(wd, 'slab.done')):
        ctrl = f'nstep={max(1, int(open(capf).read().split()[0]) - done_steps)},'
        print(f'slab relax capped: {done_steps} ionic steps done, {ctrl}', flush=True)
    run(tag, pw_text(tag, S, ks, slab=True, relax=not a.no_relax, fixed=fixed, ctrl_extra=ctrl), a.np, wd)
    if not a.no_relax:
        txt = open(os.path.join(wd, 'slab.out')).read()
        tf = [l for l in txt.splitlines() if 'Total force' in l]
        res['slab_relax'] = dict(converged='bfgs converged' in txt, capped='maximum number of steps has been reached' in txt,
                                 steps=done_steps + txt.count('\n!'), total_force_final=float(tf[-1].split()[3]) if tf else None)
    v, atoms = potential(wd, tag)
    L = atoms.cell.lengths()[2]
    planar = v.mean(axis=(0, 1))
    n = len(planar); z = np.arange(n) * L / n
    zat = np.sort(atoms.positions[:, 2] % L)
    # slab occupies [zat.min, zat.max] (centred, no wrap); vacuum level: mean planar potential in the middle half of the vacuum
    zmin, zmax = zat.min(), zat.max()
    vac_mid = (zmax + (zmin + L)) / 2.0
    dist = np.abs(((z - vac_mid + L / 2) % L) - L / 2)
    vac_width = L - (zmax - zmin)
    in_vac = dist < 0.25 * vac_width
    # two sides separately (a residual dipole shows up as a difference)
    side_hi = in_vac & (((z - vac_mid) % L) < L / 2)
    side_lo = in_vac & ~side_hi
    V_vac_hi, V_vac_lo = float(planar[side_hi].mean()), float(planar[side_lo].mean())
    mac = macro(planar, L, windows)
    zc = 0.5 * (zmin + zmax)
    Vmid = float(np.interp(zc, z, mac))
    V_vac = 0.5 * (V_vac_hi + V_vac_lo)
    res.update(V_vac_hi=V_vac_hi, V_vac_lo=V_vac_lo, Vmacro_mid=Vmid, windows_A=windows,
               macro_flatness_eV=float(np.ptp(np.interp(zc + np.linspace(-1, 1, 9) * 0.15 * (zmax - zmin), z, mac))))
    Ev_sr = res['bulk_sr_Ev_minus_Vbar'] + Vmid - V_vac
    res['Ev_vac_SR'] = Ev_sr
    res['Ev_vac'] = Ev_sr + res['dSOC_VBM']
    res['Ec_vac_expgap'] = res['Ev_vac'] + EG_EXP[mat]
    clean(wd, tag)
    json.dump(res, open(os.path.join(wd, 'ip.json'), 'w'), indent=1)
    allr = json.load(open(RESULTS)) if os.path.exists(RESULTS) else {}
    allr[key] = res
    json.dump(allr, open(RESULTS, 'w'), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
