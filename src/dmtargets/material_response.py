"""Material response package (MRP): the hand-off file between the DFT chain and any DM-rate code (ours, CCDarkSens).

One HDF5 file per (material, method) holding everything a DM-electron scattering / absorption rate needs from the target:

    /                attrs: schema='dmtargets-material-response', schema_version=1
    /meta            attrs: material, formula, density_g_cm3, cell_volume_A3, cell_mass_eV, n_atoms,
                            E_gap_eV (gap of the response below, i.e. after any scissor), scissor_eV, e_eh_eV (mean energy per
                            e-h pair, for the ionization model), xc, code, method, eta_eV, k_grid, created,
                            structure (JSON: cell, symbols, scaled positions, source), provenance (JSON: git commit, scripts, inputs)
    /elf             datasets: q_invA [nq] (|q+G|, 1/Angstrom, increasing), omega_eV [nw] (increasing),
                               elf [nq, nw] = direction-averaged Im[-1/eps(q, omega)] (dimensionless),
                               optional eps_re, eps_im [nq, nw] (direction-averaged eps, DarkELF order), counts [nq]
                     attrs:    averaging ('elf' | 'eps'), local_fields (bool), notes
    /optical         optional datasets: omega_eV [nw], elf [nw] (q -> 0, direction-averaged), eps_re, eps_im

Units: q in 1/Angstrom (1/A = 1973.27 eV), omega in eV. The ELF is zero below E_gap_eV by construction of the rate codes (they
integrate omega >= E_gap); the stored table is not modified.

Readers: MaterialResponse.load(path); .elf_fn() gives elf(Q_eV, W_eV) for dmtargets.rates; .to_darkelf(dir) writes DarkELF-format
tables; integrations/ccdarksens/elf (CCDarkSens backend 'elf') reads the file directly.
"""
from __future__ import annotations

import datetime
import json
import os
import subprocess
from dataclasses import dataclass, field

import numpy as np

HBARC_EV_A = 1973.2698          # eV * Angstrom
SCHEMA = 'dmtargets-material-response'
SCHEMA_VERSION = 1
AMU_EV = 931.49410242e6


def _git_commit():
    try:
        return subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True,
                              cwd=os.path.dirname(os.path.abspath(__file__))).stdout.strip() or None
    except OSError:
        return None


@dataclass
class MaterialResponse:
    material: str
    q_invA: np.ndarray
    omega_eV: np.ndarray
    elf: np.ndarray                          # [nq, nw]
    density_g_cm3: float
    E_gap_eV: float
    e_eh_eV: float | None = None
    formula: str = ''
    cell_volume_A3: float | None = None
    cell_mass_eV: float | None = None
    n_atoms: int | None = None
    scissor_eV: float = 0.0
    xc: str = ''
    code: str = ''
    method: str = ''
    eta_eV: float | None = None
    k_grid: tuple = ()
    eps_re: np.ndarray | None = None
    eps_im: np.ndarray | None = None
    counts: np.ndarray | None = None
    averaging: str = 'elf'
    local_fields: bool = True
    notes: str = ''
    optical: dict | None = None              # {'omega_eV':..., 'elf':..., optional 'eps_re', 'eps_im'}
    structure: dict = field(default_factory=dict)
    provenance: dict = field(default_factory=dict)

    # ---------------------------------------------------------------- checks
    def validate(self):
        q, w, W = np.asarray(self.q_invA), np.asarray(self.omega_eV), np.asarray(self.elf)
        assert q.ndim == w.ndim == 1 and W.shape == (q.size, w.size), f'elf shape {W.shape} != ({q.size}, {w.size})'
        assert np.all(np.diff(q) > 0) and np.all(np.diff(w) > 0), 'q and omega grids must be strictly increasing'
        assert np.all(np.isfinite(W)), 'elf contains NaN/inf (fill empty |q| shells before packaging)'
        assert self.density_g_cm3 > 0 and self.E_gap_eV >= 0
        for a in ('eps_re', 'eps_im'):
            if getattr(self, a) is not None:
                assert np.shape(getattr(self, a)) == W.shape
        return self

    # ---------------------------------------------------------------- I/O
    def save(self, path):
        import h5py
        self.validate()
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        prov = {'git_commit': _git_commit(), **self.provenance}
        with h5py.File(path, 'w') as f:
            f.attrs['schema'] = SCHEMA; f.attrs['schema_version'] = SCHEMA_VERSION
            m = f.create_group('meta')
            for k in ('material', 'formula', 'xc', 'code', 'method', 'averaging', 'notes'):
                m.attrs[k] = getattr(self, k) or ''
            for k in ('density_g_cm3', 'E_gap_eV', 'scissor_eV'):
                m.attrs[k] = float(getattr(self, k))
            for k in ('e_eh_eV', 'cell_volume_A3', 'cell_mass_eV', 'eta_eV'):
                if getattr(self, k) is not None:
                    m.attrs[k] = float(getattr(self, k))
            if self.n_atoms is not None:
                m.attrs['n_atoms'] = int(self.n_atoms)
            m.attrs['k_grid'] = np.asarray(self.k_grid, dtype=int)
            m.attrs['local_fields'] = bool(self.local_fields)
            m.attrs['created'] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
            m.attrs['structure'] = json.dumps(self.structure)
            m.attrs['provenance'] = json.dumps(prov)
            g = f.create_group('elf')
            g.create_dataset('q_invA', data=np.asarray(self.q_invA, float))
            g.create_dataset('omega_eV', data=np.asarray(self.omega_eV, float))
            g.create_dataset('elf', data=np.asarray(self.elf, float), compression='gzip')
            for k in ('eps_re', 'eps_im', 'counts'):
                if getattr(self, k) is not None:
                    g.create_dataset(k, data=np.asarray(getattr(self, k), float), compression='gzip')
            if self.optical:
                o = f.create_group('optical')
                for k, v in self.optical.items():
                    o.create_dataset(k, data=np.asarray(v, float))
        return path

    @classmethod
    def load(cls, path):
        import h5py
        with h5py.File(path, 'r') as f:
            if f.attrs.get('schema') != SCHEMA:
                raise ValueError(f'{path}: not a {SCHEMA} file')
            m, g = f['meta'].attrs, f['elf']
            opt = {k: f['optical'][k][()] for k in f['optical']} if 'optical' in f else None
            get = lambda k: (float(m[k]) if k in m else None)
            return cls(material=str(m['material']), formula=str(m.get('formula', '')),
                       q_invA=g['q_invA'][()], omega_eV=g['omega_eV'][()], elf=g['elf'][()],
                       eps_re=g['eps_re'][()] if 'eps_re' in g else None, eps_im=g['eps_im'][()] if 'eps_im' in g else None,
                       counts=g['counts'][()] if 'counts' in g else None,
                       density_g_cm3=float(m['density_g_cm3']), E_gap_eV=float(m['E_gap_eV']), e_eh_eV=get('e_eh_eV'),
                       cell_volume_A3=get('cell_volume_A3'), cell_mass_eV=get('cell_mass_eV'),
                       n_atoms=int(m['n_atoms']) if 'n_atoms' in m else None, scissor_eV=float(m.get('scissor_eV', 0.0)),
                       xc=str(m.get('xc', '')), code=str(m.get('code', '')), method=str(m.get('method', '')),
                       eta_eV=get('eta_eV'), k_grid=tuple(int(v) for v in m.get('k_grid', [])),
                       averaging=str(m.get('averaging', 'elf')), local_fields=bool(m.get('local_fields', True)),
                       notes=str(m.get('notes', '')), optical=opt,
                       structure=json.loads(m.get('structure', '{}')), provenance=json.loads(m.get('provenance', '{}')))

    # ---------------------------------------------------------------- use
    def elf_fn(self, zero_below_gap=True):
        """elf(Q, W) with Q, W in eV (dmtargets.rates convention): log-q / linear-omega interpolation, Q clamped at the table's
        q_min (the small-q ELF is flat for an insulator), zero above q_max / outside the omega range (and below E_gap)."""
        from scipy.interpolate import RegularGridInterpolator
        lq = np.log(np.asarray(self.q_invA) * HBARC_EV_A)
        ip = RegularGridInterpolator((lq, np.asarray(self.omega_eV)), np.asarray(self.elf), bounds_error=False, fill_value=0.0)
        lq0, lq1, Eg = lq[0], lq[-1], self.E_gap_eV

        def fn(Q, W):
            Q, W = np.broadcast_arrays(np.asarray(Q, float), np.asarray(W, float))
            x = np.clip(np.log(np.maximum(Q, 1e-300)), lq0, None)
            out = ip(np.stack([x, W], axis=-1))
            out = np.where(np.log(np.maximum(Q, 1e-300)) > lq1, 0.0, out)
            return np.where(W < Eg, 0.0, out) if zero_below_gap else out
        return fn

    def to_darkelf(self, outdir, name=None):
        """Write DarkELF-format tables (<name>_dmtargets.dat: 'omega[eV] k[eV] eps1 eps2' with k fastest; <name>.yaml). If only the
        ELF is stored, eps = i/W is written (eps1 = 0, eps2 = 1/W), which reproduces -Im(1/eps) = W exactly (W > 0)."""
        name = name or self.material
        os.makedirs(outdir, exist_ok=True)
        k_eV = np.asarray(self.q_invA) * HBARC_EV_A
        if self.eps_re is not None and self.eps_im is not None:
            e1, e2 = np.asarray(self.eps_re), np.asarray(self.eps_im)
        else:
            e1 = np.zeros_like(self.elf); e2 = 1.0 / np.maximum(np.asarray(self.elf), 1e-30)
        path = os.path.join(outdir, f'{name}_dmtargets.dat')
        with open(path, 'w') as f:
            f.write(f'# dmtargets material response for {self.material} ({self.method}, {self.xc}); columns omega[eV] k[eV] eps1 eps2\n')
            for j, w in enumerate(self.omega_eV):
                for i, k in enumerate(k_eV):
                    f.write(f'{w:.6e} {k:.6e} {e1[i, j]:.6e} {e2[i, j]:.6e}\n')
        with open(os.path.join(outdir, f'{name}.yaml'), 'w') as f:
            f.write(f'rhoT: {self.density_g_cm3}\nE_gap: {self.E_gap_eV}\ne0: {self.e_eh_eV if self.e_eh_eV else 0}\n')
        return path

    def summary(self):
        return (f'{self.material}: {self.method} ({self.code}, {self.xc}); q {self.q_invA[0]:.3g}-{self.q_invA[-1]:.3g} 1/A x{len(self.q_invA)}, '
                f'omega {self.omega_eV[0]:.3g}-{self.omega_eV[-1]:.3g} eV x{len(self.omega_eV)}; E_gap {self.E_gap_eV} eV, '
                f'rho {self.density_g_cm3} g/cm3, e_eh {self.e_eh_eV} eV')


# ==================================================================== constructors from existing outputs
def structure_dict(atoms, source=''):
    return dict(cell=np.asarray(atoms.cell).tolist(), symbols=atoms.get_chemical_symbols(),
                scaled_positions=atoms.get_scaled_positions().tolist(), source=source)


def cell_props(atoms):
    """(volume A^3, mass eV, density g/cm^3, formula, n_atoms) of a unit cell."""
    vol = float(atoms.get_volume()); mass_amu = float(atoms.get_masses().sum())
    return vol, mass_amu * AMU_EV, mass_amu * 1.66053906660e-24 / (vol * 1e-24), atoms.get_chemical_formula(), len(atoms)


def from_shell_blocks(material, blocks, omega, k_edges_invA, *, density_g_cm3, E_gap_eV, convention='elf', weights=None, **kw):
    """From per-q GPAW blocks (dicts with qG [N_G,3] 1/A and elf/eps_lf [N_w,N_G]) as written by dftkit.gpaw_elf / elf_repro.py:
    direction average over |q+G| shells (IBZ-weighted if weights are given), empty shells filled by linear interpolation in k."""
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'analysis'))
    from elf_repro_compare import shells
    kc, W, cnt = shells(blocks, omega, k_edges_invA, convention, lf=True, weights=weights)
    # shells beyond the largest computed |q+G| (response cutoff) are NOT extrapolated: zero them and cut the table there
    last = int(np.max(np.nonzero(np.asarray(cnt) > 0)[0]))
    kc, W, cnt = np.asarray(kc)[:last + 2], np.array(W)[:last + 2], np.asarray(cnt)[:last + 2]
    if last + 1 < len(kc):
        W[last + 1:] = 0.0                                   # one zero shell just above q_max so interpolation falls to 0
    kw.setdefault('notes', f'ELF tabulated up to the largest computed |q+G| = {kc[last]:.3f} 1/A (response cutoff); zero above')
    return MaterialResponse(material=material, q_invA=np.asarray(kc), omega_eV=np.asarray(omega), elf=np.asarray(W),
                            counts=np.asarray(cnt), density_g_cm3=density_g_cm3, E_gap_eV=E_gap_eV, averaging=convention, **kw)


def from_elf_repro_npz(npz, material, *, density_g_cm3, k_edges_invA=None, convention='elf', **kw):
    """From an elf_repro.py file (elfrep_<MAT>_k<K>{TAG}.npz): ragged qG_n / elf_n blocks, scissored TB09 RPA with local fields."""
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'analysis'))
    from elf_repro_compare import load_blocks
    d, blocks = load_blocks(npz)
    edges = np.arange(0.0, 5.01, 0.05) if k_edges_invA is None else k_edges_invA
    kw.setdefault('eta_eV', float(d['eta']) if 'eta' in d else None)
    kw.setdefault('scissor_eV', float(d['eshift']) if 'eshift' in d else 0.0)
    kw.setdefault('k_grid', (int(d['K']),) * 3 if 'K' in d else ())
    kw.setdefault('code', 'GPAW'); kw.setdefault('xc', 'TB09'); kw.setdefault('method', 'RPA+LFE, scissor')
    kw.setdefault('provenance', {'source_npz': os.path.basename(npz)})
    return from_shell_blocks(material, blocks, d['omega'], edges, density_g_cm3=density_g_cm3,
                             E_gap_eV=float(d['egap']), convention=convention,
                             weights=d['weights'] if 'weights' in d else None, **kw)


def from_reference_darkelf(target, **kw):
    """From a DarkELF table via dmtargets.reference_elf (validation / cross-checks of the hand-off)."""
    from dmtargets.reference_elf import ReferenceELF
    ref = ReferenceELF.from_darkelf(target, filename=kw.pop('filename', None))
    keep = np.asarray(ref.k) > 0                                           # log-q interpolation: drop the k = 0 row
    q = np.asarray(ref.k)[keep] / HBARC_EV_A; w = np.asarray(ref.omega)
    e1, e2 = np.asarray(ref.eps1).T[keep], np.asarray(ref.eps2).T[keep]    # (nk, nw)
    elf = e2 / (e1 ** 2 + e2 ** 2)
    meta = ref.meta or {}
    return MaterialResponse(material=target, q_invA=q, omega_eV=w, elf=elf, eps_re=e1, eps_im=e2,
                            density_g_cm3=float(meta.get('rhoT', kw.pop('density_g_cm3', 0))), E_gap_eV=float(meta.get('E_gap', 0)),
                            e_eh_eV=float(meta.get('e0', 0)) or None, code='DarkELF table', method='RPA (DarkELF table)', notes=str(ref.citation or ''),
                            averaging='eps', **kw)


def richardson_eta0(a, b):
    """Zero-broadening ELF from two packages on the same grids computed with Lorentzian widths eta_a and eta_b = 2 eta_a:
    W0 = 2 W(eta_a) - W(eta_b), clipped at 0 (the near-gap loss grows linearly with eta, see T6 Sec. Si loss function).
    Validated on Si (8^3, eta 0.05/0.1 eV): DM rates vs DarkELF 1.27x (heavy) / 1.24x (light) at 1 MeV instead of 4.2x / 6.8x."""
    import copy
    assert np.allclose(a.q_invA, b.q_invA) and np.allclose(a.omega_eV, b.omega_eV), 'packages must share the (q, omega) grid'
    assert a.eta_eV and b.eta_eV and abs(b.eta_eV - 2 * a.eta_eV) < 1e-9, 'need eta_b = 2 eta_a'
    x = copy.deepcopy(a)
    x.elf = np.clip(2.0 * np.asarray(a.elf) - np.asarray(b.elf), 0.0, None)
    x.eps_re = x.eps_im = None
    x.eta_eV = 0.0
    x.method = a.method + f'; eta->0 Richardson from eta = {a.eta_eV}, {b.eta_eV} eV'
    x.provenance = {**a.provenance, 'eta_extrapolation': [a.eta_eV, b.eta_eV]}
    return x


# -------------------------------------------------------------------- QCDark2 interoperability (github.com/meganhott/QCDark2)
BOHR_A = 0.529177210903


def from_qcdark2(h5path, material, *, E_gap_eV=None, e_eh_eV=None, **kw):
    """From a QCDark2 dielectric HDF5 (epsilon[q, E] complex, angular averaged; q in alpha m_e = 1/bohr; E in eV; attrs M_cell [eV],
    V_cell [bohr^3], dE). E_gap_eV: if None, the onset of Im eps > 1e-3 at the smallest q."""
    import h5py
    with h5py.File(h5path, 'r') as f:
        eps = f['epsilon'][()]; q = f['q'][()]; E = f['E'][()]; M = float(f.attrs['M_cell']); V = float(f.attrs['V_cell'])
    q_invA = q / BOHR_A
    elf = np.where(np.abs(eps) > 0, eps.imag / np.maximum(np.abs(eps) ** 2, 1e-300), 0.0)
    if E_gap_eV is None:
        on = np.where(eps[0].imag > 1e-3)[0]
        E_gap_eV = float(E[on[0]]) if len(on) else 0.0
    vol_A3 = V * BOHR_A ** 3
    rho = M / AMU_EV * 1.66053906660e-24 / (vol_A3 * 1e-24)
    keep = E > 0                                                        # QCDark2 grids start at E = 0 (eps undefined there)
    return MaterialResponse(material=material, q_invA=q_invA, omega_eV=E[keep], elf=elf[:, keep], eps_re=eps.real[:, keep],
                            eps_im=eps.imag[:, keep], density_g_cm3=rho, E_gap_eV=E_gap_eV, e_eh_eV=e_eh_eV, cell_volume_A3=vol_A3,
                            cell_mass_eV=M, code='QCDark2 (PySCF, Gaussian basis)', method='RPA (QCDark2 table)', averaging='eps',
                            provenance={'source': os.path.basename(h5path)}, **kw)


def to_qcdark2(mrp, path, dE=None):
    """Write a MaterialResponse in QCDark2's dielectric HDF5 layout (so CCDarkSens' existing 'qcdark2' backend can read our DFT): uniform
    E grid (step dE, default 0.1 eV, from 0) and our q grid in alpha m_e. Requires eps (eps_re/eps_im); if only the ELF is stored,
    eps = i/W is written (reproduces -Im(1/eps) = W but not eps itself: only valid for codes that use the ELF)."""
    import h5py
    from scipy.interpolate import interp1d
    dE = dE or 0.1
    E = np.arange(0.0, mrp.omega_eV[-1] + 1e-9, dE)
    if mrp.eps_re is not None and mrp.eps_im is not None:
        er = interp1d(mrp.omega_eV, mrp.eps_re, axis=1, bounds_error=False, fill_value=(mrp.eps_re[:, 0], 1.0))(E)
        ei = interp1d(mrp.omega_eV, mrp.eps_im, axis=1, bounds_error=False, fill_value=0.0)(E)
        eps = er + 1j * ei
    else:
        W = interp1d(mrp.omega_eV, mrp.elf, axis=1, bounds_error=False, fill_value=0.0)(E)
        eps = 1j / np.maximum(W, 1e-30)
    with h5py.File(path, 'w') as f:
        f.create_dataset('epsilon', data=eps); f.create_dataset('q', data=np.asarray(mrp.q_invA) * BOHR_A); f.create_dataset('E', data=E)
        f.attrs['M_cell'] = mrp.cell_mass_eV; f.attrs['V_cell'] = mrp.cell_volume_A3 / BOHR_A ** 3; f.attrs['dE'] = dE
        f.attrs['scissor_bandgap_eV'] = mrp.E_gap_eV
    return path
