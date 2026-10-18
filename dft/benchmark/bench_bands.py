"""Band structures of the calibration/validation semiconductors along a standard path, from the existing benchmark ground
states (bench_<MAT>_<xc>.gpw, made by gap_benchmark.py), scalar-relativistic and with non-self-consistent SOC.

Usage (in ~/work/benchmark, single process):  gpaw python bench_bands.py MAT XC [NPTS]
Output: <repo>/data/benchmarks/bands/<MAT>_<xc>.json (scalar) and <MAT>_<xc>_soc.json (SOC), energies in eV relative to
the VBM of that calculation (highest occupied band, band-index definition), plus k path (crystal), x coordinate (1/A) and labels.
Settings follow src/dftkit/gpaw_gap.py: nb = nel/2 + NEXTRA bands converged, 8 unconverged buffer bands not passed to SOC.
"""
import os, sys, json, time, numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
import dftkit.gpaw_gap  # noqa: F401  (patches the SOC xc part for meta-GGAs)
from gpaw import GPAW
from gpaw.spinorbit import soc_eigenstates

NEXTRA = 10
FCC_PATH = ['L', 'G', 'X', 'W', 'K', 'G']
# rhombohedral (Bi2Se3, primitive R-3m cell from ase.spacegroup.crystal): crystal coordinates of the reciprocal basis,
# same convention as gap_benchmark.RHOMB (Z = T = (1/2,1/2,1/2) lies along c*, checked below)
RHOMB_PTS = {'G': (0, 0, 0), 'Z': (0.5, 0.5, 0.5), 'L': (0.5, 0, 0), 'F': (0.5, 0.5, 0)}
RHOMB_PATH = ['G', 'Z', 'F', 'G', 'L']


def path_points(atoms, mat, npts):
    if mat.startswith('Bi2Se3'):
        pts = RHOMB_PTS; seq = RHOMB_PATH
        B = 2 * np.pi * atoms.cell.reciprocal()
        z = np.array(pts['Z']) @ B
        assert abs(abs(z[2]) - np.linalg.norm(z)) < 1e-6 * np.linalg.norm(z), 'Z not along c*'
        corners = [np.array(pts[s], float) for s in seq]
        seglen = [np.linalg.norm((corners[i + 1] - corners[i]) @ B) for i in range(len(corners) - 1)]
        nseg = [max(2, int(round(npts * L / sum(seglen)))) for L in seglen]
        ks = [corners[0]]
        for i, n in enumerate(nseg):
            for t in np.linspace(0, 1, n + 1)[1:]:
                ks.append(corners[i] + t * (corners[i + 1] - corners[i]))
        ks = np.array(ks)
        x = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(ks @ B, axis=0), axis=1))])
        idx = np.concatenate([[0], np.cumsum(nseg)])
        return ks, x, [float(v) for v in x[idx]], seq
    bp = atoms.cell.bandpath(''.join(FCC_PATH), npoints=npts)
    x, X, labels = bp.get_linear_kpoint_axis()
    # ase's linear axis already includes 2pi (|GX| = 2pi/a), in 1/A
    return bp.kpts, x, [float(v) for v in X], FCC_PATH


def main():
    mat, xc = sys.argv[1], sys.argv[2]
    npts = int(sys.argv[3]) if len(sys.argv) > 3 else 80
    gpw = f'bench_{mat}_{xc}.gpw'
    t0 = time.time()
    calc0 = GPAW(gpw, txt=None)
    atoms = calc0.get_atoms()
    nel = int(round(calc0.get_number_of_electrons()))
    nb = nel // 2 + NEXTRA
    ks, x, X, labels = path_points(atoms, mat, npts)
    calc = calc0.fixed_density(kpts=ks, symmetry='off', nbands=nb + 8, convergence={'bands': nb}, maxiter=400,
                               txt=f'bands_{mat}_{xc}.txt')
    esc = np.array([calc.get_eigenvalues(kpt=i)[:nb] for i in range(len(ks))])
    bz = soc_eigenstates(calc, n1=0, n2=nb)
    esoc = bz.eigenvalues()
    outdir = os.path.join(ROOT, 'data', 'benchmarks', 'bands'); os.makedirs(outdir, exist_ok=True)
    for tag, e, nocc in (('', esc, nel // 2), ('_soc', esoc, nel)):
        vbm = float(e[:, nocc - 1].max())
        cbm = float(e[:, nocc].min())
        d = dict(material=mat, xc=xc, soc=bool(tag), code='GPAW ' + __import__('gpaw').__version__,
                 settings='PW 600 eV SCF (8^3 Gamma-centred grid, gap_benchmark.py), fixed_density on the path; '
                          + ('non-self-consistent SOC (soc_eigenstates, n1=0, n2=nb)' if tag else 'scalar-relativistic'),
                 gpw=gpw, nel=nel, nocc=nocc, vbm_abs_eV=vbm, band_gap_eV=cbm - vbm,
                 k_crystal=np.asarray(ks).tolist(), x=np.asarray(x).tolist(), label_x=X, labels=labels,
                 cell=atoms.cell.tolist(), energies=(e - vbm).tolist(), wall_s=time.time() - t0)
        json.dump(d, open(os.path.join(outdir, f'{mat}_{xc}{tag}.json'), 'w'))
        print(f'{mat} {xc}{tag}: band gap on path {1e3 * (cbm - vbm):.0f} meV, {len(ks)} k, {time.time() - t0:.0f} s', flush=True)


if __name__ == '__main__':
    main()
