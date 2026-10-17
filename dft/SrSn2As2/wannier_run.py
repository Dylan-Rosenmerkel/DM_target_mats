"""SrSn2As2 Wannierization (PBE+SOC): scf -> nscf (uniform full-BZ grid) -> wannier90 -pp -> pw2wannier90 -> wannier90.
Then validate the Wannier bands against the direct DFT fine lines (runs/fine_soc.out) and search the whole BZ for the gap.

Usage: python wannier_run.py N [stage ...]      N = grid N x N x N (start with 4, production 6)
stages: scf nscf w90 analyse   (default: all; scf is skipped if tmp/soc.save already exists)
Env: QE_BIN, W90_BIN (dir holding wannier90.x), NP, REPO (repo root, when run from a copy outside git).
"""
import os, sys, json, shutil, subprocess, numpy as np
import qeio
REPO = os.environ.get('REPO', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')))
sys.path.insert(0, os.path.join(REPO, 'src'))
from dftkit import wannier as W
from dmtargets import qe_tools as Q

QE = os.environ.get('QE_BIN', os.path.expanduser('~/opt/qe/bin'))
W90 = os.environ.get('W90_BIN', os.path.expanduser('~/opt/wannier90'))
NP = int(os.environ.get('NP', 4)); ECUT = 80; KSCF = (8, 8, 8)
NBND = 100            # 68 occupied spinor bands + 32 empty (reaches > E_F + 8 eV)
NEXCL = 42            # semicore spinor bands below -11 eV (Sr 4s4p, Sn 4d, As 3d): see Gamma eigenvalues in scf_soc.out
NOCC = 68
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')


def sh(cmd):
    print('+', cmd, flush=True); subprocess.run(cmd, shell=True, check=True, env=ENV)


def atoms():
    z = json.load(open('relaxed.json')); return qeio.structure(z['zSn'], z['zAs'])


def nscf_eigs(out):
    k, e = Q.read_pw_bands(out)
    return np.asarray(e)


def choose_windows(e, efermi, nw):
    """Pick disentanglement windows that are valid at every k: >= nw bands inside the outer window and
    <= nw bands inside the frozen window. e: (nk, nbnd) absolute eigenvalues (all bands, incl. excluded)."""
    e = e[:, NEXCL:]
    win = [efermi - 6.0, efermi + 8.0]
    while (np.sum((e >= win[0]) & (e <= win[1]), axis=1).min() < nw + 2) and win[0] > e.min():
        win[0] -= 0.5
    froz = [efermi - 1.0, efermi + 1.0]
    while np.sum((e >= froz[0]) & (e <= froz[1]), axis=1).max() > nw - 2:
        froz = [froz[0] + 0.1, froz[1] - 0.1]
    win[1] = min(win[1], e[:, -1].min() - 0.01)   # outer window must not cut above the highest computed band
    return win, froz


def main():
    N = int(sys.argv[1]); stages = sys.argv[2:] or ['scf', 'nscf', 'w90', 'analyse']
    seed = f'srsn2as2_k{N}'; at = atoms(); grid = (N, N, N)
    efermi = Q.read_fermi('scf_soc.out') if os.path.exists('scf_soc.out') else 10.3225
    setup = W.srsn2as2_setup(at, efermi, grid); nw = setup['num_wann']
    if 'scf' in stages and not os.path.isdir('tmp/soc.save'):
        open('scf_soc.in', 'w').write(qeio.pw_input('scf', atoms=at, ecut=ECUT, k=KSCF, soc=True, prefix='soc', conv='1d-10'))
        sh(f"mpirun --allow-run-as-root -np {NP} {QE}/pw.x -nk 4 -in scf_soc.in > scf_soc.out 2>&1")
        efermi = Q.read_fermi('scf_soc.out')
    pre = f'w90k{N}'
    if 'nscf' in stages:
        if os.path.isdir(f'tmp/{pre}.save'):
            shutil.rmtree(f'tmp/{pre}.save')
        shutil.copytree('tmp/soc.save', f'tmp/{pre}.save')
        kl = W.uniform_kgrid(*grid)
        txt = qeio.pw_input('nscf', atoms=at, ecut=ECUT, soc=True, prefix=pre, nbnd=NBND, kpts_list=kl, conv='1d-10',
                            extra_sys='nosym=.true., noinv=.true.')
        # wannier90 needs the full uniform grid in its own order; pw_input writes weight 1.0 for every point
        open(f'nscf_{pre}.in', 'w').write(txt)
        sh(f"mpirun --allow-run-as-root -np {NP} {QE}/pw.x -nk 4 -in nscf_{pre}.in > nscf_{pre}.out 2>&1")
    if 'w90' in stages:
        e = nscf_eigs(f'nscf_{pre}.out')
        win, froz = choose_windows(e, efermi, nw)
        print('windows: outer', win, 'frozen', froz, flush=True)
        extra = f"exclude_bands = 1-{NEXCL}\nguiding_centres = .true.\nconv_window = 3\nconv_tol = 1e-8\n"
        open(seed + '.win', 'w').write(W.win_file(at, setup['projections'], grid, nw, NBND - NEXCL, dis_win=win,
                                                  dis_froz=froz, spinors=True, num_iter=300, extra=extra))
        sh(f"{W90}/wannier90.x -pp {seed}")
        open(f'pw2wan_{seed}.in', 'w').write(W.pw2wannier90_input(pre, seed))
        sh(f"mpirun --allow-run-as-root -np {NP} {QE}/pw2wannier90.x -in pw2wan_{seed}.in > pw2wan_{seed}.out 2>&1")
        sh(f"{W90}/wannier90.x {seed}")
        json.dump(dict(win=win, froz=froz, efermi=efermi, nw=nw), open(seed + '_windows.json', 'w'))
    if 'analyse' in stages:
        analyse(seed, at, efermi)


def analyse(seed, at, efermi):
    tb = W.WannierTB.from_hr_dat(seed + '_hr.dat', cell=at.get_cell()[:])
    nocc_w = int(np.sum(tb.eig([0, 0, 0])[0] < efermi))       # occupied Wannier bands (Gamma is gapped)
    res = {'seed': seed, 'num_wann': tb.nw, 'nocc_wannier': nocc_w, 'nR': len(tb.R)}
    # 1) validation against direct DFT fine lines through Gamma (147 k-points, runs/fine_soc.out)
    ref = os.path.join(REPO, 'dft', 'SrSn2As2', 'runs', 'fine_soc.out')
    if os.path.exists(ref):
        kc, ed = Q.read_pw_bands(ref); ed = np.asarray(ed)
        import kpaths
        lines = kpaths.fine_lines((0, 0, 0), kmax=0.12, n=49, atoms=at)
        kcr = np.vstack([lines[d][1] for d in 'xyz'])
        ew = tb.eig(kcr)
        dv = ew[:, nocc_w - 1] - ed[:, NOCC - 1]; dc = ew[:, nocc_w] - ed[:, NOCC]
        res['validation_fine_lines_meV'] = dict(VB_max_abs=float(1e3 * np.abs(dv).max()), CB_max_abs=float(1e3 * np.abs(dc).max()),
                                                VB_rms=float(1e3 * np.sqrt(np.mean(dv ** 2))), CB_rms=float(1e3 * np.sqrt(np.mean(dc ** 2))),
                                                gap_DFT_min=float(1e3 * np.min(ed[:, NOCC] - ed[:, NOCC - 1])),
                                                gap_W_min=float(1e3 * np.min(ew[:, nocc_w] - ew[:, nocc_w - 1])))
    # 2) whole-BZ gap search
    g = tb.find_gap(nocc_w, ngrid=36, refine=True)
    res['gap'] = g
    B = 2 * np.pi * np.linalg.inv(at.get_cell()[:]).T
    for key in ('k_vbm', 'k_cbm', 'k_direct'):
        kk = np.array(g[key]); kk = kk - np.round(kk)            # fold to (-1/2, 1/2]
        res['gap'][key + '_cart_invA'] = (kk @ B).tolist()
    res['v_cbm_eVA'] = tb.velocity(g['k_cbm'], nocc_w).tolist()
    json.dump(res, open(seed + '_analysis.json', 'w'), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
