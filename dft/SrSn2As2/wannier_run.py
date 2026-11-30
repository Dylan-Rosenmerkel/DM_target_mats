"""SrSn2As2 Wannierization (PBE+SOC): scf -> nscf (uniform full-BZ grid) -> wannier90 -pp -> pw2wannier90 -> wannier90.
Then validate the Wannier bands against the direct DFT fine lines (runs/fine_soc.out) and search the whole BZ for the gap.

Usage: python wannier_run.py N [stage ...]      N = grid N x N x N (start with 4, production 6)
stages: scf nscf w90 analyse spotcheck  (default: all but spotcheck; scf is skipped if tmp/soc.save already exists)
spotcheck = direct pw.x at the Wannier band-edge candidates (+ small stars around them) -> DFT-accurate edges and gap.
Env: QE_BIN, W90_BIN (dir holding wannier90.x), NP, REPO (repo root, when run from a copy outside git).
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import os, sys, json, shutil, subprocess, numpy as np
import qeio
REPO = os.environ.get('REPO', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')))
sys.path.insert(0, os.path.join(REPO, 'src'))
from dftkit import wannier as W
from dmtargets import qe_tools as Q

QE = os.environ.get('QE_BIN', dmt_expand('~/opt/qe/bin'))
W90 = os.environ.get('W90_BIN', dmt_expand('~/opt/wannier90'))
NP = int(os.environ.get('NP', 4)); ECUT = 80; KSCF = (8, 8, 8)
NBND = 84             # 68 occupied spinor bands + 16 empty (top band >= E_F + 2.8 eV everywhere; enough for 32 WFs)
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
    """Disentanglement windows valid at every k. e: (nk, nbnd) absolute eigenvalues (all bands, incl. excluded).
    Outer and frozen windows both start just below the lowest non-excluded band, so the whole valence manifold
    is frozen (reproduced exactly); the frozen top is E_F+1 eV, lowered until <= nw-2 bands are frozen at every k;
    the outer top is raised until >= nw+4 bands are inside at every k."""
    e = e[:, NEXCL:]
    bot = e.min() - 0.1
    froz = [bot, efermi + 1.0]
    while np.sum((e >= froz[0]) & (e <= froz[1]), axis=1).max() > nw - 2:
        froz[1] -= 0.05
    top = efermi + 4.0
    while np.sum((e >= bot) & (e <= top), axis=1).min() < nw + 4 and top < e[:, -1].min() - 0.01:
        top += 0.25
    return [bot, min(top, e[:, -1].min() - 0.01)], froz


def main():
    N = int(sys.argv[1]); stages = sys.argv[2:] or ['scf', 'nscf', 'w90', 'analyse']
    seed = f'srsn2as2_k{N}'; at = atoms(); grid = (N, N, N)
    efermi = Q.read_fermi('scf_soc.out') if os.path.exists('scf_soc.out') else 10.3225
    setup = W.srsn2as2_setup(at, efermi, grid); nw = setup['num_wann']
    if 'scf' in stages and not os.path.isdir('tmp/soc.save'):
        open('scf_soc.in', 'w').write(qeio.pw_input('scf', atoms=at, ecut=ECUT, k=KSCF, soc=True, prefix='soc', conv='1d-10'))
        sh(f"{DMT_MPIRUN} -np {NP} {QE}/pw.x -nk 4 -in scf_soc.in > scf_soc.out 2>&1")
        efermi = Q.read_fermi('scf_soc.out')
    pre = f'w90k{N}'
    if 'nscf' in stages:
        if os.path.isdir(f'tmp/{pre}.save'):
            shutil.rmtree(f'tmp/{pre}.save')
        shutil.copytree('tmp/soc.save', f'tmp/{pre}.save')
        kl = W.uniform_kgrid(*grid)
        # disk_io='low': wavefunctions stay in RAM (~1.5 GB/process at 6^3) and are written once at the end;
        # the default also keeps a distributed scratch copy, which doubled the disk use and filled the allowance.
        txt = qeio.pw_input('nscf', atoms=at, ecut=ECUT, soc=True, prefix=pre, nbnd=NBND, kpts_list=kl, conv='1d-10',
                            extra_sys='nosym=.true., noinv=.true.', extra_ctrl=", disk_io='low'")
        # wannier90 needs the full uniform grid in its own order; pw_input writes weight 1.0 for every point
        open(f'nscf_{pre}.in', 'w').write(txt)
        sh(f"{DMT_MPIRUN} -np {NP} {QE}/pw.x -nk 4 -in nscf_{pre}.in > nscf_{pre}.out 2>&1")
    if 'w90' in stages:
        shutil.rmtree('tmp/spot.save', ignore_errors=True)
        e = nscf_eigs(f'nscf_{pre}.out')
        win, froz = choose_windows(e, efermi, nw)
        print('windows: outer', win, 'frozen', froz, flush=True)
        extra = f"exclude_bands = 1-{NEXCL}\nguiding_centres = .true.\nconv_window = 3\nconv_tol = 1e-8\ndis_conv_tol = 1e-9\n"
        open(seed + '.win', 'w').write(W.win_file(at, setup['projections'], grid, nw, NBND - NEXCL, dis_win=win,
                                                  dis_froz=froz, spinors=True, num_iter=300, dis_num_iter=3000, extra=extra))
        sh(f"{W90}/wannier90.x -pp {seed}")
        open(f'pw2wan_{seed}.in', 'w').write(W.pw2wannier90_input(pre, seed))
        sh(f"{DMT_MPIRUN} -np {NP} {QE}/pw2wannier90.x -in pw2wan_{seed}.in > pw2wan_{seed}.out 2>&1")
        sh(f"{W90}/wannier90.x {seed}")
        json.dump(dict(win=win, froz=froz, efermi=efermi, nw=nw), open(seed + '_windows.json', 'w'))
    if 'analyse' in stages:
        analyse(seed, at, efermi)
    if 'spotcheck' in stages:
        spotcheck(seed, at, efermi)


def analyse(seed, at, efermi):
    tb = W.WannierTB.from_hr_dat(seed + '_hr.dat', cell=at.get_cell()[:])
    nocc_w = NOCC - NEXCL                 # whole valence manifold above the semicore is in the Wannier subspace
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


def spotcheck(seed, at, efermi, dk=0.01):
    """Direct DFT at the Wannier VBM/CBM/direct-gap k-points, each with a +-dk (crystal) star of 6 neighbours,
    plus Gamma, L, F, T for reference."""
    g = json.load(open(seed + '_analysis.json'))['gap']
    pts = []
    for key in ('k_vbm', 'k_cbm', 'k_direct'):
        k0 = np.array(g[key]); pts.append(k0)
        for i in range(3):
            for s_ in (-1, 1):
                d = np.zeros(3); d[i] = s_ * dk; pts.append(k0 + d)
    pts += [np.array(x) for x in ([0, 0, 0], [.5, 0, 0], [.5, .5, 0], [.5, .5, .5])]   # Gamma, L, F, T (hR crystal)
    pts = np.array(pts); pre = 'spot'
    if os.path.isdir(f'tmp/{pre}.save'):
        shutil.rmtree(f'tmp/{pre}.save')
    shutil.copytree('tmp/soc.save', f'tmp/{pre}.save')
    name = f'spot_{seed}'
    open(name + '.in', 'w').write(qeio.pw_input('bands', atoms=at, ecut=ECUT, soc=True, prefix=pre, nbnd=80,
                                                kpts_list=pts, conv='1d-10'))
    sh(f"{DMT_MPIRUN} -np {NP} {QE}/pw.x -nk {min(NP, 4)} -in {name}.in > {name}.out 2>&1")
    k, e = Q.read_pw_bands(name + '.out'); e = np.asarray(e)
    vb, cb = e[:, NOCC - 1], e[:, NOCC]
    res = dict(k_crystal=pts.tolist(), vb=vb.tolist(), cb=cb.tolist(), vbm_dft=float(vb.max()), cbm_dft=float(cb.min()),
               indirect_dft=float(cb.min() - vb.max()), direct_dft=float(np.min(cb - vb)),
               note='DFT eigenvalues at Wannier-predicted edges; star points show whether the true extremum is nearby')
    json.dump(res, open(name + '.json', 'w'), indent=1)
    print(json.dumps({k_: v for k_, v in res.items() if not isinstance(v, list)}, indent=1))


if __name__ == '__main__':
    main()
