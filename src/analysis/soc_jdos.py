"""How much does spin-orbit coupling change the SrCd2Sb2 response beyond the gap? (plan item D-SOC)

GPAW's RPA response has no SOC; the chain scissors the scalar-relativistic TB09 bands to the measured gap (0.63 eV) and so keeps
SOC's main effect (the gap). SOC also reshapes the bands near the gap (Sb 5p: split-off band, lifted degeneracies), which changes
the density of near-threshold transitions. Estimate: joint density of states (constant matrix elements, q -> 0 limit)
    J(w) = sum_k w_k sum_{v,c} delta(w - (e_c - e_v))
of the TB09 bands with and without SOC (GPAW non-self-consistent SOC), each scissored to the same gap. Scalar bands: 2 spin channels;
SOC spinor pairs: factor 1/2 (only the spin-allowed half of the pairs carries weight; the first version used 1 and overcounted 2x). The ratio J_soc / J_scalar near threshold is the expected change of
Im eps (and of the low-energy loss) that the scissor misses; the cumulative N(w) = int J gives the change of the f-sum weight.
Usage: mpiexec -n 4 gpaw python soc_jdos.py   ->  data/benchmarks/soc_jdos_SrCd2Sb2.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.join(ROOT, 'dft', 'SrCd2Sb2')]
GAP = 0.63
NB = int(os.environ.get('SOC_NB', 50))                         # bands in the SOC basis (truncation check: SOC_NB=80)
W = dmt_expand('~/work/soc_jdos'); os.makedirs(W, exist_ok=True)


def jdos(e_kn, wk, nv, deg, w, width=0.05):
    J = np.zeros_like(w)
    for e, wt in zip(e_kn, wk):
        de = (e[nv:][None, :] - e[:nv][:, None]).ravel()
        de = de[de < w[-1] + 5 * width]
        J += wt * np.exp(-0.5 * ((w[:, None] - de[None, :]) / width) ** 2).sum(axis=1)
    return deg * J / (np.sqrt(2 * np.pi) * width)


if __name__ == '__main__':
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mixer import Mixer
    from gpaw.mpi import world
    from gpaw.spinorbit import soc_eigenstates
    from structure import relaxed
    at = relaxed('r2scan')
    at.calc = GPAW(mode=PW(500), xc='TB09', kpts={'size': (12, 12, 8), 'gamma': True}, occupations=FermiDirac(0.01), nbands=NB + 10,
                   mixer=Mixer(0.05, 5, 50), maxiter=400, convergence={'bands': NB}, txt=os.path.join(W, f'tb09_nb{NB}.txt'))
    at.get_potential_energy()
    calc = at.calc
    nel = int(round(calc.get_number_of_electrons())); nv = nel // 2
    wk = calc.get_k_point_weights()
    sc = np.array([calc.get_eigenvalues(kpt=k) for k in range(len(wk))])[:, :NB]
    soc = soc_eigenstates(calc, n2=NB, ignore_xc_potential=True)   # TB09 has no radial xc potential in GPAW; SOC from the electrostatic part
    es = soc.eigenvalues()[:, :2 * NB]
    if world.rank == 0:
        w = np.linspace(0, 6.0, 1201)
        out = {}
        wbz = np.full(len(es), 1.0 / len(es))                         # soc_eigenstates returns the full-BZ k points
        # deg: scalar bands x 2 spin channels (spin-conserving); SOC spinor pairs counted once each but only ~half of the
        # (valence spinor, conduction spinor) pairs have spin-allowed matrix elements -> 0.5 (constant-matrix-element estimate)
        for name, e, wts, n_occ, deg in (('scalar', sc, wk, nv, 2.0), ('soc', es, wbz if len(es) != len(wk) else wk, nel, 0.5)):
            g = e[:, n_occ:].min() - e[:, :n_occ].max()
            e = e.copy(); e[:, n_occ:] += GAP - g                      # scissor to the measured gap
            out[name] = dict(gap_dft_eV=float(g), J=jdos(e, wts, n_occ, deg, w).tolist())
        Js, Jo = np.array(out['scalar']['J']), np.array(out['soc']['J'])
        Ns, No = np.cumsum(Js) * (w[1] - w[0]), np.cumsum(Jo) * (w[1] - w[0])
        rows = {}
        for dw in (0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0):
            i = np.searchsorted(w, GAP + dw)
            rows[f'{dw:g}eV_above_gap'] = dict(J_ratio=float(Jo[i] / Js[i]) if Js[i] > 0 else None,
                                                N_ratio=float(No[i] / Ns[i]) if Ns[i] > 0 else None)
        out.update(omega_eV=w.tolist(), gap_target_eV=GAP, ratios=rows, k=[12, 12, 8], bands=NB)
        json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', f'soc_jdos_SrCd2Sb2{"" if NB == 50 else f"_nb{NB}"}.json'), 'w'))
        print(json.dumps(dict(gaps={k: out[k]['gap_dft_eV'] for k in ('scalar', 'soc')}, ratios=rows), indent=1), flush=True)
