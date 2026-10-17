"""T3 convergence figure: plane-wave cutoff (PBE, no SOC, k=6^3, initial z) and SCF k-grid (PBE+SOC, 6^3 vs 8^3, relaxed z).

Inputs: dft/SrSn2As2/runs/conv_k6_e{50,70,90,110}.out, conv_e60.out (8^3), scf_soc.out (8^3), fine_soc.out, wannier/spot_srsn2as2_k6.out,
wannier/descent_cb_pocket.json (8^3-density eigenvalues), sensitivity/sen_base_k6_{scf,diag}.out (6^3 density).
Output: latex/figures/T3_convergence.(pdf|png); numbers -> T3_results.json ['convergence'].
"""
import os, re, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fig_T3_common import RUNS, Q, fine_lines, cart_to_crys, update_results
import figstyle as fs

RY = 13.605693


def parse(out):
    t = open(out).read()
    E = float(re.findall(r'!\s+total energy\s+=\s+(-?\d+\.\d+)', t)[-1])
    P = float(re.findall(r'P=\s*(-?\d+\.\d+)', t)[-1])
    F = re.findall(r'atom\s+\d+ type\s+(\d)\s+force =\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)', t)
    Fz = {int(a): float(z) for a, x, y, z in F[:5][::-1]}       # last written per type (2 = Sn, 3 = As)
    k, e = Q.read_pw_bands(out)
    g = int(np.argmin(np.linalg.norm(k, axis=1)))
    nscf_iter = int(re.findall(r'convergence has been achieved in\s+(\d+)', t)[-1])
    return dict(E=E, P=P, FSn=Fz[2], FAs=Fz[3], gapG=1e3 * (e[g, 34] - e[g, 33]), EvG=e[g, 33], niter=nscf_iter, Ef=Q.read_fermi(out))


def main():
    fs.use()
    ec = [50, 70, 90, 110]
    D = {e: parse(os.path.join(RUNS, f'conv_k6_e{e}.out')) for e in ec}
    ref = D[110]
    dE = {e: 1e3 * (D[e]['E'] - ref['E']) / 5 for e in ec}           # mRy/atom
    # k-grid test (PBE+SOC, relaxed z): 6^3 SCF density (sensitivity base_k6) vs 8^3 (scf_soc -> fine_soc, spot, descent)
    k6, e6 = Q.read_pw_bands(os.path.join(RUNS, 'sensitivity', 'sen_base_k6_diag.out'))
    fl = fine_lines(); t, ex = fl['x']
    ring = [0.0, 0.03, 0.045, 0.055, 0.065, 0.08]
    e8 = [ex[np.argmin(abs(t - kx))] for kx in ring]
    spot = Q.read_pw_bands(os.path.join(RUNS, 'wannier', 'spot_srsn2as2_k6.out'))[1]
    desc = json.load(open(os.path.join(RUNS, 'wannier', 'descent_cb_pocket.json')))['history'][0]   # (0.146,0.559,0.142)
    vb6, cb6 = e6[:, 67], e6[:, 68]; vbm6 = vb6[:6].max()
    vb8 = np.array([x[67] for x in e8]); cb8 = np.array([x[68] for x in e8]); vbm8 = vb8.max()
    q = {'gap at Gamma': (1e3 * (cb6[0] - vb6[0]), 1e3 * (cb8[0] - vb8[0])),
         'ring direct gap (sampled)': (1e3 * np.min(cb6[:6] - vb6[:6]), 1e3 * np.min(cb8 - vb8)),
         'CB(L) - VBM': (1e3 * (cb6[13] - vbm6), 1e3 * (spot[22, 68] - vbm8)),
         'CB(pocket) - VBM': (1e3 * (cb6[11] - vbm6), 1e3 * (desc['cb'] - vbm8))}
    E6 = float(re.findall(r'!\s+total energy\s+=\s+(-?\d+\.\d+)', open(os.path.join(RUNS, 'sensitivity', 'sen_base_k6_scf.out')).read())[-1])
    E8 = float(re.findall(r'!\s+total energy\s+=\s+(-?\d+\.\d+)', open(os.path.join(RUNS, 'scf_soc.out')).read())[-1])

    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.3))
    ax = axs[0]
    ax.semilogy(ec[:-1], [abs(dE[e]) for e in ec[:-1]], 'o-', color=fs.SERIES[1], label='$|E-E_{110}|$/atom')
    ax.axhline(1.0, color=fs.MUTED, ls=':', lw=1); ax.text(52, 1.25, '1 mRy/atom', fontsize=6.5, color=fs.INK2)
    ax.axvline(80, color=fs.SERIES[0], ls='--', lw=1); ax.text(81, 100, 'production\n80 Ry', fontsize=6.5, color=fs.SERIES[0])
    ax.set_xlabel('$E_{\\rm cut}$ [Ry]'); ax.set_ylabel('$|\\Delta E|$ [mRy/atom]'); ax.set_title('(a) total energy', fontsize=8)
    ax = axs[1]
    ax.plot(ec, [1e3 * (D[e]['FSn'] - ref['FSn']) for e in ec], 'o-', color=fs.SERIES[1], label='$F_z$(Sn)')
    ax.plot(ec, [1e3 * (D[e]['FAs'] - ref['FAs']) for e in ec], 's--', color=fs.SERIES[3], label='$F_z$(As)')
    ax.axvline(80, color=fs.SERIES[0], ls='--', lw=1)
    ax.set_xlabel('$E_{\\rm cut}$ [Ry]'); ax.set_ylabel('$F_z-F_z^{(110)}$ [mRy/bohr]'); ax.legend(fontsize=6.5); ax.set_title('(b) forces', fontsize=8)
    ax = axs[2]
    ax.plot(ec, [D[e]['gapG'] - ref['gapG'] for e in ec], 'o-', color=fs.SERIES[1], label='$\\Gamma$ splitting (no SOC)')
    ax.axvline(80, color=fs.SERIES[0], ls='--', lw=1)
    ax.set_xlabel('$E_{\\rm cut}$ [Ry]'); ax.set_ylabel('$\\Delta E_{35}-\\Delta E_{34}$ at $\\Gamma$ [meV]'.replace('\\Delta E_{35}-\\Delta E_{34}', '$(\\varepsilon_{35}-\\varepsilon_{34})-$ref$').replace('$$', '$'))
    ax.set_ylabel('$\\delta(\\varepsilon_{35}-\\varepsilon_{34})_\\Gamma$ [meV]')
    ax.set_title('(c) $\\Gamma$ splitting vs 110 Ry', fontsize=8)
    ax = axs[3]
    names = list(q); y = np.arange(len(names))
    dif = [q[n][0] - q[n][1] for n in names]
    ax.barh(y, dif, 0.5, color=fs.SERIES[1])
    for yy, d, n in zip(y, dif, names):
        ax.text(max(d, 0) + 0.4, yy, f'{d:+.1f}', va='center', ha='left', fontsize=6.5, color=fs.INK2)
    ax.set_yticks(y); ax.set_yticklabels(['$\\Gamma$ gap', 'ring gap', 'CB(L)$-$VBM', 'pocket$-$VBM'], fontsize=7)
    ax.set_xlim(-7, 5); ax.set_xlabel('$6^3-8^3$ [meV]'); ax.set_title('(d) SCF $k$-grid (PBE+SOC)', fontsize=8)
    ax.axvline(0, color=fs.INK2, lw=0.6)
    fig.tight_layout(w_pad=0.6); fs.save(fig, 'T3_convergence')
    res = dict(ecut={e: dict(D[e], dE_mRy_atom=dE[e]) for e in ec}, kgrid={n: dict(k6=v[0], k8=v[1], diff=v[0] - v[1]) for n, v in q.items()},
               Etot_k6=E6, Etot_k8=E8, dEtot_k_mRy_atom=1e3 * (E6 - E8) / 5, conv_e60_k8=parse(os.path.join(RUNS, 'conv_e60.out')))
    update_results('convergence', res)
    print(json.dumps(res, indent=1, default=float))


if __name__ == '__main__':
    main()
