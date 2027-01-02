"""export energy-resolved total phonon scattering rates 1/tau(E) used by the hole MC (EPW linewidths, GW+Q, k20 conv rates)"""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.expanduser('~/software/DM_target_mats/src/analysis'))
import hole_field_mc_fullband as H
epw, out = sys.argv[1], sys.argv[2]
B = H.build_bands(H.read_hr(os.path.join(epw, 'si_hr.dat')))
ec = (np.arange(H.NB) + 0.5) * H.DE / H.QE * 1e3
m = ec <= 150
res = dict(note='total phonon scattering rate 1/tau(E) [1/s] per band (0 HH, 1 LH, 2 SO) as used by hole_field_mc_fullband.py (EPW imaginary self-energy, '
                'converged low-energy LW_CONV run below e_switch, production above); dos = number of 115^3 grid states per 0.5 meV bin in the |k_i|<=0.2 box '
                '(relative DOS; 0 where the band has no states). E = hole energy below the VBM [meV].',
           epw_dir=epw, lw_conv=os.environ.get('LW_CONV'), E_meV=ec[m].round(3).tolist(), temps={})
for T in H.MC_TEMPS:
    M = H.build_model(B, T, os.path.join(epw, 'run_epw_hlw_gamma'))
    g = np.asarray(M['gtot'])[:, :len(ec)]; cnt = np.asarray(M['cnt'])[:, :len(ec)]
    w = cnt * np.exp(-ec[None, :] * 1e-3 * H.QE / (H.KB * T))
    gd = (g * cnt).sum(0) / np.maximum(cnt.sum(0), 1)
    res['temps'][str(T)] = dict(rate_per_band=[g[j][m].tolist() for j in range(H.NBAND)], dos_per_band=[cnt[j][m].astype(int).tolist() for j in range(H.NBAND)],
                                rate_dos_weighted=gd[m].tolist(), thermal_mean_rate=float((g * w).sum() / w.sum()),
                                thermal_mean_tau_ps=float((w / np.maximum(g, 1)).sum() / w.sum() * 1e12), conv_rates=H.CONV_INFO.get(T))
    print(T, 'thermal <1/tau>', f"{res['temps'][str(T)]['thermal_mean_rate']:.3e}", '<tau> ps', f"{res['temps'][str(T)]['thermal_mean_tau_ps']:.3f}", flush=True)
json.dump(res, open(out, 'w'), default=float)
print('->', out)
