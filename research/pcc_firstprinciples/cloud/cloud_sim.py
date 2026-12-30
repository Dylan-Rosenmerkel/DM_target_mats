"""The X-ray's own charge cloud: does collection change when ~1600 electron-hole pairs move together instead of one hole alone?

The default collection model (cce_models.cce, 'H4') is LINEAR: one minority hole as a test particle in the equilibrium band edges.
A 5.9 keV X-ray makes N_PAIRS = 5895 / 3.74 = 1576 pairs within ~0.1-0.3 um (photoelectron range ~0.34 um, Kanaya-Okayama), i.e.
1e17-1e18 cm^-3 at the start: as dense as the doping in the tail. There the cloud can screen the built-in field, electrons and holes
move together (ambipolar), and the recombination is no longer linear.

Model: time-dependent drift-diffusion of electrons n and holes p with Poisson's equation for the cloud's own potential, in 2D
axisymmetric geometry (r, z), z = depth below the poly/Si interface, the same doping, statistics, band-gap narrowing, mobility, Auger
and SRH as the default 1D model:
  hole flux     F_p = -D_p (grad p - p grad(ln p0 - phi))      p0(z): equilibrium minority-hole density of the 1D model (log_p0 H4)
  electron flux F_n = -D_n (grad n - n grad(ln n0 + phi))      n0(z): equilibrium free electrons (Fermi-Dirac, Mott)
  lam^2 lap(phi) = -(p - n + n0)                               phi in kT/q; n0 - p0 = N+ (equilibrium neutrality)
  dn/dt = -div F_n - R,  dp/dt = -div F_p - R,  R = n p [C(n0) n + C_p p] + n p / (tau_SRH (n + p))  (p0 n0 ~ 0 at 135 K)
Scharfetter-Gummel fluxes, finite volumes, implicit Euler, Newton on (phi, n, p).
Boundaries: z = 0 ohmic contact (phi = 0, n = n0, hole flux S p, S = thermionic); z = z_end (depletion edge, where N < 1e15):
holes collected (p = 0), electrons reflected, d phi/dz = 0; r = R_MAX: no flux.
Collected fraction = holes that reach z_end / pairs created. Check: a vanishing cloud (N_PAIRS x 1e-6) must reproduce cce('H4').
D_n: Arora's majority-electron mobility (empirical; the electrons only carry the cloud's screening and ambipolar coupling).
    python cloud_sim.py Z0_UM [SIGMA_UM] [SCALE]   -> results/cloud_<z0>_<sigma>_<scale>.json
"""
import os, sys, json, time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), os.path.join(TOP, 'auger')]
import compare_paula_recomputed as rc  # noqa: E402  (installs the default statistics, BGN)
import default_profile as dp  # noqa: E402
cm, pc = rc.cm, rc.pc
T = 135.0; KB = 8.617333e-5; kT = KB * T
N_PAIRS = 5895.0 / 3.74
C0 = 1e18                      # density unit cm^-3; length um; time ns
LAM2 = 11.7 * 8.8541878e-14 * kT / (1.602176634e-19 * C0) * 1e8      # um^2
DFAC = 0.1                     # cm^2/s -> um^2/ns
OUT = os.path.join(HERE, 'results')


def bern(x):
    x = np.asarray(x, float); out = np.empty_like(x); s = np.abs(x) < 1e-6
    out[s] = 1 - x[s] / 2; xs = x[~s]; out[~s] = xs / np.expm1(xs)
    return out


def dbern(x):
    x = np.asarray(x, float); out = np.empty_like(x); s = np.abs(x) < 1e-4
    out[s] = -0.5 + x[s] / 6; xs = x[~s]; e = np.exp(np.clip(xs, -700, 700))
    out[~s] = (np.expm1(xs) - xs * e) / np.expm1(xs) ** 2
    return out


def mob_n(N):
    t = T / 300.0
    return 88 * t ** -0.57 + 7.4e8 * T ** -2.33 / (1 + (N / (1.26e17 * t ** 2.4)) * 0.88 * t ** -0.146)


class Device:
    def __init__(self, r_max=8.0, nr=46, dz0=0.005, dzmax=0.03):
        tab = dp.default_table(rc.ZG); self.tab = tab
        zf = np.linspace(0, 8, 8001); Nf = cm.doping(zf, table=tab)
        self.z_end = float(zf[np.argmax(Nf < 1e15)])
        z = [0.0]; dz = dz0
        while z[-1] < self.z_end - 1e-9:
            z.append(min(z[-1] + dz, self.z_end)); dz = min(dz * 1.04, dzmax)
        self.z = z = np.array(z)
        r = np.r_[0, np.geomspace(0.004, r_max, nr - 1)]; self.r = r
        N = cm.doping(z, table=tab)
        self.n0z = cm.free_electrons_fd(N, T) / C0
        self.lp0z = cm.log_p0('H4', z, T, table=tab)
        pc.set_transport('fp', 'fossum'); self.Dpz = cm.mobility_p(N, T) * kT * DFAC; pc.set_transport()
        self.Dnz = mob_n(N) * kT * DFAC
        Cl = rc.auger_C(); n_cm = self.n0z * C0
        self.Cz = (Cl(n_cm) if callable(Cl) else Cl * np.ones_like(n_cm)) * C0 ** 2 * 1e-9    # per ns in scaled densities
        self.Cp = 9.9e-32 * C0 ** 2 * 1e-9                                                     # ehh (Dziewior & Schmid)
        self.tsrh = 1e-5 / (1 + N / 5e16) * 1e9                                                 # ns
        self.S = cm.s_ohmic(T) * 1e4 * 1e-9                                                     # um/ns
        nr_, nz = len(r), len(z); self.nr, self.nz = nr_, nz; self.M = nr_ * nz
        rf = np.r_[0, 0.5 * (r[1:] + r[:-1]), r[-1]]; zfc = np.r_[z[0], 0.5 * (z[1:] + z[:-1]), z[-1]]
        ring = np.pi * (rf[1:] ** 2 - rf[:-1] ** 2); dzc = zfc[1:] - zfc[:-1]
        idx = np.arange(self.M).reshape(nr_, nz); self.idx = idx
        self.V = (ring[:, None] * dzc[None, :]).ravel()
        self.ringb = ring                                                                     # contact face areas (z = 0 row)
        e1, e2, A, h = [], [], [], []
        for i in range(nr_):                                                                  # z edges
            e1.append(idx[i, :-1]); e2.append(idx[i, 1:]); A.append(np.full(nz - 1, ring[i])); h.append(np.diff(z))
        for k in range(nz):                                                                   # r edges
            e1.append(idx[:-1, k]); e2.append(idx[1:, k]); A.append(2 * np.pi * rf[1:-1] * dzc[k]); h.append(np.diff(r))
        self.e1, self.e2 = np.concatenate(e1), np.concatenate(e2); self.Ah = np.concatenate(A) / np.concatenate(h)
        Z = np.tile(z, nr_); self.Zn = Z; self.Rn = np.repeat(r, nz)
        self.n0 = np.tile(self.n0z, nr_); self.lp0 = np.tile(self.lp0z, nr_); self.ln0 = np.log(self.n0)
        self.Dp_e = 0.5 * (np.tile(self.Dpz, nr_)[self.e1] + np.tile(self.Dpz, nr_)[self.e2])
        self.Dn_e = 0.5 * (np.tile(self.Dnz, nr_)[self.e1] + np.tile(self.Dnz, nr_)[self.e2])
        self.Cn = np.tile(self.Cz, nr_); self.ts = np.tile(self.tsrh, nr_)
        self.bot = idx[:, 0]; self.top = idx[:, -1]

    def residual_jac(self, x, xold, dt):
        M = self.M; phi, n, p = x[:M], x[M:2 * M], x[2 * M:]
        e1, e2, Ah = self.e1, self.e2, self.Ah
        rows, cols, vals = [], [], []
        Fphi = np.zeros(M); Fn = self.V * (n - xold[M:2 * M]) / dt; Fp = self.V * (p - xold[2 * M:]) / dt

        def add(r_, c_, v_):
            rows.append(r_); cols.append(c_); vals.append(v_)
        # Poisson
        g = LAM2 * Ah; fl = g * (phi[e2] - phi[e1])
        np.add.at(Fphi, e1, fl); np.add.at(Fphi, e2, -fl)
        add(e1, e1, -g); add(e1, e2, g); add(e2, e2, -g); add(e2, e1, g)
        Fphi += self.V * (p - n + self.n0)
        add(np.arange(M), M + np.arange(M), -self.V); add(np.arange(M), 2 * M + np.arange(M), self.V)
        # carriers (SG)
        for off, c, v, D, F, s in ((M, n, self.ln0 + phi, self.Dn_e, Fn, 1.0), (2 * M, p, self.lp0 - phi, self.Dp_e, Fp, -1.0)):
            d = v[e2] - v[e1]; k = D * Ah
            Bm, Bp = bern(-d), bern(d)
            flux = k * (Bm * c[e1] - Bp * c[e2])
            np.add.at(F, e1, flux); np.add.at(F, e2, -flux)
            dfd = k * (-dbern(-d) * c[e1] - dbern(d) * c[e2])               # d flux / d(delta)
            for (rr, sg) in ((e1, 1.0), (e2, -1.0)):
                add(off + rr, off + e1, sg * k * Bm); add(off + rr, off + e2, -sg * k * Bp)
                add(off + rr, e2, sg * dfd * s); add(off + rr, e1, -sg * dfd * s)
            add(off + np.arange(M), off + np.arange(M), self.V / dt)
        # recombination
        nn, pp = np.maximum(n, 0), np.maximum(p, 0); spm = np.maximum(nn + pp, 1e-30)
        R = nn * pp * (self.Cn * nn + self.Cp * pp) + nn * pp / (self.ts * spm)
        dRn = pp * (2 * self.Cn * nn + self.Cp * pp) + pp ** 2 / (self.ts * spm ** 2)
        dRp = nn * (self.Cn * nn + 2 * self.Cp * pp) + nn ** 2 / (self.ts * spm ** 2)
        Fn += self.V * R; Fp += self.V * R
        I = np.arange(M)
        for off in (M, 2 * M):
            add(off + I, M + I, self.V * dRn); add(off + I, 2 * M + I, self.V * dRp)
        # contact: hole loss S p through the z = 0 face
        b = self.bot; Fp[b] += self.ringb * self.S * p[b]; add(2 * M + b, 2 * M + b, self.ringb * self.S)
        F = np.r_[Fphi, Fn, Fp]
        J = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(3 * M, 3 * M))
        # Dirichlet rows: phi = 0, n = n0 at z = 0; p = 0 at z_end
        dr = np.r_[b, M + b, 2 * M + self.top]; tgt = np.r_[np.zeros(len(b)), self.n0[b], np.zeros(len(self.top))]
        F[dr] = x[dr] - tgt
        mask = np.ones(3 * M); mask[dr] = 0
        J = sp.diags(mask) @ J + sp.csr_matrix((np.ones(len(dr)), (dr, dr)), shape=(3 * M, 3 * M))
        return F, J.tocsc(), R

    def run(self, z0, sigma=0.1, scale=1.0, t_end=1000.0, verbose=False):
        M = self.M; npairs = N_PAIRS * scale / (C0 * 1e-12)               # pairs in scaled density x um^3
        g = np.exp(-0.5 * ((self.Rn ** 2) + (self.Zn - z0) ** 2) / sigma ** 2)
        g[self.top] = 0; g[self.bot] = 0
        dens = npairs * g / (g * self.V).sum()
        x = np.r_[np.zeros(M), self.n0 + dens, dens]
        N0 = (dens * self.V).sum(); lost_c = lost_r = 0.0; t = 0.0; dt = 1e-7; steps = 0; t0 = time.time()
        while t < t_end:
            xo = x.copy(); ok = False
            for it in range(25):
                F, J, R = self.residual_jac(x, xo, dt)
                dx = spsolve(J, -F)
                dphi = dx[:M]; mx = np.max(np.abs(dphi))
                if mx > 2.0:
                    dx *= 2.0 / mx
                x = x + dx
                x[2 * M:] = np.maximum(x[2 * M:], 0.0)
                if np.max(np.abs(dx[2 * M:])) < 1e-7 * max(dens.max(), 1e-30) and mx < 1e-6:
                    ok = True; break
            if not ok:
                x = xo; dt *= 0.3
                if dt < 1e-12:
                    raise RuntimeError('time step collapsed')
                continue
            p = x[2 * M:]; n = x[M:2 * M]
            nn, pp = np.maximum(n, 0), np.maximum(p, 0)
            Rn = nn * pp * (self.Cn * nn + self.Cp * pp) + nn * pp / (self.ts * np.maximum(nn + pp, 1e-30))
            lost_r += (Rn * self.V).sum() * dt; lost_c += (self.ringb * self.S * p[self.bot]).sum() * dt
            t += dt; steps += 1; dt = min(dt * (1.3 if it < 6 else 1.0), 5.0)
            left = (p * self.V).sum()
            if verbose and steps % 10 == 0:
                print(f'  t {t:9.3e} ns  left {left / N0:.4f}  rec {lost_r / N0:.4f}  contact {lost_c / N0:.4f}  its {it}', flush=True)
            if left < 1e-5 * N0:
                break
        coll = 1 - (left + lost_r + lost_c) / N0
        return dict(z0_um=z0, sigma_um=sigma, scale=scale, collected=float(coll), recombined=float(lost_r / N0),
                    contact=float(lost_c / N0), left=float(left / N0), t_ns=t, steps=steps, wall_s=time.time() - t0)


if __name__ == '__main__':
    z0 = float(sys.argv[1]); sig = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1; sc = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    d = Device()
    lin = float(np.interp(z0, rc.ZG, rc.run('H4', d.tab, 'fp', rc.auger_C())))
    res = d.run(z0, sig, sc, verbose=bool(os.environ.get('VERBOSE')))
    res['cce_1d'] = lin; res['z_end_um'] = d.z_end; res['grid'] = [d.nr, d.nz]
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(os.path.join(OUT, f'cloud_{z0:.3f}_{sig:.3f}_{sc:g}.json'), 'w'), indent=1)
    print(json.dumps(res))
