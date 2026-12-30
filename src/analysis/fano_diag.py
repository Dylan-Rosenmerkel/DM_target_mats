"""Fano-factor diagnostic of the bulk cascade: per-event energy bookkeeping and targeted variants.

Energy conservation fixes the pair number of every event, N = (E - W) / E_g, so F = var(N)/<N> = var(W) / (E_g^2 <N>): the Fano
factor measures only the event-to-event fluctuation of the energy W that does not become pairs. W is split per event into
  ph    net energy given to phonons in the discrete walk (emission minus absorption),
  res   kinetic energy of carriers that stop below the ionization threshold,
  bath  energy supplied by collision broadening (pair energy E_g + E_e + E_h minus the loss w; enters W with a minus sign),
  other the remainder W - ph - res + bath (non-closure of the first pair, high-energy stage and core relaxation; should be ~0).
F = sum_X Cov(s_X X, W) / (E_g^2 <N>) splits F exactly into additive contributions (s_X = +1, +1, -1, +1).

Variants (diagnostics only, never inputs to the central result):
  central      the final chain as run by si_eps_vs_E.py (set the same environment: DMT_CASC_EXT, DMT_IIPAW, DMT_ABINITIO, DMT_EXC)
  flat_share   the excess energy w - E_g of every ionizing collision shared uniformly between the new electron and hole
  hw_x1p5      phonon quantum x1.5 at fixed energy-loss rate (emission and absorption rates / 1.5): lumpier phonon losses
  ii_x1p5      ionization rate x1.5 for carrier energies 1.1-5 eV
  ph_x0p67     phonon emission and absorption rates x0.67 for carrier energies 1.1-5 eV
The CascadeExt class used by si_cascade_setup is replaced in this process only by a subclass with tallies (library unchanged).
Usage: DMT_CASC_EXT=sqwf,hi,valext,core DMT_IIPAW=10 DMT_ABINITIO=1 DMT_EXC=bse_qp python src/analysis/fano_diag.py E=250 events=6000 jobs=5
Output: data/si_ionization/abinitio/fano_diag_{T}K_E{E}{tag}.json
"""
import json, os, sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [HERE, os.path.join(ROOT, 'src')]
D = dict(T=135.0, E=250.0, events=6000, jobs=5, first='heavy', seed=100, boot=300,
         variants='central,flat_share,hw_x1p5,ii_x1p5,ph_x0p67')
for a in sys.argv[1:]:
    k, v = a.split('='); D[k] = type(D[k])(v)
WIN = (1.1, 5.0)


def tally_class():
    import dmtargets.cascade_ext as CE
    Base = CE.CascadeExt

    class Tally(Base):
        flat_share = False

        def tally_reset(self, n_events):
            self.t = {k: np.zeros(n_events) for k in ('ph', 'res', 'bath')}

        def _band_collision(self, en, kd):
            w, Ee, Eh = super()._band_collision(en, kd)
            if self.flat_share:
                tot = Ee + Eh; f = self.rng.random(len(tot))
                Ee, Eh = f * tot, (1 - f) * tot
            return w, Ee, Eh

        def _run(self, n, ev, en, kd, boost):
            # identical to CascadeExt._run, plus the per-event tallies
            if self.ext & {'valext', 'core', 'hi'}:
                hi = en > self.E_hi
                if hi.any():
                    if boost is not None:
                        keep = ~hi; boost_lo = boost[keep]
                    ev_l, en_l, kd_l = ev[~hi], en[~hi], kd[~hi]
                    ev_h, en_h, kd_h = self._hi_stage(n, ev[hi], en[hi], kd[hi])
                    ev = np.concatenate([ev_l, ev_h]); en = np.concatenate([en_l, en_h]); kd = np.concatenate([kd_l, kd_h])
                    if boost is not None:
                        boost = np.concatenate([boost_lo, np.ones(len(ev_h))])
            first = True
            thr = max(self.Eg, self.Eth)
            while len(en):
                act = en >= thr
                np.add.at(self.t['res'], ev[~act], np.maximum(en[~act], 0.0))
                ev, en, kd = ev[act], en[act], kd[act]
                if boost is not None and first:
                    boost = boost[act]
                if not len(en):
                    break
                new, ok = self._phonon_walk(en, kd, boost=boost if first else None)
                first = False
                np.add.at(self.t['ph'], ev, en - new)
                np.add.at(self.t['res'], ev[~ok], new[~ok])
                ev, en, kd = ev[ok], new[ok], kd[ok]
                if not len(en):
                    break
                w, Ee2, Eh2 = self._band_collision(en, kd)
                np.add.at(self.t['bath'], ev, self.Eg + Ee2 + Eh2 - w)
                np.add.at(n, ev, 1)
                ev = np.concatenate([ev, ev, ev]); kd = np.concatenate([kd, np.zeros(len(w), int), np.ones(len(w), int)])
                en = np.concatenate([en - w, Ee2, Eh2])
            return n

    CE.CascadeExt = Tally
    return Tally


def apply_variant(mc, name):
    g = mc._grid; m = (g >= WIN[0]) & (g <= WIN[1])
    if name == 'flat_share':
        mc.flat_share = True
    elif name == 'hw_x1p5':
        for k in list(mc._hw_walk):
            mc._hw_walk[k] = mc._hw_walk[k] * 1.5
        mc.hw *= 1.5
        for k in list(mc._rate_em):
            mc._rate_em[k] = mc._rate_em[k] / 1.5
        for k in list(mc._rate_ab):
            mc._rate_ab[k] = mc._rate_ab[k] / 1.5
    elif name == 'ii_x1p5':
        for k in list(mc._rate_ee):
            r = mc._rate_ee[k].copy(); r[m] *= 1.5; mc._rate_ee[k] = r
    elif name == 'ph_x0p67':
        for d in (mc._rate_em, mc._rate_ab):
            for k in list(d):
                r = d[k].copy(); r[m] *= 0.67; d[k] = r
    elif name != 'central':
        raise ValueError(name)


def task(name):
    tally_class()
    from si_cascade_setup import Setup, CASC_EXT
    assert CASC_EXT, 'set DMT_CASC_EXT as in the final chain'
    mc = Setup().build(D['T'], variant='all_XW', first=D['first'], seed=D['seed'])
    apply_variant(mc, name)
    E, ne = D['E'], D['events']
    mc.tally_reset(ne)
    N = np.asarray(mc.pairs(E, ne), float)
    Eg = mc.Eg
    W = E - N * Eg
    X = dict(ph=mc.t['ph'], res=mc.t['res'], bath=-mc.t['bath'])
    X['other'] = W - X['ph'] - X['res'] - X['bath']
    mN = N.mean(); F = N.var(ddof=1) / mN
    contrib = {k: float(np.cov(v, W, ddof=1)[0, 1] / (Eg ** 2 * mN)) for k, v in X.items()}
    rng = np.random.default_rng(1)
    bs = []
    for _ in range(D['boot']):
        i = rng.integers(0, ne, ne); bs.append(N[i].var(ddof=1) / N[i].mean())
    return dict(variant=name, E=E, events=ne, Eg=float(Eg), mean_N=float(mN), eps=float(E / mN),
                eps_err=float(E * N.std(ddof=1) / np.sqrt(ne) / mN ** 2), fano=float(F), fano_err=float(np.std(bs, ddof=1)),
                per_pair_mean={k: float(v.mean() / mN) for k, v in X.items()},
                var_per_pair={k: float(v.var(ddof=1) / (Eg ** 2 * mN)) for k, v in X.items()},
                fano_contrib=contrib, closure_rms_eV=float(np.sqrt(np.mean(X['other'] ** 2))),
                stats={k: (v if not isinstance(v, np.integer) else int(v)) for k, v in getattr(mc, 'stats', {}).items()
                       if k in ('sqwf_used', 'sqwf_fallback', 'hi_valence')})


def main():
    import abinitio_switch as AB
    from si_cascade_setup import CASC_EXT
    names = D['variants'].split(',')
    with ProcessPoolExecutor(min(D['jobs'], len(names))) as ex:
        rows = list(ex.map(task, names))
    c = next((r for r in rows if r['variant'] == 'central'), None)
    for r in rows:
        d = f"  dF {r['fano'] - c['fano']:+.4f}  deps {r['eps'] - c['eps']:+.4f}" if c and r is not c else ''
        print(f"{r['variant']:11s} eps {r['eps']:.4f}+-{r['eps_err']:.4f}  F {r['fano']:.4f}+-{r['fano_err']:.4f}{d}", flush=True)
        print('    per pair (eV):', {k: round(v, 3) for k, v in r['per_pair_mean'].items()},
              ' F contributions:', {k: round(v, 4) for k, v in r['fano_contrib'].items()}, f" closure rms {r['closure_rms_eV']:.3g} eV")
    tag = AB.XSUF + __import__('opt_suffix').opt_suffix() + (('_x' + '-'.join(CASC_EXT)) if CASC_EXT else '')   # as si_eps_vs_E
    out = dict(note=__doc__.split('\n')[0], T=D['T'], first=D['first'], seed=D['seed'], window_eV=WIN, rows=rows)
    f = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio', f"fano_diag_{int(D['T'])}K_E{int(D['E'])}{tag}.json")
    json.dump(out, open(f, 'w'), indent=1); print('wrote', f)


if __name__ == '__main__':
    main()
