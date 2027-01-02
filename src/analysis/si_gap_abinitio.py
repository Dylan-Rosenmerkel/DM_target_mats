"""Ab initio Si indirect gap E_g(T) for the bulk (dark-matter) yield prediction -- replaces the empirical Varshni fit.

    E_g(T) = E_g^PBE(a*)  +  Delta_GW  +  Delta_eph(T)

  * a*        : lattice constant with no experimental input. LDA under-binds less than PBE over-binds; the two bracket
                the true value for sp semiconductors (Haas, Tran & Blaha, PRB 79, 085104 (2009)). Central value = mean of
                the LDA- and PBE-relaxed constants, error = half their spread (a theory systematic, not a fit).
  * E_g^PBE   : PBE indirect gap Gamma'25 -> Delta_1 min on a fine Gamma-X line, at a*; its lattice derivative comes
                from the same runs at a_LDA, a_PBE, a*, so the a* error is propagated.
  * Delta_GW  : G0W0@PBE quasiparticle gap correction from data/benchmarks/ii_g0w0.json (GPAW, PPA, 8^3; QP - PBE at the
                band edges of that grid), assumed lattice independent at the 1 % strain level (standard; checked by the
                spread of QP corrections along the Delta line, which sets its k-transfer systematic).
  * Delta_eph : Allen-Heine-Cardona e-ph renormalisation (Fan-Migdal + Debye-Waller, non-adiabatic, on-the-mass-shell),
                ABINIT optdriver 7 / eph_task 4 with Sternheimer for the high bands and Fourier-interpolated DFPT
                potentials (Giustino RMP 89, 015003 (2017); Gonze et al., CPC 248, 107042 (2020); Ponce et al. JCP 143,
                102813 (2015)). q-sum converged with eph_ngqpt_fine 24/32/40 and extrapolated in 1/N_q. Gives the
                zero-point renormalisation and the full T dependence; no Varshni parameters.

Literature cross-checks (not inputs): AHC ZPR(Si) -56 to -64 meV (Ponce 2015; Miglio et al. npj CM 6, 167 (2020));
measured E_g(0) = 1.170 eV, E_g(300 K) = 1.124 eV (Bludau, Onton & Heinke JAP 45, 1846 (1974)); ZPR from isotopes ~ -60 meV
(Cardona & Thewalt RMP 77, 1173 (2005)).

Stages (python3 si_gap_abinitio.py STAGE [--np N] [--test]):
  relax   -> LDA and PBE relaxed lattice constants
  gapa    -> PBE gap vs a (a_LDA, a*, a_PBE, 5.431 A for the GPAW tie-in)
  dfpt    -> PBE GS + DFPT phonons on a Gamma-centred 8^3 q-mesh at a_PBE, merged DDB + DVDB
  zpr     -> WFK on N^3 and AHC self-energy at Gamma (VBM) and on the Delta line (CBM), N = 24, 32, 40
  table   -> data/si_ionization/si_gap_abinitio.json (E_g(T) with error budget)
Workdir: $DMT_WORK/ahc_si. Pseudopotentials: PseudoDojo NC-SR v0.4 standard (PBE and LDA), $DMT_WORK/ahc_si/psp.
"""
import argparse
import glob
import itertools
import json
import os
import re
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from dmtargets.paths import expand as dmt_expand  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
WD = dmt_expand('$DMT_WORK/ahc_si')
ABI = dmt_expand('$DMT_OPT/abinit_env/bin')
BOHR = 0.529177210903
HA = 27.211386245988
A_EXP = 5.431
PSP = {'pbe': 'Si_pbe.psp8', 'lda': 'Si_lda.psp8'}
T_OUT = (0.0, 100.0, 135.0, 163.0, 185.0, 213.0, 233.0, 300.0)

CELL = """rprim 0.0 0.5 0.5  0.5 0.0 0.5  0.5 0.5 0.0
ntypat 1  znucl 14  natom 2  typat 1 1
xred 0.00 0.00 0.00  0.25 0.25 0.25
pp_dirpath "psp"  pseudos "{psp}"
"""
SHIFT4 = "ngkpt 8 8 8  nshiftk 4\nshiftk 0.5 0.5 0.5  0.5 0.0 0.0  0.0 0.5 0.0  0.0 0.0 0.5\n"


def run(name, text, np_, test=False):
    os.makedirs(WD, exist_ok=True)
    with open(os.path.join(WD, name + '.abi'), 'w') as f:
        f.write(text)
    cmd = f'{ABI}/mpirun -n {np_} {ABI}/abinit {name}.abi > {name}.log 2>&1'
    print('+', cmd, flush=True)
    subprocess.run(cmd, shell=True, cwd=WD, check=True, env=dict(os.environ, OMP_NUM_THREADS='1'))


def last_acell(abo):
    vals = re.findall(r'^\s+acell\s+([\d.E+-]+)', open(abo).read(), re.M)
    return float(vals[-1]) * BOHR                                     # cubic conventional a in Angstrom


def read_eig(path):
    """ABINIT text _EIG -> (kpts (nk,3), eig (nk, nband) eV)."""
    txt = open(path).read()
    ks, es = [], []
    for blk in re.split(r'kpt#\s*\d+,', txt)[1:]:
        m = re.search(r'kpt=\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)', blk)
        ks.append([float(m.group(i)) for i in (1, 2, 3)])
        body = blk.split('\n', 1)[1]
        nums = re.findall(r'-?\d+\.\d+(?:[EeDd][-+]?\d+)?', body.split('kpt#')[0])
        es.append([float(x.replace('D', 'E')) * HA for x in nums])
    nb = min(len(e) for e in es)
    return np.array(ks), np.array([e[:nb] for e in es])


def indirect_gap(eig, nv=4):
    vbm = eig[:, :nv].max()
    cb = eig[:, nv]
    i = int(np.argmin(cb))
    if 0 < i < len(cb) - 1:                                           # parabola through the 3 points around the minimum
        y0, y1, y2 = cb[i - 1], cb[i], cb[i + 1]
        den = y0 - 2 * y1 + y2
        cbm = y1 - (y2 - y0) ** 2 / (8 * den) if den > 0 else y1
    else:
        cbm = cb[i]
    return float(cbm - vbm), i


# ------------------------------------------------------------------------------------------------------------- stages
def stage_relax(a):
    out = {}
    for xc in ('lda', 'pbe'):
        name = f'relax_{xc}'
        if not os.path.exists(os.path.join(WD, name + '.abo')) or 'Calculation completed' not in open(os.path.join(WD, name + '.abo')).read():
            run(name, f"""# Si {xc.upper()} lattice relaxation (cell only; atoms fixed by symmetry)
acell 3*{A_EXP / BOHR:.6f}
{CELL.format(psp=PSP[xc])}ecut {12 if a.test else 36}  ecutsm 0.5  dilatmx 1.05
{SHIFT4}nband 4  tolvrs 1.0d-14
optcell 1  ionmov 2  ntime 20  tolmxf 1.0d-6  strfact 100
""", a.np)
        out[xc] = last_acell(os.path.join(WD, name + '.abo'))
    out['mid'] = 0.5 * (out['lda'] + out['pbe'])
    out['sigma'] = 0.5 * abs(out['pbe'] - out['lda'])
    json.dump(out, open(os.path.join(WD, 'lattice.json'), 'w'), indent=1)
    print('lattice (A):', out, flush=True)


def stage_gapa(a):
    lat = json.load(open(os.path.join(WD, 'lattice.json')))
    res = {}
    for tag, aval in (('lda', lat['lda']), ('mid', lat['mid']), ('pbe', lat['pbe']), ('exp', A_EXP)):
        name = f'gap_{tag}'
        nd = 20 if a.test else 80
        run(name, f"""# Si PBE indirect gap at a = {aval:.5f} A: SCF then non-SCF on the Gamma-X line
ndtset 2
acell 3*{aval / BOHR:.6f}
{CELL.format(psp=PSP['pbe'])}ecut {12 if a.test else 24}
{SHIFT4}nband 8
tolvrs1 1.0d-14  prtden1 1
iscf2 -2  getden2 1  kptopt2 -1  nband2 8  tolwfr2 1.0d-16
ndivk2 {nd}
kptbounds2 0.0 0.0 0.0   0.0 0.5 0.5
""", a.np)
        k, e = read_eig(os.path.join(WD, f'{name}o_DS2_EIG'))
        g, i = indirect_gap(e)
        res[tag] = dict(a=aval, gap_pbe=g, t_cbm=float(2 * k[i, 1]))
        print(tag, res[tag], flush=True)
    json.dump(res, open(os.path.join(WD, 'gap_vs_a.json'), 'w'), indent=1)


def fcc_ibz(n):
    """Irreducible q of a Gamma-centred n^3 mesh (reduced coords) under O_h (48 ops; inversion = time reversal)."""
    B = np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]], float)            # rows: b_i in 2pi/a
    Binv = np.linalg.inv(B)
    ops = []
    for p in itertools.permutations(range(3)):
        for s in itertools.product((1, -1), repeat=3):
            M = np.zeros((3, 3))
            for i in range(3):
                M[i, p[i]] = s[i]
            ops.append(M)
    seen, irr = set(), []
    for m in itertools.product(range(n), repeat=3):
        key = tuple(m)
        if key in seen:
            continue
        irr.append(np.array(m) / n)
        kc = np.array(m) @ B / n
        for M in ops:
            r = (M @ kc) @ Binv * n
            ri = tuple(int(round(x)) % n for x in r)
            seen.add(ri)
    return [np.where(q > 0.5 + 1e-9, q - 1, q) for q in irr]


def stage_dfpt(a):
    lat = json.load(open(os.path.join(WD, 'lattice.json')))
    nq = 4 if a.test else 8
    qs = fcc_ibz(nq)
    print(f'{len(qs)} irreducible q on {nq}^3', flush=True)
    ds = [f"ndtset {1 + len(qs)}",
          f"acell 3*{lat['pbe'] / BOHR:.6f}", CELL.format(psp=PSP['pbe']).strip(),
          f"ecut {12 if a.test else 24}",
          f"ngkpt {nq} {nq} {nq}  nshiftk 1  shiftk 0 0 0" if a.test else "ngkpt 8 8 8  nshiftk 1  shiftk 0 0 0",
          "nband 4  nbdbuf 0",
          "tolvrs1 1.0d-16  prtpot1 1  prtden1 1  kptopt1 1",
          "rfphon 1  rfatpol 1 2  rfdir 1 1 1  tolvrs 1.0d-10  prtpot 1  prtwf 0  kptopt 3  getwfk 1  nqpt 1",
          "rfphon1 0  nqpt1 0  prtwf1 1  getwfk1 0"]
    for i, q in enumerate(qs, start=2):
        ds.append(f"qpt{i} {q[0]:.10f} {q[1]:.10f} {q[2]:.10f}" + (f"  kptopt{i} 2" if np.allclose(q, 0) else ''))
    run('dfpt', '# Si PBE DFPT phonons (first-order potentials for the DVDB) at the PBE lattice\n' + '\n'.join(ds) + '\n', a.np)
    ddbs = sorted(glob.glob(os.path.join(WD, 'dfpto_DS*_DDB')), key=lambda s: int(re.search(r'DS(\d+)_', s).group(1)))
    ddbs = [d for d in ddbs if not d.endswith('DS1_DDB')]
    with open(os.path.join(WD, 'mrgddb.in'), 'w') as f:
        f.write('si_DDB\nSi PBE DFPT\n%d\n%s\n' % (len(ddbs), '\n'.join(os.path.basename(d) for d in ddbs)))
    subprocess.run(f'{ABI}/mrgddb < mrgddb.in > mrgddb.log 2>&1', shell=True, cwd=WD, check=True)
    pots = sorted(glob.glob(os.path.join(WD, 'dfpto_DS*_POT*')))
    pots = [os.path.basename(p) for p in pots if not re.search(r'DS1_POT', p)]
    subprocess.run(f'{ABI}/mrgdv merge si_DVDB ' + ' '.join(pots) + ' > mrgdv.log 2>&1', shell=True, cwd=WD, check=True)


def zpr_inputs(n, lat, test):
    """Two ABINIT runs (the *_filepath variables cannot be dataset-indexed): WFK on the n^3 mesh, then the e-ph self-energy."""
    nq = 4 if test else 8
    kpt, t_list = ['0 0 0'], []
    eig = os.path.join(WD, f'wfk_N{n}o_EIG')
    if os.path.exists(eig):                                            # Delta-line points exactly as they appear in the WFK IBZ
        B = np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]], float)
        for k in np.round(read_eig(eig)[0] * n) / n:                  # EIG prints 4 decimals: snap to the mesh
            c = np.sort(np.abs(k @ B))                                 # cartesian |k| components, 2pi/a units
            if c[0] < 1e-6 and c[1] < 1e-6 and 0.79 <= c[2] <= 0.91:   # around the Delta_1 minimum (t ~ 0.85)
                kpt.append(' '.join(f'{x:.10f}' for x in k)); t_list.append(float(c[2]))
    head = f"""acell 3*{lat['pbe'] / BOHR:.6f}
{CELL.format(psp=PSP['pbe'])}ecut {12 if test else 24}
ngkpt {n} {n} {n}  nshiftk 1  shiftk 0 0 0  kptopt 1
"""
    wfk = f"""# Si WFK on the {n}^3 mesh for the AHC self-energy (few bands; Sternheimer handles the rest)
{head}iscf -2  getden_filepath "dfpto_DS1_DEN"  nband 12  nbdbuf 4  tolwfr 1.0d-18
"""
    eph = f"""# Si AHC e-ph self-energy (Fan-Migdal + Debye-Waller, ZPR + T) at Gamma (VBM) and on the Delta line (CBM), fine q = {n}^3
{head}optdriver 7  eph_task 4
getwfk_filepath "wfk_N{n}o_WFK"  getddb_filepath "si_DDB"  getdvdb_filepath "si_DVDB"  getpot_filepath "dfpto_DS1_POT"
ddb_ngqpt {nq} {nq} {nq}  dipdip 0  asr 1
eph_ngqpt_fine {n} {n} {n}
eph_stern 1  nband 8
nkptgw {len(kpt)}
kptgw {'  '.join(kpt)}
bdgw 2 5{'  4 6' * (len(kpt) - 1)}
tmesh 0 25 13
zcut 0.01 eV
symsigma 1
"""
    return t_list, wfk, eph


def stage_zpr(a):
    lat = json.load(open(os.path.join(WD, 'lattice.json')))
    for n in ((8,) if a.test else tuple(a.nfine)):
        t_list, wfk, eph = zpr_inputs(n, lat, a.test)
        if not os.path.exists(os.path.join(WD, f'wfk_N{n}o_WFK')):
            run(f'wfk_N{n}', wfk, a.np)
            t_list, wfk, eph = zpr_inputs(n, lat, a.test)
        print(f'N={n}: Delta-line points t =', t_list, flush=True)
        run(f'zpr_N{n}', eph, a.np)


def parse_sigma(abo):
    """-> {(k tuple, T): {band: dict(eKS, FAN, DW, lin)}} from the ABINIT 'Final results in eV' tables."""
    txt = open(abo).read()
    out = {}
    for m in re.finditer(r'K-point:\s*\[([^\]]+)\],\s*T:\s*([\d.]+)\s*\[K\].*?\n(.*?)\n(?:\s*\n|KS_gap|\s*K-point|=+)', txt, re.S):
        k = tuple(round(float(x), 6) for x in m.group(1).split(','))
        T = float(m.group(2))
        lines = m.group(3).strip().split('\n')
        hdr = lines[0].split()
        rows = {}
        for ln in lines[1:]:
            v = ln.split()
            if not v or not v[0].isdigit():
                continue
            d = dict(zip(hdr, v))
            rows[int(v[0])] = {h: float(d[h]) for h in ('eKS', 'eQP', 'eQP-eKS', 'FAN(eKS)', 'DW') if h in d}
        out[(k, T)] = rows
    return out


def stage_table(a):
    lat = json.load(open(os.path.join(WD, 'lattice.json')))
    ga = json.load(open(os.path.join(WD, 'gap_vs_a.json')))
    gw = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'ii_g0w0.json')))
    # PBE gap at a*, with dEg/da from the bracketing runs
    aa = np.array([ga[t]['a'] for t in ('lda', 'mid', 'pbe')]); gg = np.array([ga[t]['gap_pbe'] for t in ('lda', 'mid', 'pbe')])
    dgda = float(np.polyfit(aa, gg, 1)[0])
    g_pbe_mid, s_lat = ga['mid']['gap_pbe'], abs(dgda) * lat['sigma']
    # G0W0 correction at the band edges of the 8^3 grid, plus its k-variation along the lowest conduction band
    eps, qp = np.array(gw['eps']), np.array(gw['qp'])
    d_gw = gw['gap_qp'] - gw['gap_pbe']
    dc = (qp - eps)[:, 4]; i_cb = int(np.argmin(eps[:, 4]))
    near = np.abs(eps[:, 4] - eps[i_cb, 4]) < 0.5                     # CB states within 0.5 eV of the edge
    s_gwk = float(np.std(dc[near])) if near.sum() > 1 else 0.02
    s_gw_conv = 0.05                                                   # PPA vs full frequency + basis (Klimes et al. PRB 90, 075125 (2014))
    # AHC: on-shell Fan + DW of VBM (band 4 at Gamma) and CBM (band 5 at the lowest Delta point), per T, per N
    zres, t_cbm = {}, ga['pbe']['t_cbm']
    for f in sorted(glob.glob(os.path.join(WD, 'zpr_N*.abo'))):
        n = int(re.search(r'N(\d+)', f).group(1))
        s = parse_sigma(f)
        Ts = sorted({T for (_, T) in s})
        kd = sorted({k for (k, _) in s if any(abs(x) > 1e-6 for x in k)})
        Bm = np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]], float)
        tk = np.array([np.abs(np.array(k) @ Bm).max() for k in kd]); o = np.argsort(tk)
        z = []
        for T in Ts:                                                   # CB shift interpolated in t to the PBE Delta_1 minimum
            v = s[((0.0, 0.0, 0.0), T)][4]
            c_on = np.array([s[(kd[i], T)][5]['FAN(eKS)'] + s[(kd[i], T)][5]['DW'] for i in o])
            c_li = np.array([s[(kd[i], T)][5]['eQP-eKS'] for i in o])
            z.append(dict(T=T, t=tk[o].tolist(), onshell=float(np.interp(t_cbm, tk[o], c_on)) - (v['FAN(eKS)'] + v['DW']),
                          lin=float(np.interp(t_cbm, tk[o], c_li)) - v['eQP-eKS'], onshell_c_vs_t=c_on.tolist()))
        zres[n] = z
    ns = sorted(zres)
    Ts = np.array([r['T'] for r in zres[ns[-1]]])
    on = np.array([[r['onshell'] for r in zres[n]] for n in ns])
    lin = np.array([[r['lin'] for r in zres[n]] for n in ns])
    if len(ns) >= 2:                                                   # ZPR(N) = ZPR_inf + c/N (Ponce 2015 for non-polar)
        x = 1.0 / np.array(ns, float)
        fit = np.polyfit(x, on, 1); d_eph = fit[1]
        s_conv = np.abs(d_eph - on[-1])
    else:
        d_eph, s_conv = on[-1], np.abs(on[-1]) * 0.15
    s_lin = np.abs(lin[-1] - on[-1])
    s_te = 0.005                                                      # thermal + zero-point lattice expansion, not computed (few meV; Allen & Cardona)
    eg = g_pbe_mid + d_gw + d_eph
    sig = np.sqrt(s_lat ** 2 + s_gwk ** 2 + s_gw_conv ** 2 + s_conv ** 2 + s_lin ** 2 + s_te ** 2)
    sig_T = np.sqrt(s_conv ** 2 + s_lin ** 2 + s_te ** 2 * (Ts / 300.0) ** 2)   # error on Eg(T) - Eg(0): only the e-ph parts
    out = dict(note=__doc__.split('\n')[0], lattice=lat, dEg_da_eV_per_A=dgda, gap_pbe_at_astar=g_pbe_mid, delta_gw=d_gw,
               T=Ts.tolist(), delta_eph=d_eph.tolist(), Eg=eg.tolist(), sigma_Eg=sig.tolist(), sigma_Eg_rel_T0=sig_T.tolist(),
               budget=dict(lattice=s_lat, gw_k=s_gwk, gw_conv=s_gw_conv, eph_q=s_conv.tolist(), eph_onshell_vs_lin=s_lin.tolist(),
                           expansion=s_te),
               eph_by_N={str(n): zres[n] for n in ns},
               literature=dict(Eg0_meas=1.170, Eg300_meas=1.124, zpr_ahc=[-0.056, -0.064]))
    out['Eg_at'] = {str(int(t)): float(np.interp(t, Ts, eg)) for t in T_OUT}
    out['sigma_at'] = {str(int(t)): float(np.interp(t, Ts, sig)) for t in T_OUT}
    p = os.path.join(ROOT, 'data', 'si_ionization', 'si_gap_abinitio.json')
    json.dump(out, open(p, 'w'), indent=1)
    print(json.dumps({k: out[k] for k in ('Eg_at', 'sigma_at', 'budget', 'delta_gw', 'gap_pbe_at_astar')}, indent=1))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('stage', choices=['relax', 'gapa', 'dfpt', 'zpr', 'table', 'all'])
    ap.add_argument('--np', type=int, default=8)
    ap.add_argument('--nfine', type=int, nargs='+', default=[24, 32, 40])
    ap.add_argument('--test', action='store_true')
    a = ap.parse_args()
    if a.test:
        WD = WD + '_test'
        os.makedirs(WD, exist_ok=True)
        if not os.path.exists(os.path.join(WD, 'psp')):
            os.symlink(os.path.join(os.path.dirname(WD), 'ahc_si', 'psp'), os.path.join(WD, 'psp'))
    for st in (['relax', 'gapa', 'dfpt', 'zpr', 'table'] if a.stage == 'all' else [a.stage]):
        globals()['stage_' + st](a)
