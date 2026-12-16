"""SrCd2Sb2 (CaAl2Si2 type, P-3m1, Zintl) bulk: PBE vc-relax, then the band gap, band edges and where they sit in k.

User 2026-12-16: "look at this SrCd2Sb". Literature: HSE06+SOC indirect gap 0.34 eV, direct 0.40 eV (Pike et al., Chem. Mater.
37, 4684 (2025)); optical (Tauc) 0.63 eV (Jin et al., cited there). Structure: Mewis 1978; start a = 4.73, c = 7.80 A,
z(Cd) = 0.632, z(Sb) = 0.255 (CaAl2Si2 prototype) and let PBE relax. PseudoDojo SR (Cd 4d, Sb 4d, Sr 4s4p in valence).
Writes $DMT_WORK/interfaces/SrCd2Sb2/bulk.json.  python srcd2sb2_bulk.py --np 1
"""
import argparse, json, os, re, subprocess
import numpy as np

W = os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'SrCd2Sb2')
PSEUDO = os.environ.get('IFX_PSEUDO', os.path.expanduser('~/work/interfaces/pseudo'))
QE = os.environ.get('QE_BIN', os.path.expanduser('~/opt/qe/bin'))
MASS = dict(Sr=87.62, Cd=112.41, Sb=121.76)
BOHR = 0.529177210903


def inp(calc, a, c, zcd, zsb, k, extra='', kblock=None, nbnd=60):
    pos = (f'Sr 0 0 0\nCd 0.333333333 0.666666667 {zcd}\nCd 0.666666667 0.333333333 {-zcd}\n'
           f'Sb 0.333333333 0.666666667 {zsb}\nSb 0.666666667 0.333333333 {-zsb}\n')
    kb = kblock or f'K_POINTS automatic\n{k[0]} {k[1]} {k[2]} 0 0 0\n'
    return f"""&control
  calculation='{calc}', prefix='scs', outdir='./tmp', pseudo_dir='{PSEUDO}', tprnfor=.true., tstress=.true.,
  etot_conv_thr=1d-5, forc_conv_thr=1d-4, nstep=60
/
&system
  ibrav=4, celldm(1)={a / BOHR:.6f}, celldm(3)={c / a:.6f}, nat=5, ntyp=3, ecutwfc=80, nbnd={nbnd},
  occupations='smearing', smearing='mv', degauss=0.002 {extra}
/
&electrons
  conv_thr=1d-10, mixing_beta=0.4
/
&ions
/
&cell
  cell_dofree='all', press_conv_thr=0.2
/
ATOMIC_SPECIES
""" + ''.join(f'  {e} {MASS[e]} {e}.upf\n' for e in MASS) + f"""
ATOMIC_POSITIONS crystal
{pos}{kb}"""


def run(tag, text, np_):
    open(f'{tag}.in', 'w').write(text)
    if os.path.exists(f'{tag}.done'):
        return open(f'{tag}.out').read()
    with open(f'{tag}.out', 'w') as f:
        subprocess.run(['mpirun', '--allow-run-as-root', '-np', str(np_), f'{QE}/pw.x', '-in', f'{tag}.in'], stdout=f,
                       stderr=subprocess.STDOUT, check=True)
    open(f'{tag}.done', 'w').close()
    return open(f'{tag}.out').read()


def final_structure(out):
    a = float(re.findall(r'celldm\(1\)=\s*([\d.]+)', out)[0]) * BOHR
    cells = re.findall(r'CELL_PARAMETERS \(alat=\s*([\d.]+)\)\n(.*)\n(.*)\n(.*)', out)
    if cells:
        alat = float(cells[-1][0]) * BOHR
        v = np.array([[float(x) for x in cells[-1][i].split()] for i in (1, 2, 3)]) * alat
        a, c = np.linalg.norm(v[0]), np.linalg.norm(v[2])
    else:
        c = a * float(re.findall(r'celldm\(3\)=\s*([\d.]+)', out)[0])
    blk = out.split('ATOMIC_POSITIONS (crystal)')[-1].split('\n')[1:6]
    z = {l.split()[0] + str(i): float(l.split()[3]) for i, l in enumerate(blk)}
    return a, c, abs(z['Cd1']), abs(z['Sb3'])


def bands_from_xml(prefix='scs'):
    import xml.etree.ElementTree as ET
    r = ET.parse(f'tmp/{prefix}.save/data-file-schema.xml').getroot()
    ks = r.findall('.//ks_energies')
    k = np.array([[float(x) for x in e.find('k_point').text.split()] for e in ks])
    E = np.array([[float(x) for x in e.find('eigenvalues').text.split()] for e in ks]) * 27.211386
    return k, E


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--np', type=int, default=1)
    a_ = ap.parse_args()
    os.makedirs(W, exist_ok=True); os.chdir(W)
    out = run('relax', inp('vc-relax', 4.73, 7.80, 0.632, 0.255, (8, 8, 5)), a_.np)
    a, c, zcd, zsb = final_structure(out)
    # band edges on a dense uniform grid (Gamma-centred, includes Gamma, M, A, L) + the high-symmetry path
    path = ['0 0 0', '0.5 0 0', '0.333333 0.333333 0', '0 0 0', '0 0 0.5', '0.5 0 0.5', '0.333333 0.333333 0.5', '0 0 0.5']
    run('scf', inp('scf', a, c, zcd, zsb, (10, 10, 6)), a_.np)
    nel = 80
    kb = 'K_POINTS crystal_b\n' + f'{len(path)}\n' + ''.join(f'{p} 20\n' for p in path)
    run('bands', inp('bands', a, c, zcd, zsb, None, kblock=kb), a_.np)
    k, E = bands_from_xml()
    nv = nel // 2
    vb, cb = E[:, nv - 1], E[:, nv]
    iv, ic = int(np.argmax(vb)), int(np.argmin(cb))
    res = dict(a=a, c=c, z_Cd=zcd, z_Sb=zsb, xc='PBE', soc=False, gap_PBE=float(cb.min() - vb.max()),
               direct_gap_PBE=float((cb - vb).min()), k_vbm=k[iv].tolist(), k_cbm=k[ic].tolist(),
               note='k in 2pi/alat cartesian; Gamma = 0 0 0')
    json.dump(res, open('bulk.json', 'w'), indent=1)
    print(json.dumps(res))


if __name__ == '__main__':
    main()
