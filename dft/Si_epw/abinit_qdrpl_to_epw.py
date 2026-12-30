"""Convert ABINIT long-wave dynamical quadrupoles of Si into EPW's quadrupole.fmt, with physics checks (2026-12-06).

Reads the last "Quadrupole tensor, in cartesian coordinates" block of an ABINIT 9.8 .abo (rows: efidir, atom, atddir (displacement),
qgrdir, real part, imaginary part; e*bohr) and checks what the diamond structure requires:
  - site symmetry T_d: the only nonzero components are Q_{k, a, bc} with a, b, c all different (x,yz / y,xz / z,xy), all equal in size
  - inversion maps atom 1 <-> atom 2 and flips Q: Q_2 = -Q_1
  - symmetric in the two gradient indices; imaginary parts zero
Writes quadrupole.fmt (EPW: atom, dir, Qxx Qyy Qzz Qyz Qxz Qxy) and qdrpl.json (Q, residuals).
    python dft/Si_epw/abinit_qdrpl_to_epw.py ABO_or_DIR OUTDIR
"""
import json, os, re, sys
import numpy as np

abo, outd = sys.argv[1], sys.argv[2]
if os.path.isdir(abo):                                          # newest .abo* in the directory (ABINIT appends 0001, 0002 on reruns)
    import glob
    abo = max(glob.glob(os.path.join(abo, '*.abo*')), key=os.path.getmtime)
txt = open(abo).read()
blocks = [m.start() for m in re.finditer(r'Quadrupole tensor, in cartesian coordinates', txt)]
assert blocks, f'no cartesian quadrupole block in {abo}'
Q = np.full((2, 3, 3, 3), np.nan); Qi = np.zeros((2, 3, 3, 3))
for line in txt[blocks[-1]:].split('\n')[1:]:
    p = line.split()
    if len(p) >= 6 and all(x.lstrip('-').isdigit() for x in p[:4]):
        b, na, a, c = (int(x) - 1 for x in p[:4])                # ABINIT 9.8 columns: efidir atom atddir qgrdir
        Q[na, a, b, c] = float(p[4]); Qi[na, a, b, c] = float(p[5])
    elif p and not p[0].lstrip('-').isdigit() and np.isfinite(Q).all():
        break
assert np.isfinite(Q).all(), f'incomplete tensor: {np.isfinite(Q).sum()} of 54 components'
off = [(0, 1, 2), (1, 0, 2), (2, 0, 1)]                          # (displacement, grad1, grad2) with all different
Qv = np.array([[Q[k, a, b, c] for a, b, c in off] + [Q[k, a, c, b] for a, b, c in off] for k in range(2)])
q = float(np.mean(np.abs(Qv)))
mask = np.zeros((3, 3, 3), bool)
for a, b, c in off:
    mask[a, b, c] = mask[a, c, b] = True
res = dict(abo=abo, Q_e_bohr=q, Q_atom1=float(np.mean(Qv[0])), Q_atom2=float(np.mean(Qv[1])),
           td_offdiag_spread=float(np.ptp(np.abs(Qv)) / q), forbidden_max_rel=float(np.max(np.abs(Q[:, ~mask])) / q),
           inversion_residual_rel=float(np.max(np.abs(Q[0] + Q[1])) / q), grad_symmetry_residual_rel=float(np.max(np.abs(Q - Q.transpose(0, 1, 3, 2))) / q),
           imag_max_rel=float(np.max(np.abs(Qi)) / q))
print(json.dumps(res, indent=1))
ok = res['td_offdiag_spread'] < 0.01 and res['forbidden_max_rel'] < 0.01 and res['inversion_residual_rel'] < 0.01 \
    and res['grad_symmetry_residual_rel'] < 0.01 and res['imag_max_rel'] < 0.01 and 3 < q < 40
os.makedirs(outd, exist_ok=True)
json.dump(res, open(os.path.join(outd, 'qdrpl.json'), 'w'), indent=1)
assert ok, 'quadrupole tensor fails the symmetry / magnitude checks: inspect before using it'
with open(os.path.join(outd, 'quadrupole.fmt'), 'w') as f:
    f.write('  atom   dir       Qxx         Qyy         Qzz         Qyz         Qxz         Qxy\n')
    for k in range(2):
        for a in range(3):
            t = Q[k, a]
            f.write(f'{k + 1:5d} {a + 1:5d}  ' + ' '.join(f'{v:11.6f}' for v in (t[0, 0], t[1, 1], t[2, 2], t[1, 2], t[0, 2], t[0, 1])) + '\n')
print(open(os.path.join(outd, 'quadrupole.fmt')).read())
