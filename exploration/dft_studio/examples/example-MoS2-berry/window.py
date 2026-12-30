"""MoS2: curvature, spin and Hall effects: settles which states take part, by how much of the atomic orbitals they hold. Written by DFT Studio.

Run after pw2wannier90.x:   python3 window.py   (needs numpy)"""
import glob
import json
import os

import numpy as np

def settle(window, fixed=False, least=0.02, clear=0.5):
    """Looks at how much of every state the orbitals of the atoms hold (wannier.amn, for orthogonal orbitals), and settles which states take part.

    A free wave in the vacuum next to a layer holds next to nothing of them. States above the gap with less than `least` are left out, or the choice of
    the best subspace would trade antibonding orbitals for such waves: they move behind the others, to energies outside the window. The part that is
    reproduced exactly ends below the first state with less than `clear`, unless its end was chosen by hand (fixed). States of one energy stay together, or
    the orbitals would lose the symmetry of the crystal; the highest ones at every k-point are left out, because their partners may be missing.
    The same idea: Qiao, Pizzi and Marzari, npj Comput. Mater. 9, 208 (2023)."""
    if window['isolated']:
        return window
    with open('wannier.amn') as f:
        title = f.readline()
        nb, nk, nw = (int(v) for v in f.readline().split())
        a = np.loadtxt(f)
    A = np.empty((nk, nw, nb, 2))
    A[a[:, 2].astype(int) - 1, a[:, 1].astype(int) - 1, a[:, 0].astype(int) - 1] = a[:, 3:]
    E = np.loadtxt('wannier.eig')[:, 2].reshape(nk, nb)
    share = (A**2).sum(axis=(1, 3))
    highest = np.zeros(E.shape, bool)
    for k in range(nk):
        group = np.r_[0, np.cumsum(np.diff(E[k]) > 2e-3)]
        share[k] = (np.bincount(group, share[k]) / np.bincount(group))[group]
        highest[k] = group == group[-1]
    out = dict(window)
    low = E[(share < clear) & (E > window['vbm'] + 1e-3)]
    if len(low) and not fixed:
        out['froz_max'] = max(min(window['froz_max'], float(low.min()) - 0.05), window['vbm'] + 1e-3)
    drop = ((share < least) | highest) & (E > out['froz_max'])
    for k in range(nk):                                            # as many as there are orbitals must stay
        best = np.argsort(-share[k], kind='stable')[:nw]
        drop[k, best] = False
    out['left_out'] = float(drop.mean())
    top = float(E.max()) + 1
    lines = []
    with open('wannier.win') as f:
        for x in f.read().splitlines():
            if x.startswith('dis_froz_max'):
                x = f"dis_froz_max = {out['froz_max']:.6f}\ndis_win_max = {top:.6f}"
            if not x.startswith('dis_win_max'):
                lines.append(x)
    with open('wannier.win', 'w') as f:
        f.write('\n'.join(lines) + '\n')
    if not drop.any():
        return out

    order = np.argsort(drop, axis=1, kind='stable')
    np.save('order.npy', order)                                    # for spin.py
    E[drop] = top + 1000
    with open('wannier.eig', 'w') as f:
        f.writelines(f'{n + 1} {k + 1} {E[k, order[k, n]]:.12f}\n' for k in range(nk) for n in range(nb))
    with open('wannier.amn', 'w') as f:
        f.write(title + f'{nb} {nk} {nw}\n')
        for k in range(nk):
            f.writelines(f'{n + 1} {m + 1} {k + 1} {x:.12f} {y:.12f}\n' for m in range(nw) for n, (x, y) in enumerate(A[k, m, order[k]]))
    with open('wannier.mmn') as old, open('new.mmn', 'w') as f:    # lines run over the first state, then over the second one
        f.write(old.readline() + old.readline())
        for head in old:
            i, j = (int(v) - 1 for v in head.split()[:2])
            block = np.array([old.readline() for _ in range(nb * nb)], dtype=object).reshape(nb, nb)
            f.write(head)
            f.writelines(block[order[j]][:, order[i]].ravel())
    os.replace('new.mmn', 'wannier.mmn')
    for name in glob.glob('UNK*'):                                 # the wave functions for drawing: Fortran records
        with open(name, 'rb') as f:
            data = f.read()
        records, at = [], 0
        while at < len(data):
            size = 8 + int(np.frombuffer(data, np.int32, 1, at)[0])
            records.append(data[at:at + size])
            at += size
        each = (len(records) - 1) // nb                            # two per state with spin-orbit coupling
        k = int(np.frombuffer(records[0], np.int32, 6)[4]) - 1
        with open(name, 'wb') as f:
            f.write(records[0])
            for n in order[k]:
                f.write(b''.join(records[1 + each * n:1 + each * (n + 1)]))
    return out

with open('window.json') as f:
    window = settle(json.load(f), fixed=False)
with open('window.json', 'w') as f:
    json.dump(window, f)
print('window', window)
