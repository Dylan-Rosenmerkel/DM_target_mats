"""Compare two EPW linewidth runs on the same k set (2026-12-04): checks that the small-q (QMAX/filqf) run reproduces the full
fine-q-grid run. Exit 1 if any line with Im Sigma above 1e-3 of the max differs by more than RTOL.
    python dft/Si_epw/compare_linewidths.py RUN_A RUN_B [RTOL]
"""
import os, sys
import numpy as np

a_dir, b_dir = sys.argv[1], sys.argv[2]
rtol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-4
bad = False
for T in (135, 185):
    a = np.loadtxt(os.path.join(a_dir, f'linewidth.elself.{T}.000K'), comments='#')
    b = np.loadtxt(os.path.join(b_dir, f'linewidth.elself.{T}.000K'), comments='#')
    if a.shape != b.shape or not np.allclose(a[:, :3], b[:, :3], rtol=0, atol=1e-8):
        print(f'T {T}: k/band/energy columns differ ({a.shape} vs {b.shape})'); bad = True; continue
    big = np.maximum(np.abs(a[:, 3]), np.abs(b[:, 3])) > 1e-3 * np.abs(a[:, 3]).max()
    rel = np.abs(a[big, 3] - b[big, 3]) / np.abs(a[big, 3])
    print(f'T {T}: {big.sum()} lines, max rel diff {rel.max():.2e}, median {np.median(rel):.2e}')
    bad |= rel.max() > rtol
print('MISMATCH' if bad else 'MATCH')
sys.exit(1 if bad else 0)
