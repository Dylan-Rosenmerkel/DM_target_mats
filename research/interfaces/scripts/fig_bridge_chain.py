"""Why and how the bridge method places each material against Si: (a) why not stack directly on Si,
(b) one stacked DFT cell, (c) the chain of stacks.
Writes figures/bridge_chain.{png,pdf}. Values: results/dft_offsets.json (PBE, no SOC, natural offsets)."""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'figures')
RED = '#c0392b'
fig, (w, a, b) = plt.subplots(1, 3, figsize=(17, 4.6), gridspec_kw={'width_ratios': [1, 1, 1.5]})

# (a) the problem: Si and InAs atom spacings do not match
for i in range(11):
    w.plot(i, 3.0, 'o', ms=7, color='0.55')
    w.plot([i, i], [2.85, 2.25], color='0.8', lw=0.6, ls=':')
for i in range(10):
    w.plot(i * 1.115, 2.1, 'o', ms=8, color='0.15')
w.text(-0.6, 3.0, 'Si', ha='right', va='center', fontsize=10)
w.text(-0.6, 2.1, 'InAs', ha='right', va='center', fontsize=10)
w.annotate('', xy=(9 * 1.115, 2.42), xytext=(9, 2.42), arrowprops=dict(arrowstyle='<->', color=RED, lw=1.2))
w.text(10.2, 2.55, 'atoms drift out of line (11% per atom)', color=RED, fontsize=9, ha='right')
w.text(-1.5, 1.45, 'DFT needs one block that repeats, so the two must fit:', fontsize=9)
w.text(-1.5, 1.0, '- squash InAs 11%: its bands move by several 0.1 eV', fontsize=9)
w.text(-1.5, 0.6, '- or line up 9 InAs with 10 Si: thousands of atoms', fontsize=9)
w.text(-1.5, 0.2, '- or compare each to vacuum: only good to 0.3 eV', fontsize=9)
w.text(-1.5, -0.4, 'We need 0.1 eV, so: stack pairs that nearly fit (b)\nand add their offsets up to Si (c).', fontsize=9,
       color=RED)
w.set_xlim(-1.6, 11.2); w.set_ylim(-0.9, 3.9); w.axis('off')
w.set_title('(a) Why not put each material directly on Si', fontsize=11, loc='left')

# (a) one link: 4 layers of A + 4 layers of B in one periodic DFT cell
for i in range(16):
    x = i + 0.5
    col = '0.55' if (i // 4) % 2 == 0 else '0.2'
    a.plot([x, x], [2.0, 3.0], color=col, lw=3)
for k, nm in enumerate(['AlAs', 'InAs', 'AlAs', 'InAs']):
    a.text(4 * k + 2, 3.15, nm, ha='center', fontsize=9)
a.plot([0, 8], [3.55, 3.55], color='k', lw=0.8)
a.text(4, 3.65, 'one DFT cell (repeats)', ha='center', fontsize=9)
# averaged electrostatic potential: flat in each material, step at each interface
xs, ys = [0], [1.0]
for k in range(4):
    v = 1.0 if k % 2 == 0 else 1.45
    xs += [4 * k, 4 * k + 4]; ys += [v, v]
a.plot(xs[1:], ys[1:], color='k', lw=1.5)
a.plot([8, 9.6], [1.45, 1.45], color=RED, lw=0.8, ls=':')
a.annotate('', xy=(9.3, 1.45), xytext=(9.3, 1.0), arrowprops=dict(arrowstyle='<->', color=RED, lw=1.3))
a.text(9.55, 1.22, r'$\Delta V$', color=RED, fontsize=10, va='center')
a.text(8, 0.55, r'average potential across the layers; $\Delta V$ is the step', ha='center', fontsize=9)
a.text(8, -0.35, r'offset = $\Delta V$ + [$E_v - \bar V$]$_B$ $-$ [$E_v - \bar V$]$_A$' '\n'
       '(the brackets come from each bulk material alone)', ha='center', fontsize=9)
a.set_xlim(-0.5, 16.5); a.set_ylim(-0.9, 3.9); a.axis('off')
a.set_title('(b) One link: two materials stacked in DFT', fontsize=11, loc='left')

# (b) the chain: valence-band top relative to Si (PBE, no SOC)
mats = {'Si': (0, 0.0), 'AlAs': (1, -0.362), 'GaAs': (2, 0.085), 'InAs': (3, 0.126),
        'ZnTe': (4, -0.044), 'CdTe': (5, None), 'HgTe': (6, None)}
links = [('Si', 'AlAs', '-0.36', '4%'), ('AlAs', 'GaAs', '+0.45', '0.1%'), ('AlAs', 'InAs', '+0.49', '7%'),
         ('InAs', 'ZnTe', '-0.17', '0.8%'), ('ZnTe', 'CdTe', 'running', '6%'), ('CdTe', 'HgTe', 'running', '0.3%')]
b.axhline(0, color='0.6', lw=0.8, ls='--')
b.text(6.45, -0.03, 'Si valence top', fontsize=8, color='0.4', ha='right', va='top')
b.axhspan(-0.75, 0, color='0.94', lw=0)
b.text(6.45, -0.7, 'absorber must sit here (at or below Si)', fontsize=8, color='0.4', ha='right')
for nm, (x, y) in mats.items():
    if y is None:
        b.text(x, 0.45, '?', ha='center', fontsize=13, color='0.5')
        b.text(x, 0.62, nm, ha='center', fontsize=10, color='0.5')
    else:
        b.plot([x - 0.3, x + 0.3], [y, y], color='k', lw=2.2)
        b.text(x, y + 0.04 if y >= 0 else y - 0.04, f'{nm}\n{y:+.2f}', ha='center', va='bottom' if y >= 0 else 'top', fontsize=9)
lab = {('Si', 'AlAs'): (0.6, -0.2, 'left'), ('AlAs', 'GaAs'): (1.45, -0.12, 'right'),
       ('AlAs', 'InAs'): (2.3, -0.12, 'left'), ('InAs', 'ZnTe'): (3.55, 0.1, 'left'),
       ('ZnTe', 'CdTe'): (4.55, 0.18, 'left'), ('CdTe', 'HgTe'): (5.5, 0.34, 'center')}
for p, q, off, mm in links:
    (x0, y0), (x1, y1) = mats[p], mats[q]
    y0 = 0.42 if y0 is None else y0
    y1 = 0.42 if y1 is None else y1
    done = off != 'running'
    c = RED if done else '0.55'
    b.annotate('', xy=(x1 - 0.12, y1), xytext=(x0 + 0.12, y0),
               arrowprops=dict(arrowstyle='->', color=c, lw=1.2, ls='-' if done else '--', shrinkA=0, shrinkB=0))
    lx, ly, ha = lab[(p, q)]
    b.text(lx, ly, f'{off} ({mm})', ha=ha, va='center', fontsize=8, color=c,
           bbox=dict(fc='white', ec='none', pad=0.5))
b.set_xlim(-0.6, 6.6); b.set_ylim(-0.9, 0.85)
b.set_xticks([]); b.set_ylabel('valence-band top vs Si (eV)')
for s in ('top', 'right', 'bottom'):
    b.spines[s].set_visible(False)
b.set_title('(c) The chain: each arrow is one stack, offsets add', fontsize=11, loc='left')
b.text(-0.55, 0.8, 'arrow label: offset (eV) and spacing mismatch', fontsize=8, color='0.4')

fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(os.path.join(OUT, f'bridge_chain.{ext}'), dpi=200)
