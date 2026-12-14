"""Three schematic band diagrams for a backside absorber on a depleted Si CCD (p-channel, hole collection):
(a) the alignment we need, (b) a hole step, (c) a broken gap that leaks. Writes figures/band_window.{png,pdf}."""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'figures')
RED = '#c0392b'
XI = 0.4                       # interface
SI_EG, TILT = 1.17, 0.55       # Si gap; band rise across the depleted Si (bias field)


def si_ev(x):
    return TILT * (x - XI) / (1 - XI)


def panel(ax, ev_abs, ec_abs, title):
    ax.fill_between([0, XI], ev_abs, ec_abs, color='0.93', lw=0)
    ax.fill_between([XI, 1], [0, TILT], [SI_EG, SI_EG + TILT], color='0.93', lw=0)
    for y0, y1 in ((ec_abs, SI_EG), (ev_abs, 0)):
        ax.plot([0, XI, XI, 1], [y0, y0, y1, y1 + TILT], color='k', lw=1.8)
    ax.axvline(XI, color='0.6', lw=0.8, ls=':')
    ax.text(-0.02, ec_abs, r'$E_c$', ha='right', va='center', fontsize=11)
    ax.text(-0.02, ev_abs, r'$E_v$', ha='right', va='center', fontsize=11)
    ax.text(XI / 2, -0.95, 'absorber', ha='center', fontsize=10)
    ax.text((1 + XI) / 2, -0.95, 'Si (depleted)', ha='center', fontsize=10)
    ax.set_title(title, fontsize=11, loc='left')
    ax.set_xlim(-0.08, 1.0); ax.set_ylim(-1.0, 1.85); ax.axis('off')


def hole(ax, x, y):
    ax.plot(x, y, 'o', ms=7, mfc='white', mec=RED, mew=1.6, zorder=5)


def arrow(ax, xy0, xy1, **kw):
    ax.annotate('', xy=xy1, xytext=xy0, arrowprops=dict(arrowstyle='->', color=RED, lw=1.6, **kw))


fig, axs = plt.subplots(1, 3, figsize=(11, 3.7))
d = -0.07                      # holes drawn just below the valence-band edge

# (a) Si's valence-band top inside the absorber gap
ax = axs[0]
panel(ax, -0.3, 0.35, '(a) Works')
ax.plot([0, XI], [0, 0], color='k', lw=0.9, ls='--')
ax.text(0.02, 0.05, r'$E_v$(Si) inside the gap', fontsize=9)
hole(ax, 0.15, -0.3 + d)
arrow(ax, (0.17, -0.3 + d), (XI - 0.01, -0.3 + d))
arrow(ax, (XI + 0.01, d), (0.92, si_ev(0.92) + d))
ax.text(0.72, si_ev(0.72) - 0.3, 'hole drifts to\nthe channel', fontsize=9, color=RED, ha='center', va='top')

# (b) absorber valence band above Si's: the hole meets a step
ax = axs[1]
panel(ax, 0.3, 0.9, '(b) Fails: hole blocked')
hole(ax, 0.15, 0.3 + d)
arrow(ax, (0.17, 0.3 + d), (XI - 0.03, 0.3 + d))
ax.plot([XI, XI], [0.02, 0.28], color=RED, lw=1.2)
ax.text(XI - 0.02, 0.1, 'step', fontsize=9, color=RED, ha='right')
ax.text(XI / 2, 1.5, 'field cannot remove\na one-atom-wide step', fontsize=9, ha='center')

# (c) absorber conduction band below Si's valence band: Si electrons leak in
ax = axs[2]
panel(ax, -0.65, -0.3, '(c) Fails: Si leaks into absorber')
ax.plot(XI + 0.05, -0.14, 'o', ms=6, color=RED, zorder=5)
arrow(ax, (XI + 0.03, -0.14), (0.2, -0.14))
ax.text(0.2, -0.08, 'Si electrons', fontsize=9, color=RED, ha='center', va='bottom')
hole(ax, 0.55, si_ev(0.55) + d)
arrow(ax, (0.57, si_ev(0.57) + d), (0.93, si_ev(0.93) + d))
ax.text(0.75, si_ev(0.75) - 0.27, 'dark current', fontsize=9, color=RED, ha='center')

fig.tight_layout()
os.makedirs(OUT, exist_ok=True)
for ext in ('png', 'pdf'):
    fig.savefig(os.path.join(OUT, f'band_window.{ext}'), dpi=200, bbox_inches='tight')
