"""Digitize published / group SrSn2As2 band structures near E_F for comparison with our DFT (Technical report T3).

Sources (all in docs/):
  * Inzani, Faghaninia & Griffin, PRR 3, 013069 (2021), Fig. 4 (SrSn2As2 panel, PBE+SOC, VASP/PAW) and its
    magnified inset (bottom row). PDF page 5 rendered at 600 dpi with pdftoppm (vector figure).
  * Gibson et al., PRB 91, 205128 (2015) [arXiv:1411.0005], Fig. 4(d) (SrSn2As2, mBJ, WIEN2k). PDF page 23 at 600 dpi.
  * JHU CCD-discovery summary, figure dft_SrSn2As2.png ("SrSn2As2 | R2SCAN"; identical image in the May-2026 group deck).
Method: band pixels are selected by colour (black lines for JHU/Gibson; saturated colours for the orbital-weighted
Inzani lines), every pixel column is split into runs of band pixels, and each run centre gives one (k, E) point.
Pixel -> energy uses the axis ticks found in the image; pixel -> k maps the vertical high-symmetry lines piecewise
linearly onto OUR path coordinate (1/Angstrom, experimental lattice) so the points overlay our bands directly.
Calibration points are stored in the output JSON. Output: data/calculations/T3_digitized_reference_bands.json and
latex/figures/T3_digitization_check.(pdf|png).
"""
import os, json, subprocess, tempfile
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fig_T3_common import ROOT, DIGI, kpath, SEEK, GIBSON, tick_labels
import figstyle as fs

DOCS = os.path.join(ROOT, 'docs')
INZ_PDF = os.path.join(DOCS, 'Semiconductors', '2021_DM_ inspin_orbit_semiconductors.pdf')
GIB_PDF = os.path.join(DOCS, 'Literature', 'SrSn2As2 family', '2015_Gibson_3D_Dirac_semimetals_design_SrSn2As2_mBJ.pdf')
JHU_PNG = os.path.join(DOCS, 'ccd_discovery_summary-2', 'figures', 'dft_SrSn2As2.png')


def render(pdf, page, x, y, w, h, dpi=600):
    d = tempfile.mkdtemp()
    out = os.path.join(d, 'crop')
    subprocess.run(['pdftoppm', '-f', str(page), '-l', str(page), '-r', str(dpi), '-x', str(x), '-y', str(y),
                    '-W', str(w), '-H', str(h), '-png', pdf, out], check=True)
    f = [os.path.join(d, n) for n in os.listdir(d) if n.endswith('.png')][0]
    return np.asarray(Image.open(f).convert('RGB')).astype(int)


def runs(mask_col):
    idx = np.flatnonzero(mask_col)
    if len(idx) == 0:
        return []
    br = np.flatnonzero(np.diff(idx) > 1)
    starts = np.r_[idx[0], idx[br + 1]]; ends = np.r_[idx[br], idx[-1]]
    return list(zip(starts, ends))


def extract(mask, xcols, ymin, ymax, maxrun=60):
    pts = []
    for x in xcols:
        for s, e in runs(mask[ymin:ymax, x]):
            if e - s + 1 <= maxrun:
                pts.append((x, ymin + 0.5 * (s + e), e - s + 1))
    return np.array(pts, float)


def xmap(px_lines, path_x):
    return lambda px: np.interp(px, px_lines, path_x)


def edges(xk, E, emid, xgrid):
    """Top valence band (highest point below emid) and bottom conduction band (lowest point above emid) per column."""
    vb, cb = np.full(len(xgrid), np.nan), np.full(len(xgrid), np.nan)
    for i, xv in enumerate(xgrid):
        sel = np.abs(xk - xv) < 1e-9
        e = E[sel]
        if (e < emid).any():
            vb[i] = e[e < emid].max()
        if (e > emid).any():
            cb[i] = e[e > emid].min()
    return vb, cb


def summary(xg, vb, cb, ticks, near_gamma=0.15):
    """Band-edge numbers (eV, relative to the paper's E_F) from the digitized top VB / bottom CB."""
    ok_v, ok_c = ~np.isnan(vb), ~np.isnan(cb)
    V = lambda x: float(np.interp(x, xg[ok_v], vb[ok_v])); C = lambda x: float(np.interp(x, xg[ok_c], cb[ok_c]))
    out = {'VBM': float(np.nanmax(vb)), 'x_VBM': float(xg[np.nanargmax(vb)]),
           'CBM_path': float(np.nanmin(cb)), 'x_CBM': float(xg[np.nanargmin(cb)])}
    out['indirect_path'] = out['CBM_path'] - out['VBM']
    both = ok_v & ok_c
    out['direct_min'] = float(np.min(cb[both] - vb[both])); out['x_direct_min'] = float(xg[both][np.argmin(cb[both] - vb[both])])
    gam = [x for x, n in ticks if n == 'G']
    out['VB_Gamma'] = V(gam[len(gam) // 2]); out['CB_Gamma'] = C(gam[len(gam) // 2])     # interior Gamma (both sides sampled)
    for x, n in ticks:
        for lab in n.split('|'):
            key = {'G': 'Gamma'}.get(lab, lab)
            out.setdefault(f'VB_{key}', V(x)); out.setdefault(f'CB_{key}', C(x))
    return out


def inzani():
    # --- main panel (Fig. 4, SrSn2As2), crop origin (2080, 560) px at 600 dpi on page 5 ---
    a = render(INZ_PDF, 5, 2080, 560, 860, 1000)
    sat = a.max(2) - a.min(2); band = (a.max(2) < 235) & (sat >= 14)          # coloured or tinted line pixels; black/grey excluded
    yt = {1.6: 214.5, 0.8: 357.0, 0.0: 499.0, -0.8: 640.5, -1.6: 783.5}          # tick rows found in the image
    py = np.polyfit(list(yt.values()), list(yt.keys()), 1)
    pxl = [64.5, 114.5, 247.5, 322.0, 443.0, 586.0, 652.0, 777.0]               # G T H2|H0 L G S0|S2 F G (black lines)
    k, xpath, ticks = kpath(SEEK); xt = [p for p, _ in ticks]
    fx = xmap(pxl, xt)
    cols = [x for x in range(66, 776) if min(abs(x - p) for p in pxl) > 3]
    P = extract(band, cols, 146, 853)
    xk, E = fx(P[:, 0]), np.polyval(py, P[:, 1])
    dE = abs(py[0]); dk = float(np.mean(np.diff(xt) / np.diff(pxl)))
    # --- magnified inset (bottom row): region = black box drawn around Gamma in the main panel ---
    # box in main panel: x 380..507, y 435.5..562.5 (127 x 127 px). Inset frame x 56.5..633, y 38.5..615 (577 px),
    # crop origin (2150, 1520). Scale = box size / inset size; the energy zero is the dashed E_F line of the inset (y=335;
    # the frame centre is y=326.8, i.e. the box centre agrees with E_F to 8 inset px = 1.8 main-panel px = 10 meV).
    b = render(INZ_PDF, 5, 2150, 1520, 800, 720)
    satb = b.max(2) - b.min(2); bandb = (satb > 50) & (b.max(2) > 60)
    eV_per_px = (127.0 / 177.81) / 576.5                       # 177.81 px/eV in the main panel
    kL = (443 - 380) / ((322 - 443) / (xt[3] - xt[4]))         # 1/A left of Gamma (L-Gamma scale)
    kR = (507 - 443) / ((586 - 443) / (xt[5] - xt[4]))         # right (Gamma-S0 scale)
    gx = 346.5
    colsb = [x for x in range(60, 630) if abs(x - gx) > 8]
    Pb = extract(bandb, colsb, 42, 612, maxrun=200)
    xb = np.where(Pb[:, 0] < gx, xt[4] - (gx - Pb[:, 0]) / (gx - 56.5) * kL, xt[4] + (Pb[:, 0] - gx) / (633 - gx) * kR)
    Eb = -(Pb[:, 1] - 335.0) * eV_per_px
    emid = 0.03
    xg = np.unique(xk); vb, cb = edges(xk, E, emid, xg)
    xgb = np.unique(xb); vbb, cbb = edges(xb, Eb, emid, xgb)
    s_main = summary(xg, vb, cb, ticks)
    s_inset = summary(xgb, vbb, cbb, [(xt[4], 'G')])
    return dict(
        source='Inzani, Faghaninia & Griffin, Phys. Rev. Research 3, 013069 (2021)', figure='Fig. 4, SrSn2As2 panel + magnified inset',
        functional='PBE+SOC (VASP, PAW, PBE-relaxed structure)', energy_reference='E - E_F (paper: E_F = 0)',
        path='seekpath hR1: G-T-H2|H0-L-G-S0|S2-F-G', render='pdftoppm -r 600, page 5, crop (x,y,W,H)=(2080,560,860,1000); inset (2150,1520,800,720)',
        calibration=dict(y_ticks_px_to_eV=yt, x_label_lines_px=dict(zip(['G', 'T', 'H2|H0', 'L', 'G', 'S0|S2', 'F', 'G'], pxl)),
                         x_label_lines_path_invA=xt, inset=dict(box_main_px=[380, 507, 435.5, 562.5], inset_frame_px=[56.5, 633, 38.5, 615],
                                                                 E_F_line_px=335.0, Gamma_line_px=gx, eV_per_px=eV_per_px)),
        pixel_size=dict(main_meV=1e3 * dE, main_invA=dk, inset_meV=1e3 * eV_per_px, inset_invA=kR / (633 - gx)),
        line_halfwidth_meV=dict(main=1e3 * dE * np.median(P[:, 2]) / 2, inset=1e3 * eV_per_px * 12),
        points=dict(x_invA=xk.tolist(), E_eV=E.tolist()), inset_points=dict(x_invA=xb.tolist(), E_eV=Eb.tolist()),
        edges=dict(x=xg.tolist(), vb=vb.tolist(), cb=cb.tolist(), emid=emid),
        inset_edges=dict(x=xgb.tolist(), vb=vbb.tolist(), cb=cbb.tolist()),
        summary_main=s_main, summary_inset=s_inset), (a, P, b, Pb)


def gibson():
    a = render(GIB_PDF, 23, 2560, 1900, 1420, 1080)
    dark = a.max(2) < 110
    ytop, ybot, yef = 69.5, 989.0, 530.0                 # frame top (+2.0 eV), bottom (-2.0 eV), E_F line (0)
    py = np.polyfit([ytop, yef, ybot], [2.0, 0.0, -2.0], 1)
    pxl = [325.0, 690.0, 834.0, 1190.0, 1334.0]           # G F L G Z
    k, xpath, ticks = kpath(GIBSON); xt = [p for p, _ in ticks]
    fx = xmap(pxl, xt)
    mask = dark.copy()
    mask[555:630, 400:690] = False                        # 'SrSn2As2' label
    for yy in (ytop, yef, ybot):
        mask[int(yy) - 3:int(yy) + 4, :] = False
    cols = [x for x in range(340, 1331) if min(abs(x - p) for p in pxl) > 4]
    P = extract(mask, cols, 74, 986)
    xk, E = fx(P[:, 0]), np.polyval(py, P[:, 1])
    emid = 0.03
    xg = np.unique(xk); vb, cb = edges(xk, E, emid, xg)
    dE = abs(py[0]); dk = float(np.mean(np.diff(xt) / np.diff(pxl)))
    return dict(
        source='Gibson et al., Phys. Rev. B 91, 205128 (2015), arXiv:1411.0005', figure='Fig. 4(d)',
        functional='mBJ (WIEN2k, FP-LAPW; SOC included: E_g doublets split at Gamma; structure not stated)',
        energy_reference='E - E_F (paper)', path='G-F-L-G-Z with F=(b1+b2)/2, L=-b3/2 (F-L along k_z), Z=T',
        render='pdftoppm -r 600, page 23, crop (2560,1900,1420,1080)',
        calibration=dict(y_px_to_eV={'2.0': ytop, '0.0': yef, '-2.0': ybot}, x_label_lines_px=dict(zip(['G', 'F', 'L', 'G', 'Z'], pxl)),
                         x_label_lines_path_invA=xt,
                         note='segment ratios 365:144:356:144 px match |GF|:|FL|:|LG|:|GZ| = 0.894:0.353:0.871:0.353 1/A to 0.3%'),
        pixel_size=dict(meV=1e3 * dE, invA=dk), line_halfwidth_meV=1e3 * dE * np.median(P[:, 2]) / 2,
        points=dict(x_invA=xk.tolist(), E_eV=E.tolist()), edges=dict(x=xg.tolist(), vb=vb.tolist(), cb=cb.tolist(), emid=emid),
        summary=summary(xg, vb, cb, ticks)), (a, P)


def jhu():
    a = np.asarray(Image.open(JHU_PNG).convert('RGB')).astype(int)
    dark = a.max(2) < 110
    yt = {2.0: 35.5, 1.5: 147.5, 1.0: 258.5, 0.5: 370.5, 0.0: 482.5, -0.5: 593.5, -1.0: 705.5, -1.5: 817.5, -2.0: 928.5}
    py = np.polyfit(list(yt.values()), list(yt.keys()), 1)
    pxl = [184.5, 284.5, 553.5, 703.5, 947.5, 1231.5, 1366.5, 1616.5]       # gray grid lines / x ticks
    k, xpath, ticks = kpath(SEEK); xt = [p for p, _ in ticks]
    fx = xmap(pxl, xt)
    cols = list(range(189, 1613))
    P = extract(dark, cols, 40, 925)
    xk, E = fx(P[:, 0]), np.polyval(py, P[:, 1])
    emid = 0.074                                   # midway between their VBM (E_F+0.064) and CBM (E_F+0.084)
    xg = np.unique(xk); vb, cb = edges(xk, E, emid, xg)
    seg_px = np.diff(pxl); seg_k = np.diff(xt)
    ratio = seg_px / seg_k
    dE = abs(py[0]); dk = float(np.mean(seg_k / seg_px))
    return dict(
        source='JHU CCD-discovery summary (docs/ccd_discovery_summary-2), figure dft_SrSn2As2.png; same image in group deck 2026-05-15',
        figure='SrSn2As2 | R2SCAN', functional='r2SCAN (code, structure and SOC not stated; see T3 report: bands match r2SCAN WITHOUT SOC)',
        stated=dict(indirect_gap=0.021, direct_gap=0.023, VBM=10.449, VBM_kindex=327, CBM=10.469, CBM_kindex=177, E_F=10.385),
        energy_reference='E - E_F with E_F = 10.385 eV (their VBM is E_F + 0.064 eV)',
        path='G-T-H2-L-G-S0-F-G as labelled = seekpath hR1 with the H2|H0 and S0|S2 jumps drawn as single ticks '
             '(segment lengths match H0-L and S2-F, not S0-F)',
        calibration=dict(y_ticks_px_to_eV=yt, x_label_lines_px=dict(zip(['G', 'T', 'H2', 'L', 'G', 'S0', 'F', 'G'], pxl)),
                         x_label_lines_path_invA=xt, px_per_invA_by_segment=ratio.tolist()),
        pixel_size=dict(meV=1e3 * dE, invA=dk), line_halfwidth_meV=1e3 * dE * np.median(P[:, 2]) / 2,
        points=dict(x_invA=xk.tolist(), E_eV=E.tolist()), edges=dict(x=xg.tolist(), vb=vb.tolist(), cb=cb.tolist(), emid=emid),
        summary=summary(xg, vb, cb, ticks)), (a, P, pxl)


def main():
    fs.use()
    inz, (ai, Pi, bi, Pbi) = inzani()
    gib, (ag, Pg) = gibson()
    jh, (aj, Pj, pxlj) = jhu()
    out = {'Inzani2021_PBE_SOC_Fig4': inz, 'Gibson2015_mBJ_Fig4d': gib, 'JHU_r2SCAN_ccd_summary': jh,
           '_note': 'Digitized for validation in latex/parts/T3_srsn2as2_electronic_structure.tex by src/analysis/fig_T3_digitize.py. '
                    'x_invA = position on OUR path coordinate (experimental lattice), E_eV relative to the paper E_F.'}
    os.makedirs(os.path.dirname(DIGI), exist_ok=True)
    json.dump(out, open(DIGI, 'w'), indent=1, default=float)
    for n, d in (('Inzani main', inz['summary_main']), ('Inzani inset', inz['summary_inset']), ('Gibson', gib['summary']), ('JHU', jh['summary'])):
        print(n, {k: round(v, 3) for k, v in d.items()})
    print('pixel sizes', inz['pixel_size'], gib['pixel_size'], jh['pixel_size'], 'JHU px/invA', np.round(jh['calibration']['px_per_invA_by_segment'], 1))
    # check figure: original pixels with the digitized run centres on top
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.6), gridspec_kw=dict(width_ratios=[0.86, 0.8, 1.42, 1.65]))
    for ax, img, P, t in ((axs[0], ai, Pi, 'Inzani Fig. 4 (PBE+SOC)'), (axs[1], bi, Pbi, 'Inzani inset'),
                          (axs[2], ag, Pg, 'Gibson Fig. 4(d) (mBJ)'), (axs[3], aj, Pj, 'JHU (r$^2$SCAN)')):
        ax.imshow(img.astype(np.uint8)); ax.plot(P[:, 0], P[:, 1], '.', ms=0.6, color=fs.SERIES[1], label='digitized run centres')
        ax.set_title(t, fontsize=7.5); ax.axis('off')
    axs[3].set_xlim(150, 1640); axs[3].set_ylim(960, 10)
    axs[0].legend(loc='lower left', fontsize=6, markerscale=8, bbox_to_anchor=(0, -0.2))
    fig.tight_layout(); fs.save(fig, 'T3_digitization_check')


if __name__ == '__main__':
    main()
