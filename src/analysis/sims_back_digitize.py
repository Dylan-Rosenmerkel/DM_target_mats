"""Digitize the phosphorus (Cs2P+, calibrated) curve of the back-side ToF-SIMS plot (docs/ccd_discovery_summary-2/figures/
tofsims_back.png, right panel) into depth (um, from the outer surface) and concentration (cm^-3).

Axis calibration, found from the image itself (dark-pixel scan): right-panel spines at x = 473 / 756 px and y = 68 / 507 px;
x major ticks (row 511) at 585 px (1000 nm) and 698 px (2000 nm), so 113 px/um and 0 nm at 472 px; minor ticks every 22.6 px
(200 nm); y major ticks (column 468) at 73, 147, 295, 370, 444 px = 1e23, 1e22, 1e20, 1e19, 1e18 (74.2 px per decade).
The curve: pixels with B > 150, R < 90, G < 90, followed column by column (the cluster nearest the previous column, so the blue
"Cs2P+" labels are skipped). Accuracy ~1 px: +-0.01 um in depth, +-3 % in concentration, on top of the SIMS's own calibration
(Si-calibrated depth axis: oxide and nitride layers above the poly carry ~30 % depth uncertainty).

Run: python src/analysis/sims_back_digitize.py -> data/pcc/sims_back_P_digitized.json (read by dmtargets.cce_models.sims_doping_table)
"""
import json
from pathlib import Path

import numpy as np
from PIL import Image

REPO = Path(__file__).resolve().parents[2]
PNG = REPO / 'docs' / 'ccd_discovery_summary-2' / 'figures' / 'tofsims_back.png'
X0, PX_PER_UM = 472.0, 113.0
Y_1E23, PX_PER_DECADE = 73.0, 74.2
SPINE = dict(left=473, right=756, top=68, bottom=507)


def digitize():
    im = np.asarray(Image.open(PNG).convert('RGB')).astype(int)
    r, g, b = im[..., 0], im[..., 1], im[..., 2]
    blue = (b > 150) & (r < 90) & (g < 90)
    prev, pts = None, []
    for x in range(SPINE['left'] + 2, SPINE['right'] - 1):
        ys = np.where(blue[SPINE['top'] + 1:SPINE['bottom'] - 1, x])[0] + SPINE['top'] + 1
        if len(ys) == 0:
            continue
        clusters = np.split(ys, np.where(np.diff(ys) > 2)[0] + 1)
        cents = [c.mean() for c in clusters]
        y = cents[int(np.argmax([len(c) for c in clusters]))] if prev is None else min(cents, key=lambda c: abs(c - prev))
        if prev is not None and abs(y - prev) > 25:
            continue
        prev = y
        pts.append(((x - X0) / PX_PER_UM, 10 ** (23 - (y - Y_1E23) / PX_PER_DECADE)))
    return np.array(pts)


def main():
    pts = digitize()
    # sanity checks against features read by eye: outer-oxide dip ~2e19 near 0.25 um, gettering-poly plateau ~3.2e20 at 1.0-1.3 um,
    # ~3e19 at the deep end (~2.4 um)
    at = lambda d: pts[np.argmin(abs(pts[:, 0] - d)), 1]
    assert 1e19 < at(0.25) < 3e19 and 2.8e20 < at(1.1) < 3.6e20 and 2.5e19 < at(2.4) < 3.6e19, 'axis calibration check failed'
    out = dict(source=str(PNG.relative_to(REPO)), depth_um=pts[:, 0].round(4).tolist(), P_cm3=pts[:, 1].tolist(),
               note='Cs2P+ calibrated concentration, right panel; depth from the outer surface (Si-calibrated SIMS depth)')
    json.dump(out, open(REPO / 'data' / 'pcc' / 'sims_back_P_digitized.json', 'w'), indent=1)
    for d in (0.25, 0.4, 1.0, 1.3, 1.4, 1.5, 1.6, 1.8, 2.0, 2.2, 2.4):
        print(f'{d:.2f} um: {at(d):.2e} cm^-3')


if __name__ == '__main__':
    main()
