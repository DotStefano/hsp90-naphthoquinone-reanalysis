#!/usr/bin/env python3
"""Recover the viability and EC50 data from Figures 15 and 16 of the thesis.

No raw records survive from the original experiments, so the numbers are read off
the published figures by pixel analysis. Both axes are calibrated on the printed
tick marks, and the recovered values are checked against the protocol concentrations
and the published means and error bars.

    python extract_figure_data.py path/to/thesis.pdf [-o data]

Requires: pypdfium2, pillow, numpy, scipy.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import pypdfium2 as pdfium
from PIL import Image
from scipy import ndimage

SCALE = 8                                   # render factor, ~576 dpi
CONC = [0.4, 0.8, 1.6, 3.125, 6.25, 12.5, 25, 50]       # uM, from the protocol

# Panel geometry in the rendered page, found once by locating the axis lines.
# x1   pixel column of the 1 uM tick          dec   pixels per decade
# top  pixel row of 150 % viability           bot   pixel row of 0 %
FIG15 = {
    "HEK293A":    dict(x1=1039.0, dec=(1888.0 - 1039.0) / 2, top=2006, bot=2721),
    "MDA-MB-231": dict(x1=2918.0, dec=(3782.0 - 2918.0) / 2, top=2012, bot=2738),
}
FIG16 = dict(xaxis=1922, top=809, bot=1775, ymax=15.0)   # EC50 axis, 0-15 uM


def render(pdf: pdfium.PdfDocument, page: int) -> np.ndarray:
    return np.array(pdf[page - 1].render(scale=SCALE).to_pil().convert("RGB"))


def masks(img: np.ndarray):
    r, g, b = (img[:, :, i].astype(int) for i in range(3))
    dark = (r < 150) & (g < 150) & (b < 150)
    red = (r > 130) & (r - g > 60) & (r - b > 60)
    return dark, red


def blobs(mask: np.ndarray, radius: int = 8, min_px: int = 150):
    """Markers survive an opening by a disk; thin lines and curves do not."""
    k = np.array([[(i - radius) ** 2 + (j - radius) ** 2 <= radius ** 2
                   for j in range(2 * radius + 1)] for i in range(2 * radius + 1)])
    opened = ndimage.binary_dilation(ndimage.binary_erosion(mask, k), k) & mask
    lab, n = ndimage.label(opened)
    out = []
    for (cy, cx), size in zip(ndimage.center_of_mass(opened, lab, range(1, n + 1)),
                              ndimage.sum(opened, lab, range(1, n + 1))):
        if size > min_px:
            out.append((float(cx), float(cy), float(size)))
    return out


def extract_fig15(pdf) -> list[dict]:
    img = render(pdf, 33)
    dark, red = masks(img)
    rows = []
    for line, p in FIG15.items():
        for compound, mask in (("5", dark), ("9", red)):
            found = blobs(mask[p["top"] - 30:p["bot"] - 2, :])
            for c in CONC:
                x = p["x1"] + p["dec"] * np.log10(c)
                near = [b for b in found if abs(b[0] - x) < 18]
                if not near:                       # occluded by the other series
                    rows.append(dict(conc=c, line=line, compound=compound, viability=""))
                    continue
                cy = max(near, key=lambda z: z[2])[1] + p["top"] - 30
                v = 150.0 * (p["bot"] - cy) / (p["bot"] - p["top"])
                rows.append(dict(conc=c, line=line, compound=compound, viability=round(v, 1)))
    return rows


def extract_fig16(pdf) -> list[dict]:
    """Three EC50 replicates per line. One point per group sits on the bar edge and
    is recovered from the published mean; the recomputed SEM is checked against the
    drawn error bar."""
    img = render(pdf, 34)
    dark, red = masks(img)
    g = FIG16
    val = lambda row: g["ymax"] * (g["bot"] - row) / (g["bot"] - g["top"])
    rows = []
    for line, mask, span in (("MDA-MB-231", dark, (2000, 2450)),
                             ("HEK293A", red, (2300, 2900))):
        colsum = mask[g["top"]:g["bot"], :].sum(axis=0)
        sides = [c for c in range(*span) if colsum[c] > 300]
        left, right = min(sides), max(sides)
        inner = mask[g["top"]:g["bot"], left + 25:right - 25]
        bar_top = g["top"] + int(np.argmax(inner.sum(axis=1) > 0.85 * inner.shape[1]))
        mean = val(bar_top)

        centre = (left + right) // 2
        pts = sorted(val(y + g["top"] - 40)
                     for _, y, s in blobs(mask[g["top"] - 40:g["bot"] - 4,
                                               centre - 120:centre + 120], radius=7)
                     if s < 2000)
        third = 3 * mean - sum(pts)                       # the point hidden by the bar
        vals = sorted(pts + [third], reverse=True)
        sem = np.std(vals, ddof=1) / np.sqrt(3)

        strip = mask[g["top"]:g["bot"], centre - 90:centre + 90]
        caps = [g["top"] + i for i, w in enumerate(strip.sum(axis=1))
                if 90 <= w <= 150 and abs(g["top"] + i - bar_top) > 25]
        drawn = (val(min(caps)) - val(max(caps))) / 2 if caps else float("nan")
        ok = abs(sem - drawn) < 0.25
        print(f"  {line}: mean {mean:.2f}, SEM recomputed {sem:.3f} vs drawn {drawn:.3f}"
              f"  -> {'consistent' if ok else 'INCONSISTENT'}", file=sys.stderr)
        if not ok:
            raise SystemExit("recovered replicates do not reproduce the plotted error bar")
        rows += [dict(line=line, ec50=round(v, 2)) for v in vals]
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pdf", type=Path, help="the thesis PDF")
    ap.add_argument("-o", "--out", type=Path, default=Path("data"))
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    pdf = pdfium.PdfDocument(str(a.pdf))

    f15 = extract_fig15(pdf)
    with open(a.out / "fig15_viability.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, ["conc", "line", "compound", "viability"]); w.writeheader()
        w.writerows(f15)
    got = sum(r["viability"] != "" for r in f15)
    print(f"Figure 15: {got}/{len(f15)} points recovered", file=sys.stderr)

    print("Figure 16:", file=sys.stderr)
    f16 = extract_fig16(pdf)
    with open(a.out / "fig16_ec50.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, ["line", "ec50"]); w.writeheader(); w.writerows(f16)
    print(f"Wrote {a.out}/fig15_viability.csv and {a.out}/fig16_ec50.csv", file=sys.stderr)


if __name__ == "__main__":
    main()
