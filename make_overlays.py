"""Compare the baseline markers plotted in Fig. 1B with the Source Data and with the generator,
and draw the generator's values on the published figure.

Reads the article PDF (sources/), the transcribed sheet (PMC12982531-brillouin-spectra.csv) and
compare.csv. Writes figure_comparison.csv and overlays/figure_1B_overlay.png.

Calibration uses the panel's own axis ticks only: x major ticks 5, 7, ..., 23 GHz and y ticks
0, 0.5, 1, 1.5 x10^4. (The top y tick, at 2 x10^4 on this scale, is relabelled 50 above an
axis break and is not used.) Nothing is
fitted to the markers. Marker centres: circle and square = centre of the bounding box,
triangle = mean of its three corners.

Each trace has 135 vector markers, drawn in the order of sheet rows 5-139 (checked on frequency).
At the 159 cells that replay.py reproduces, this script compares the markers with
  - the Source Data values (draws 0-160 of rng('default'); rand), and
  - the same recipe on draws 2878-3038 of the same stream (0-based):
      2878-2942  1 + 59*rand, trailing 3-point mean   (circles, column B)
      2943-2989  70 + 230*rand                        (squares, column C)
      2990-3038  310 + 730*rand                       (triangles, column D)
It also tries every other start position from 0 to 19,000 for each column.
Exits non-zero if a marker is further than TOL from its value on the later draws.

Run:  python make_overlays.py      (numpy, pymupdf, matplotlib)
"""
import csv
import sys
from pathlib import Path

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import fetch_sources

fetch_sources.fetch()   # downloads what this script reads into sources/, if it is not there

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s41467-026-68984-2.pdf"
TOL = 4.5                                       # AU; about 0.016 pt on the page
SCAN = 19000                                    # last start position tried
START = {"B": 2878, "C": 2943, "D": 2990}       # first draw of each column in the figure
ROWS = np.arange(5, 140)                        # sheet rows plotted (row 140 has no marker)
EDGE = (39, 40, 104, 105)                       # column B cells averaged from both kinds of value
PLOT = fitz.Rect(455, 60, 536, 160)             # the spectra plot of panel B, page 3 (points)
CLIP = fitz.Rect(444.6, 62.6, 537.4, 170.2)     # the same with its axis labels
Z = 14

# ---- published markers, read from the PDF ----
page = fitz.open(PDF)[2]
everything = page.get_drawings()
art = [g for g in everything if g["rect"].intersects(PLOT)]


def centre(g):
    return (g["rect"].x0 + g["rect"].x1) / 2, (g["rect"].y0 + g["rect"].y1) / 2


def is_tick(g):
    return g.get("fill") and abs(g["fill"][0] - .149) < .01 and g["items"][0][0] == "re"


def stroke(g, red):
    return g["type"] == "s" and g.get("color") and abs(g["color"][0] - red) < .01


xt = sorted(centre(g)[0] for g in art if is_tick(g) and g["rect"].width < .6 and 1.0 < g["rect"].height < 1.2)
yt = sorted((centre(g)[1] for g in art if is_tick(g) and 1.0 < g["rect"].width < 1.2 and g["rect"].height < .6),
            reverse=True)
assert len(xt) == 10 and len(yt) == 5, "axis ticks not found as expected"
ax_, bx_ = np.polyfit(xt, np.arange(5, 24, 2), 1)                  # GHz per point
ay_, by_ = np.polyfit(yt[:4], [0, 5000, 10000, 15000], 1)          # AU per point
marks = {
    "B": [centre(g) for g in art
          if g.get("fill") and g["fill"][0] < .01 and g["fill"][2] > .7 and len(g["items"]) == 8],
    "C": [centre(g) for g in art if stroke(g, .85) and g["items"][0][0] == "re"],
    "D": [(np.mean([i[1].x for i in g["items"]]), np.mean([i[1].y for i in g["items"]]))
          for g in art if stroke(g, .93) and len(g["items"]) == 3],
}

# ---- the sheet, the reproduced cells, and the generator ----
sheet = {int(r["sheet_row"]): r for r in csv.DictReader(
    open(HERE / "PMC12982531-brillouin-spectra.csv", encoding="utf-8"))}
compare = {int(r["sheet_row"]): r for r in csv.DictReader(open(HERE / "compare.csv", encoding="utf-8"))}
u = np.random.RandomState(5489).random_sample(SCAN + 200)          # MATLAB rng('default'); rand
mean3 = np.convolve(1 + 59 * u, np.ones(3) / 3, "valid")           # mean3[s] = mean of raw draws s, s+1, s+2
stream = {"B": mean3, "C": 70 + 230 * u, "D": 310 + 730 * u}       # entry s = first value for start s

freq = np.array([float(sheet[r]["Figure 1B Frequency [GHz]"]) for r in ROWS])
series, table, n_on, n_all, ok = {}, [], 0, 0, True
for c in "BCD":
    m = np.array(marks[c])
    assert len(m) == 135, f"column {c}: {len(m)} markers found, 135 expected"
    assert np.abs(ax_ * m[:, 0] + bx_ - freq).max() < .01, "markers are not in sheet-row order"
    plotted = ay_ * m[:, 1] + by_
    file_v = np.array([float(sheet[r][f"Figure 1B Intensity [AU] (col {c})"]) for r in ROWS])
    cell = np.array([bool(compare.get(r, {}).get(f"{c}_generated")) for r in ROWS])
    n = int(cell.sum())
    later = stream[c][START[c]:START[c] + n]
    d_file, d_later = np.abs(plotted - file_v), np.abs(plotted[cell] - later)
    # every start position: largest |marker - value| over the column's stretch
    worst = np.abs(np.lib.stride_tricks.sliding_window_view(stream[c], n)[:SCAN + 1] - plotted[cell]).max(1)
    order = np.argsort(worst)
    ok &= bool((d_later < TOL).all() and order[0] == START[c])
    edge = np.isin(ROWS, EDGE) & (c == "B")
    other = ~cell & ~edge
    n_on, n_all = n_on + int((d_later < TOL).sum()), n_all + n
    series[c] = (freq[cell], plotted[cell], later)
    table.append({
        "trace": c, "reproduced_cells": n,
        "within_tol_of_source_data": int((d_file[cell] < TOL).sum()),
        "max_abs_diff_source_data": f"{d_file[cell].max():.1f}",
        "within_tol_of_later_draws": int((d_later < TOL).sum()),
        "max_abs_diff_later_draws": f"{d_later.max():.1f}",
        "later_draws": f"{START[c]}-{START[c] + n - 1 + 2 * (c == 'B')}",
        "best_start": int(order[0]),
        "next_best_start": int(order[1]), "next_best_max_abs_diff": f"{worst[order[1]]:.0f}",
        "other_cells": int(other.sum()), "other_within_tol_of_source_data": int((d_file[other] < TOL).sum()),
        "other_max_abs_diff_source_data": f"{d_file[other].max():.1f}"})
    t = table[-1]
    print(f"column {c}, {n} reproduced cells: {t['within_tol_of_source_data']} markers within {TOL} AU of the "
          f"Source Data (max difference {t['max_abs_diff_source_data']} AU); {t['within_tol_of_later_draws']} within "
          f"{TOL} AU of draws {t['later_draws']} (max {t['max_abs_diff_later_draws']} AU)")
    print(f"   start positions 0-{SCAN}: best {t['best_start']}; next best {t['next_best_start']}, "
          f"max difference {t['next_best_max_abs_diff']} AU")
    print(f"   other cells: {t['other_within_tol_of_source_data']} of {t['other_cells']} markers within {TOL} AU of the "
          f"Source Data (max {t['other_max_abs_diff_source_data']} AU)")
    if c == "B":
        # mean of the plotted stretch's raw draws and the raw values that checks.py item 3 infers
        raw = {37: -97.5, 38: 120.0, 104: 289.0, 105: 268.5}
        raw.update({39 + k: v for k, v in enumerate(1 + 59 * u[START["B"]:START["B"] + 65])})
        for r in EDGE:
            i = r - 5
            print(f"   edge row {r}: marker {plotted[i]:.1f}, Source Data {file_v[i]:.1f} (difference {plotted[i] - file_v[i]:+.1f}), "
                  f"later draws with the inferred raw values {np.mean([raw[r - 2], raw[r - 1], raw[r]]):.1f}")
print(f"{n_on} of {n_all} baseline markers within {TOL} AU of the later draws")

with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(table[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(table)
if not ok:
    sys.exit("the markers do not match the later draws as stated; no figure written")

# ---- overlay: the faded panel, and the boxed stretch on its own y axis ----
pm = page.get_pixmap(matrix=fitz.Matrix(Z, Z), clip=CLIP)
im = np.frombuffer(pm.samples, np.uint8).reshape(pm.h, pm.w, pm.n)[..., :3].astype(float)
fig = plt.figure(figsize=(9.6, 14.2), dpi=125)
gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1], left=.13, right=.97, top=.9, bottom=.1, hspace=.12)
a1, a2 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
a1.imshow((255 - (255 - im) * .4).astype(np.uint8), extent=(CLIP.x0, CLIP.x1, CLIP.y1, CLIP.y0),
          interpolation="lanczos")
# cover the two connector lines that run from the Brillouin image on the left to this plot
for g in everything:
    if (g.get("fill") == (0.0, 0.0, 0.0) and g["rect"].width > 20 and g["rect"].height > 30
            and g["rect"].intersects(CLIP)):
        p, q = g["items"][0][1], g["items"][0][2]
        a1.plot([p.x, q.x], [p.y, q.y], c="white", lw=5)
fr = np.concatenate([series[c][0] for c in "BCD"])
lo, hi = fr.min() - .25, fr.max() + .25
x0, x1 = (lo - bx_) / ax_, (hi - bx_) / ax_
y0, y1 = (1100 - by_) / ay_, (-60 - by_) / ay_
a1.plot([x0, x0, x1, x1, x0], [y1, y0, y0, y1, y1], c="#e00000", lw=1.3)
a1.set(xlim=(CLIP.x0, CLIP.x1), ylim=(CLIP.y1, CLIP.y0))
a1.axis("off")
a1.set_title(f"Published Fig. 1B (faded); red box: the {n_all} baseline markers, replotted below", fontsize=15, pad=8)
for c, shape in zip("BCD", "os^"):
    fq, plotted, later = series[c]
    a2.scatter(fq, plotted, s=70, marker=shape, facecolors="none", edgecolors="#8c8c8c", linewidths=1.1, zorder=2)
    a2.scatter(fq, later, s=60, marker="+", c="#e00000", linewidths=1.5, zorder=3)
a2.set(ylim=(0, 1100), xlim=(lo, hi))
a2.set_xlabel("Frequency [GHz]", fontsize=17)
a2.set_ylabel("Intensity [arb. units]", fontsize=17)
a2.tick_params(labelsize=15)
a2.spines[["top", "right"]].set_visible(False)
a2.set_title("Boxed stretch, own y axis; the Source Data file has other values here", fontsize=15, pad=8)


def key(colour, marker, text, lw):
    return Line2D([], [], ls="", marker=marker, mfc="none", mec=colour, ms=11, mew=lw, label=text)


fig.legend(handles=[key("#8c8c8c", "o", "published markers (circle, square, triangle = the three traces)", 1.2),
                    key("#e00000", "+", "MATLAB rand, rng('default'), same recipe, draws 2878-3038", 1.5)],
           loc="lower center", ncols=1, fontsize=14, frameon=False, handletextpad=.3)
fig.suptitle(f"Fig. 1B: {n_on} of {n_all} baseline markers match\nMATLAB rand output (rng('default'))",
             fontsize=22, y=.98)
(HERE / "overlays").mkdir(exist_ok=True)
fig.savefig(HERE / "overlays" / "figure_1B_overlay.png")
