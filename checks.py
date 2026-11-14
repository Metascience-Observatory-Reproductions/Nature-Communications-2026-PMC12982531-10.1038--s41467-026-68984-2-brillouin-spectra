"""Checks on Source Data sheet Figure1 (Figure 1B block) that need no random-number generator,
plus the consistency of the edge cells of column B.

1. Rounding grid: outside the matched blocks every value of columns B, C, D sits on a coarse grid
   (B: 1/6, C and D: 1/2); inside the blocks none does.
2. Block geometry: rows, frequency range, value range, and where the blocks lie in the spectrum.
3. Column B edges (rows 39, 40, 104, 105): implied raw values.
4. Negative values inside and outside the blocks.
5. Peaks of the three traces (compare with the plotted panel 1B).

Run:  python checks.py      (numpy only)
"""

import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "PMC12982531-brillouin-spectra.csv", encoding="utf-8")))
R = np.array([int(r["sheet_row"]) for r in rows])
F = np.array([float(r["Figure 1B Frequency [GHz]"]) for r in rows])
col = {c: np.array([float(r[f"Figure 1B Intensity [AU] (col {c})"]) for r in rows]) for c in "BCD"}
BLOCK = {"B": (39, 105), "C": (50, 96), "D": (56, 104)}       # sheet rows of the non-grid cells
GRID = {"B": 6, "C": 2, "D": 2}
inside = {c: (R >= a) & (R <= b) for c, (a, b) in BLOCK.items()}
on_grid = {c: np.abs(col[c] * GRID[c] - np.round(col[c] * GRID[c])) < 1e-6 for c in "BCD"}

print("1. Rounding grid (B: multiples of 1/6, C and D: multiples of 1/2)")
for c in "BCD":
    a, b = BLOCK[c]
    print(f"   col {c}: outside rows {a}-{b}: {int(on_grid[c][~inside[c]].sum())} of {int((~inside[c]).sum())} cells on the grid;"
          f" inside: {int(on_grid[c][inside[c]].sum())} of {int(inside[c].sum())}")

print("\n2. Block geometry (sheet rows, frequency, value range)")
for c in "BCD":
    a, b = BLOCK[c]
    m = inside[c]
    print(f"   col {c}: rows {a}-{b} ({m.sum()} cells), {F[m].min():.2f}-{F[m].max():.2f} GHz, "
          f"values {col[c][m].min():.2f} to {col[c][m].max():.2f}, mean {col[c][m].mean():.1f}")
both = inside["B"] & inside["C"] & inside["D"]
print(f"   all three blocks overlap on rows {R[both].min()}-{R[both].max()} ({F[both].min():.2f}-{F[both].max():.2f} GHz), between the traces' peaks")

print("\n3. Column B edge cells. B(i) = mean(raw(i-2), raw(i-1), raw(i)); raw = 1 + 59*u inside the block.")
u = np.random.RandomState(5489).random_sample(65)
x = 1 + 59 * u                                    # raw, sheet rows 39-103 (index = row - 39)
B = dict(zip(R, col["B"]))
r104 = 3 * B[104] - x[63] - x[64]                 # raw(104)
r105 = 3 * B[105] - x[64] - r104                  # raw(105)
r38 = 3 * B[40] - x[0] - x[1]                     # raw(38)
r37_38 = 3 * B[39] - x[0]                         # raw(37) + raw(38)
r37 = r37_38 - r38
r36 = 3 * B[38] - r37 - r38
print(f"   implied raw(104) = {r104:.9f}, raw(105) = {r105:.9f}, raw(38) = {r38:.9f}, raw(37) = {r37:.9f}, raw(36) = {r36:.9f}")
print("   all five are multiples of 0.5 (the grid of the unedited raw counts): "
      f"{all(abs(v * 2 - round(v * 2)) < 1e-9 for v in (r104, r105, r38, r37, r36))}")
print("   Rows 39, 40, 104, 105 therefore agree with the recipe, but they depend on raw values that are not")
print("   in the file, so replay.py does not count them (it counts rows 41-103 of column B).")

print("\n4. Negative values, inside the blocks vs the rest of the column")
for c in "CD":
    m = inside[c]
    print(f"   col {c}: {int((col[c][~m] < 0).sum())} negative cells outside the block (min {col[c][~m].min():.1f}); "
          f"{int((col[c][m] < 0).sum())} inside (min {col[c][m].min():.1f})")
negB = col["B"] < 0
print(f"   col B: {int(negB[inside['B']].sum())} negative cells inside the block; outside: {int(negB.sum())} (sheet rows {[int(i) for i in R[negB]]})")
print("\n5. Peaks of the three traces (sheet row, GHz, intensity) for comparison with the plotted panel 1B")
for c in "BCD":
    v = col[c]
    pk = [i for i in range(1, len(v) - 1) if v[i] > v[i - 1] and v[i] > v[i + 1] and v[i] > 3000]
    print(f"   col {c}: " + "; ".join(f"row {R[i]} {F[i]:.2f} GHz {v[i]:.0f}" for i in pk) + f"; max {v.max():.0f} at row {R[int(v.argmax())]}")
print(f"   col D cells equal to 20000: rows {[int(i) for i in R[col["D"] == 20000]]} (a flat top)")
