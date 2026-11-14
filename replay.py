"""Regenerate the three Figure 1B baseline blocks of the source data with NumPy only.

One program, one seed (the MATLAB default, Mersenne Twister 5489), 161 uniform draws in order:

    u = RandomState(5489).random_sample(161)
    col B, sheet rows 41-103 : trailing 3-point mean of x, x = 1 + 59 * u[0:65]   (x for rows 39-103)
    col C, sheet rows 50-96  : 70 + 230 * u[65:112]
    col D, sheet rows 56-104 : 310 + 730 * u[112:161]

Writes compare.csv (published, generated, diff for every cell of sheet rows 39-105) and exits
non-zero unless every claimed cell equals the published value (|diff| < 1e-9; the spreadsheet
stores 15 significant digits).
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 1e-9

rows = list(csv.DictReader(open(HERE / "PMC12982531-brillouin-spectra.csv", encoding="utf-8")))
by_row = {int(r["sheet_row"]): r for r in rows}
COL = {"B": "Figure 1B Intensity [AU] (col B)",
       "C": "Figure 1B Intensity [AU] (col C)",
       "D": "Figure 1B Intensity [AU] (col D)"}

u = np.random.RandomState(5489).random_sample(161)        # np.random.rand; MATLAB rng('default'); rand

gen = {"B": {}, "C": {}, "D": {}}
x = 1 + 59 * u[0:65]                                      # raw baseline for sheet rows 39-103
for k in range(2, 65):                                    # trailing 3-point mean (MATLAB movmean(x,[2 0]))
    gen["B"][39 + k] = float(x[k - 2:k + 1].mean())
for k, v in enumerate(70 + 230 * u[65:112]):
    gen["C"][50 + k] = float(v)
for k, v in enumerate(310 + 730 * u[112:161]):
    gen["D"][56 + k] = float(v)


def diff_text(d):
    return "0" if d == 0 else f"{d:.2e}"


out = []
tally = {c: [0, 0] for c in "BCD"}
for r in range(39, 106):
    rec = {"sheet_row": r, "Figure 1B Frequency [GHz]": by_row[r]["Figure 1B Frequency [GHz]"]}
    for c in "BCD":
        pub = float(by_row[r][COL[c]])
        g = gen[c].get(r)
        rec[f"{c}_published"] = by_row[r][COL[c]]
        rec[f"{c}_generated"] = "" if g is None else repr(g)
        rec[f"{c}_diff"] = "" if g is None else diff_text(pub - g)
        if g is not None:
            tally[c][1] += 1
            tally[c][0] += abs(pub - g) < TOL
    out.append(rec)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

names = {"B": "column B (sheet rows 41-103)", "C": "column C (sheet rows 50-96)", "D": "column D (sheet rows 56-104)"}
for c in "BCD":
    print(f"{names[c]}: {tally[c][0]} of {tally[c][1]} cells reproduced")
ok = sum(v[0] for v in tally.values())
n = sum(v[1] for v in tally.values())
print(f"\n{ok} of {n} cells reproduced.")
sys.exit(0 if ok == n else 1)
