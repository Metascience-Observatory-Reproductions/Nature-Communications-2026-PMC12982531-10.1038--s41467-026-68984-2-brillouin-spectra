"""Look for more of the same stream anywhere in the source-data workbook (all 12 sheets).

For every numeric column of >= 20 contiguous cells, every window of 20 cells (step 5) is correlated with
the first 1200 positions of RandomState(5489): uniform draws u, standard normals z, and the trailing
3-point mean of u (the transform column B turned out to use). Windows with |r| > 0.98 are listed.
Needs sources/41467_2026_68984_MOESM6_ESM.xlsx (the Source Data file, MOESM6) and openpyxl.
Writes nothing; its output is saved in screen/other_sheets_scan.txt.
"""
from pathlib import Path

import numpy as np
import openpyxl

HERE = Path(__file__).resolve().parent
wb = openpyxl.load_workbook(HERE / "sources" / "41467_2026_68984_MOESM6_ESM.xlsx", data_only=True)
N, W, THRESH = 1200, 20, 0.98
u = np.random.RandomState(5489).random_sample(N + 30)
z = np.random.RandomState(5489).standard_normal(N + 30)
streams = {"u": u, "z": z, "m3": np.convolve(u, np.ones(3) / 3, "valid")}   # m3[j] = mean(u[j..j+2])


def windows(a):
    m = a[np.arange(N)[:, None] + np.arange(W)[None, :]]
    m = m - m.mean(1, keepdims=True)
    return m / np.linalg.norm(m, axis=1, keepdims=True)


TW = {k: windows(v) for k, v in streams.items()}
hits, n_win = [], 0
for ws in wb:
    for col in ws.iter_cols():
        vals = [(c.row, c.value) for c in col if isinstance(c.value, (int, float)) and not isinstance(c.value, bool)]
        if len(vals) < W:
            continue
        runs, cur = [], [vals[0]]
        for a in vals[1:]:
            if a[0] == cur[-1][0] + 1:
                cur.append(a)
            else:
                runs.append(cur)
                cur = [a]
        runs.append(cur)
        for run in runs:
            v = np.array([a[1] for a in run], float)
            for s in range(0, len(v) - W + 1, 5):
                w = v[s:s + W] - v[s:s + W].mean()
                if not w.any():
                    continue
                w /= np.linalg.norm(w)
                n_win += 1
                for k, M in TW.items():
                    r = M @ w
                    j = int(np.argmax(np.abs(r)))
                    if abs(r[j]) > THRESH:
                        hits.append((ws.title, col[0].column_letter, run[s][0], k, j, round(float(r[j]), 4)))
print(f"{len(wb.sheetnames)} sheets, {n_win} windows of {W} cells tested against u, z and the trailing 3-mean of u")
print("windows with |r| > %.2f (sheet, column, first sheet row, stream, stream offset, r; for m3 the offset is that of the first u in the first 3-mean):" % THRESH)
for h in hits:
    print("  ", h)
print(f"{len(hits)} windows; sheets other than Figure1: {sorted({h[0] for h in hits} - {'Figure1'}) or 'none'}")
