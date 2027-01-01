# Reproducing data in "Stabilized real-time Brillouin microscopy reveals fractal organization of protein condensates in living cells" with a random number generator

**Summary**

- In the Source Data file's `Figure1` sheet (block "Figure 1B"), three columns headed `Intensity [AU]` contain stretches of values that equal the output of one seeded generator: NumPy `RandomState(5489)`, the MATLAB default stream. **159 cells** are reproduced exactly by `replay.py` (column B rows 41-103, column C rows 50-96, column D rows 56-104).
- The recipe is one program that draws in order, with no gaps: 65 draws, then 47, then 49 (stream positions 0-160). Column C is `70 + 230*u`, column D is `310 + 730*u`, and column B is a trailing 3-point mean of `1 + 59*u`.
- The paper presents Figure 1B as Brillouin spectra of a cell: "Brillouin spectra (right) show the presence of drifts that irremediably alter the data (red stripes in the image, i.e., yellow and orange Brillouin spectra on the right) and cause Rayleigh spillover, saturating camera signal." It does not say any of the values were simulated.
- The matched cells are the flat baseline between the spectral peaks (10.9-20.4 GHz in total). In the same columns, every cell outside these stretches lies on a coarse grid (multiples of 1/2, or 1/6 for column B). Not one cell inside a stretch does.
- The published panel 1B does not plot these 159 values. Its markers there differ from the Source Data by up to 612 AU and instead match **the same recipe on later draws of the same stream** (positions 2878-3038), all 159 within 4.5 AU. Away from the baseline the markers agree with the file (see [the comparison](#figure-1b-compared-with-the-source-data)).

## Paper

Claudia Testi, Emanuele Pontecorvo, Chiara Bartoli, Chiara Marzaro, Fabrizio Gala, Li Zhang, Giulia Zanini, Noemi D'Abbondanza, Maria Giovanna Garone, Valeria de Turris, Andrea Giuliani, Gaia Di Timoteo, Irene Bozzoni, Alessandro Rosa, Giancarlo Ruocco. "Stabilized real-time Brillouin microscopy reveals fractal organization of protein condensates in living cells". *Nature Communications* 17, 2387 (2026).
DOI: [10.1038/s41467-026-68984-2](https://doi.org/10.1038/s41467-026-68984-2) · Europe PMC: [PMC12982531](https://europepmc.org/article/PMC/PMC12982531)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

The values are in the Source Data file (`41467_2026_68984_MOESM6_ESM.xlsx`), sheet `Figure1`, block "Figure 1B": a frequency column (A) and three `Intensity [AU]` columns (B, C, D), sheet rows 5-140. They are the three traces of panel 1B (blue circles, orange squares, yellow triangles), each a spectrum over about 5-24 GHz, except that the panel shows other values in the matched baseline stretches (see [the comparison](#figure-1b-compared-with-the-source-data)). (The sheet's other block, "Figure 1C", columns J-L, is not matched.) The paper says:

- Figure 1 legend, panel B: "SK-N-BE cell imaged with fluorescence (HOECHST-stained nucleus in blue, GFP tagged TDP-43 protein in green), brightfield and Brillouin microscopy. Brillouin spectra (right) show the presence of drifts that irremediably alter the data (red stripes in the image, i.e., yellow and orange Brillouin spectra on the right) and cause Rayleigh spillover, saturating camera signal." The legend continues: "These experiments were repeated several times with consistent results." and ends "Source data are provided as Source Data file."
- Introduction: "Brillouin imaging was affected by pronounced spectral drifts, which either distorted the spectra (orange trace, right panel) or caused Rayleigh line spillover (yellow trace), leading to signal saturation and rendering the dataset unusable."
- Data availability: "All the data generated in this study are provided in the Source Data file".
- Code availability: "Custom MATLAB codes used for this study are publicly available in the ZENODO database".

The paper's Methods, captions and data statements do not mention simulated, random or illustrative values for Figure 1B. (Of Figure 3A the paper says "simulating the behavior of a standard Brillouin microscope"; that describes running the instrument without its control loop and concerns Figure 3, not Figure 1B.)

## Finding

One equivalent recipe (MATLAB; the authors say they used MATLAB R2024b for acquisition and analysis, but I have not seen their code for this figure):

```matlab
rng('default')                    % Mersenne Twister, seed 5489
x = 1 + 59*rand(65,1);            % raw baseline for sheet rows 39-103
c = 70 + 230*rand(47,1);          % column C, sheet rows 50-96
d = 310 + 730*rand(49,1);         % column D, sheet rows 56-104
b = movmean(x, [2 0]);            % trailing 3-point mean; b(3:65) is column B, sheet rows 41-103
```

- **Ranges.** Column C values lie in [70, 300), column D in [310, 1040); the raw column-B values in [1, 60).
- **Stream positions.** One seed, consecutive draws: positions 0-64 (column B), 65-111 (column C), 112-160 (column D). No stream position is skipped before or between the stretches.
- **Derived column.** Column B is not a plain draw: each cell equals the mean of three consecutive raw values (the cell and the two above it), computed from the **unrounded** draws. A regression of column B on the stream found this form with residuals below 1e-12.
- **Edge cells of column B.** Rows 39, 40, 104 and 105 also lie off the 1/6 grid. They fit the recipe only given raw values inferred from the published numbers (all multiples of 0.5, `checks.py` item 3), so they are **not counted** in the 159.

Run `python replay.py`. It prints:

```
column B (sheet rows 41-103): 63 of 63 cells reproduced
column C (sheet rows 50-96): 47 of 47 cells reproduced
column D (sheet rows 56-104): 49 of 49 cells reproduced

159 of 159 cells reproduced.
```

`octave --no-gui --quiet replay.m` prints the same counts, ending `159 of 159 cells reproduced in MATLAB/Octave.` The largest absolute difference is 3.6e-12 (the sheet stores 15 significant digits).

## Published vs generated values

Source Data, sheet `Figure1`, Figure 1B block, rounded to 3 decimals. "–" means no generated value for that cell (it was not matched). Rows 41-103 of B, 50-96 of C and 56-104 of D are the counted cells; the others are shown for context. All 67 rows of 39-105 are in `compare.csv`, with unrounded values.

<table>
<tr><th rowspan="2">sheet row</th><th rowspan="2">Frequency [GHz]</th><th colspan="2">Intensity [AU] (col B)</th><th colspan="2">Intensity [AU] (col C)</th><th colspan="2">Intensity [AU] (col D)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>39</td><td>10.923</td><td>23.856</td><td>–</td><td>309.000</td><td>–</td><td>1766.000</td><td>–</td></tr>
<tr><td>40</td><td>11.084</td><td>74.503</td><td>–</td><td>144.000</td><td>–</td><td>1759.500</td><td>–</td></tr>
<tr><td>41</td><td>11.245</td><td>37.334</td><td>37.334</td><td>-7.500</td><td>–</td><td>1914.000</td><td>–</td></tr>
<tr><td>42</td><td>11.404</td><td>39.274</td><td>39.274</td><td>18.500</td><td>–</td><td>1668.000</td><td>–</td></tr>
<tr><td>50</td><td>12.664</td><td>42.164</td><td>42.164</td><td>290.637</td><td>290.637</td><td>1405.500</td><td>–</td></tr>
<tr><td>51</td><td>12.819</td><td>42.012</td><td>42.012</td><td>195.860</td><td>195.860</td><td>1110.000</td><td>–</td></tr>
<tr><td>56</td><td>13.586</td><td>30.095</td><td>30.095</td><td>128.485</td><td>128.485</td><td>477.153</td><td>477.153</td></tr>
<tr><td>57</td><td>13.738</td><td>42.884</td><td>42.884</td><td>257.286</td><td>257.286</td><td>976.736</td><td>976.736</td></tr>
<tr><td>95</td><td>19.097</td><td>32.016</td><td>32.016</td><td>173.625</td><td>173.625</td><td>346.248</td><td>346.248</td></tr>
<tr><td>96</td><td>19.227</td><td>36.370</td><td>36.370</td><td>89.279</td><td>89.279</td><td>968.983</td><td>968.983</td></tr>
<tr><td>97</td><td>19.357</td><td>38.079</td><td>38.079</td><td>224.500</td><td>–</td><td>999.695</td><td>999.695</td></tr>
<tr><td>103</td><td>20.125</td><td>42.220</td><td>42.220</td><td>-180.500</td><td>–</td><td>391.178</td><td>391.178</td></tr>
<tr><td>104</td><td>20.251</td><td>128.270</td><td>–</td><td>303.500</td><td>–</td><td>879.584</td><td>879.584</td></tr>
<tr><td>105</td><td>20.376</td><td>203.688</td><td>–</td><td>-148.000</td><td>–</td><td>423.000</td><td>–</td></tr>
</table>

## Figure 1B compared with the Source Data

Panel 1B is a vector figure with 135 markers per trace, one for each of sheet rows 5-139. `make_overlays.py` reads their heights from the PDF, calibrated on the axis ticks only, and compares them with the sheet and with the generator. The tolerance is 4.5 AU, about 0.016 pt on the page. The numbers are in `figure_comparison.csv`.

| trace | matched cells | markers within 4.5 AU of the Source Data (largest difference) | markers within 4.5 AU of the later draws (largest difference) | stream positions in the figure | next-best start position: largest difference |
|---|---|---|---|---|---|
| column B, circles | 63 | 13 (24.6 AU) | 63 (3.4 AU) | 2878-2942 | 18 AU |
| column C, squares | 47 | 1 (208.7 AU) | 47 (4.1 AU) | 2943-2989 | 135 AU |
| column D, triangles | 49 | 0 (612.1 AU) | 49 (4.3 AU) | 2990-3038 | 455 AU |

- **Baseline.** The plotted values follow the recipe under "Finding" with the same ranges, stretch lengths and order, on consecutive draws that start at position 2878 instead of 0. The last column of the table gives the best fit among all other start positions from 0 to 19,000. Column B has a narrow range (1-60 before averaging), so a few of its markers lie near the file's values by chance.
- **Rest of the spectra.** All 242 markers outside the matched stretches and the column B edge cells agree with the Source Data within 4.5 AU.
- **Edge cells of column B.** The markers at rows 39, 40 and 104 differ from the file by 16, 33 and 13 AU (row 105: 1 AU). With the later draws and the raw values inferred in `checks.py` item 3, the recipe gives all four within 2 AU.

These are plotted points read from the PDF, so they are not part of the 159 reproduced cells, which are values in the file.

## Figure overlays

Grey outlines: the published markers. Red `+`: the generator's values at stream positions 2878-3038.

![Fig. 1B: 159 of 159 baseline markers match later draws of the same stream](overlays/figure_1B_overlay.png)

Fig. 1B of Testi et al. 2026 (CC BY 4.0), faded, with a red box added; below it, the boxed stretch replotted with the generated values.

## Supporting observations (`python checks.py`)

1. **Rounding grid.** Outside the matched stretches, all 69 cells of column B (outside rows 39-105) lie on multiples of 1/6, and all 89 of column C and all 87 of column D (outside the stretches) lie on multiples of 1/2. Inside, 0 of 67, 0 of 47 and 0 of 49 do.
2. **Geometry.** The stretches cover 10.92-20.38 GHz (B), 12.66-19.23 GHz (C) and 13.59-20.25 GHz (D). All three overlap on rows 56-96, between the peaks near 7-9 GHz and 22-23 GHz.
3. **Column B edge cells.** Inferred raw values 289, 268.5, 120, -97.5 and 147 (rows 104, 105, 38, 37, 36) are all multiples of 0.5.
4. **Negative values.** Outside the stretches column C has 15 negative cells (minimum -345) and column D has 6 (minimum -267.5). Inside the stretches there are none (minimum 72.7 and 313.4).
5. **Peaks.** Column B peaks at 7.42 and 22.42 GHz; column C near 8.78 and 23.00; column D near 9.62 and 23.78 GHz, with its first three cells at 20000. This matches the three traces drawn in panel 1B.
6. **Other sheets.** `scan_other_sheets.py` correlated 4,515 windows of 20 cells from all 12 sheets with the generator's uniform stream, its normal stream and the trailing 3-mean of the uniform stream (stream positions 0-1199, seed 5489). Only the windows in Figure1 columns B, C and D matched (|r| above 0.98); output in `screen/other_sheets_scan.txt`. The screen that found this paper tested 1,352 sequences from this workbook and listed only the stretches of columns C and D.

## Not explained

- **Column B rows 39, 40, 104, 105** agree with the recipe only given raw values that are not in the file (see above).
- **Everything outside the stretches** (the Figure1 rows 5-38 and 106-140 of B, C and D, columns J-L, and all other sheets) was not matched by the screen, and the windows of seed 5489 tested in `screen/other_sheets_scan.txt` did not match either. In Figure1 these cells sit on the coarse grids of `checks.py` item 1.
- **Why only these cells.** The matched cells are the baseline between the peaks, not the peaks. The stretches start at different rows in the three columns (39, 50, 56), and the draw counts (65, 47, 49) are the stretch lengths. The files do not say why those cells hold generated numbers: a placeholder, a stand-in for a flat stretch of noise, or something else.
- **Why the figure and the file differ.** Both hold output of the same recipe and stream, from different positions. The files do not say why, or what the draws between positions 160 and 2878 were used for.
- **Column B's smoothing.** The other two columns are not smoothed. Why column B is a 3-point mean is not known.
- **Other statistics.** Figure 1B has no reported summary statistics, so there was nothing to recompute.

## Open checks

- Compare with the Figshare deposit (10.6084/m9.figshare.30316738) and the Zenodo code (10.5281/zenodo.18187110) cited by the paper. I did not download them (outside the permitted open-access sources for this task).
- Look for an earlier version (bioRxiv or similar) of the same figure; none was checked.
- Ask whether the baseline cells were deliberately replaced, and why.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match. It does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41467_2026_68984_MOESM6_ESM.xlsx [Figure1], column 'Intensity [AU]' | `np.random.seed(5489)`, then `310 + 730 * np.random.random_sample(161)` | `rng('default')`, then `310 + 730 * rand(161, 1)` | 112–160 | 49 of 49 |
| F1B2 | 41467_2026_68984_MOESM6_ESM.xlsx [Figure1], column 'Intensity [AU]' | `np.random.seed(5489)`, then `70 + 230 * np.random.random_sample(112)` | `rng('default')`, then `70 + 230 * rand(112, 1)` | 65–111 | 47 of 47 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PMC12982531-brillouin-spectra.csv` | Source Data sheet `Figure1`, blocks 1B and 1C, transcribed (sheet rows 5-140) |
| `replay.py` | NumPy replay of the three stretches; writes `compare.csv`; exit code 1 on any mismatch |
| `replay.m`, `mt19937_seed5489_state.txt` | the same in MATLAB / GNU Octave |
| `compare.csv` | published, generated, diff for sheet rows 39-105 |
| `checks.py` | checks that need no generator |
| `make_overlays.py`, `overlays/figure_1B_overlay.png` | reads the markers of Fig. 1B from the PDF, compares them with the Source Data and the generator, and draws the overlay |
| `fetch_sources.py` | downloads the published files the figure scripts read into `sources/`; they call it themselves |
| `figure_comparison.csv` | the counts and largest differences per trace, written by `make_overlays.py` |
| `scan_other_sheets.py`, `screen/other_sheets_scan.txt` | search of all 12 sheets for the same stream (needs `sources/` and openpyxl) |
| `requirements.txt` | `numpy` (`pymupdf` and `matplotlib` for `make_overlays.py`, `openpyxl` for the scan only) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py   # first downloads what it reads into sources/ (fetch_sources.py)
octave --no-gui --quiet replay.m
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Acknowledgements). "This research was funded by grants from ERC-2019-Synergy Grant (ASTRA, n. 855923); EIC-2022-PathfinderOpen (ivBM-4PAP, n. 101098989); the National Center for Gene Therapy and Drugs Based on RNA Technology, National Recovery and Resilience Plan (NRRP), Mission 4 “Education and Research”, Component 2 “From Research to Business”, Investment 1.4 “Strengthening research structures for supporting the creation of National Centers, national R&D leaders on some Key Enabling Technologies”, funded by the European Union - Next Generation EU, Project CN00000041, CUP B93D21010860004 and CUP J33C22001130001, to I.B, A.R. and G.R.; POR FESR Lazio 2014-2020 Azione 1.2.1 (SIMBA, n. A0375-2020-36389) to A.R. and C.T.; Sapienza departmental projects 2023 (RD12318A998C70B8) to G.D.T.; Marie Skłodowska-Curie Action (MSCA) under the Horizon Europe Program for doctoral education and postdoctoral training of researchers (FaBriCATion, n. 101103038) to L.Z."
