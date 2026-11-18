# Reproducing data in "Development and validation of interpretable multimodal clinical-radiomics models for predicting epileptogenic foci and surgical outcomes in tuberous sclerosis complex: A multicenter study" with a random number generator

**Summary**

- All 1,995 cells of three columns of the paper's S1 Data spreadsheet (SUVmean, Volume and TLG, 665 foci each) are reproduced exactly, at their printed precision, by NumPy's legacy `RandomState(42).normal(a, b, n)` (30 groups of draws; non-positive draws are redrawn).
- The paper presents S1 Data as the "Dataset underlying the findings" and Table 1 as the clinical characteristics of the foci. It does not say the values were simulated.
- The mean of every one of the 30 groups equals the corresponding Table 1 value to within 8e-10, although the generator's location parameter `a` differs from that mean by up to 1.1.
- The three columns are model inputs ("volume, SUVmean, and TLG, which demonstrated notable differences across both cohorts, were selected for the development of the ML models"). The other 44 columns (radiomics features, TAG) are not reproduced.
- The `a`, `b` of each group are fitted to the published values. The evidence is the draw order and redraw rule, which fix every other cell once `a` and `b` are known.

## Paper

Yang Li, Xingye Liu, Jie Li, Mingxun Xie, Shujing Li, Kaixuan Huang, Jiaxi Zhao, Xin Chen, Zeng He, Jing He, Limeng Sun, Renrong Jiang, Chun Cui, Li Wang, Zhonghong Liu, Song Zhang, Haifeng Shu, Shengqing Lv, Chunqing Zhang, Dong Zhang, Di Wang, Hui Yang, Qiang Guo, Hongping Tan, Xiaolin Yang, Shiyong Liu, Zhongke Wang. "Development and validation of interpretable multimodal clinical-radiomics models for predicting epileptogenic foci and surgical outcomes in tuberous sclerosis complex: A multicenter study." *PLOS Digital Health* 5(2): e0001259 (2026). DOI: [10.1371/journal.pdig.0001259](https://doi.org/10.1371/journal.pdig.0001259). [Europe PMC](https://europepmc.org/article/PMC/PMC12944716).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

S1 Data (`pdig.0001259.s004.csv`) has 665 rows (one per cortical focus) and 48 columns: 45 imaging features, SUVmean, Volume, TLG, and `TAG` ("0: non-epileptogenic tubers; 1: epi tubers"). Header names carry the Excel ranges, e.g. "Cohort1: Z2-348; Cohort2: Z349-411; Cohort3: Z412-629; Cohort4: Z630-666". The file is copied unchanged into `PLOS-...-foci.csv`, with two columns added in front (`sheet_row`, `cohort`).

What the paper says:

- Supporting information: "S1 Data Dataset. Dataset underlying the findings. (CSV)". Data Availability: "All data are in the manuscript and Supporting Information files."
- Table 1 (caption: "Clinical characteristics of Epi and Non-Epi foci in four cohorts.") lists Volume, SUVmean and TLG for 93 + 254, 10 + 53, 51 + 167 and 7 + 30 foci.
- Methods (Study cohort): "All patients who underwent resection surgery were enrolled after they had presented to the three epilepsy centers before October 2023".
- Statistical analysis: "Statistical analysis was performed by using Python (version 3.12)." and "Quantitative data are presented as the mean values."
- Results: "volume, SUVmean, and TLG, which demonstrated notable differences across both cohorts, were selected for the development of the ML models."
- The statements about randomness concern the 70/30 split of cohort 1 and the random choice of 300 foci for a reading task. No sentence refers to simulated, synthetic or generated values.

## Finding

```python
import numpy as np
for block in blocks:                       # 5 blocks of foci, each seeded afresh
    rs = np.random.RandomState(42)
    for column in ("SUVmean", "Volume", "TLG"):
        for tag in (1, 0):                 # epi foci first, then non-epi foci
            x = rs.normal(a, b, n)         # a, b: one pair per (block, column, tag)
            while (x <= 0).any():          # non-positive draws are redrawn
                x[x <= 0] = rs.normal(a, b, (x <= 0).sum())
```

- **Blocks.** Sheet rows 2-244 (cohort 1, 175 + 68 foci), 245-348 (cohort 1, 79 + 25), 349-411 (cohort 2, 53 + 10), 412-629 (cohort 3, 167 + 51) and 630-666 (cohort 4, 30 + 7). In the sheet the non-epi foci (TAG 0) of a block come before its epi foci (TAG 1); in the stream they come after.
- **Streams.** In a block, SUVmean takes the first draws of the seed-42 stream, Volume continues where SUVmean (with its redraws) stopped, and TLG continues after Volume. For example block 1: SUVmean starts at position 0, Volume at 298, TLG at 563 (`fit_parameters.py` prints all 30 starts).
- **Distribution.** Normal, all values positive. Redrawn values: 124 for SUVmean, 43 for Volume, none for TLG.
- **Parameters.** The 30 pairs `a`, `b` are not in the paper. `fit_parameters.py` fits them to the published values and keeps the roundest pair that still reproduces every cell of the group. Six groups hold only 7 or 10 cells (51 cells in all), so their pairs are weakly determined; their stream positions follow from the groups before them.
- **Derived columns.** None found. The three columns are independent draws.
- The paper does not say the values were simulated.

Run: `python replay.py` prints

```
SUVmean: 665 of 665 cells reproduced
Volume: 665 of 665 cells reproduced
TLG: 665 of 665 cells reproduced
1995 of 1995 cells reproduced (SUVmean, Volume, TLG; 665 rows each)
```

A cell counts as reproduced when the generated value, rounded to the printed form, equals the printed text. The printed form has at most 11 characters (Excel "General" display: 9 decimals below 10, 8 decimals from 10).

## Published vs generated values

First two and last row of each block, from `compare.csv` (generated values rounded as printed; `compare.csv` has the exact values and the differences):

<table>
<tr><th rowspan="2">sheet row</th><th rowspan="2">cohort</th><th rowspan="2">TAG</th><th colspan="2">SUVmean</th><th colspan="2">Volume</th><th colspan="2">TLG</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>2</td><td>1</td><td>0</td><td>1.325883152</td><td>1.325883152</td><td>2.851044799</td><td>2.851044799</td><td>15.27506455</td><td>15.27506455</td></tr>
<tr><td>3</td><td>1</td><td>0</td><td>4.797954861</td><td>4.797954861</td><td>2.443277298</td><td>2.443277298</td><td>12.16396544</td><td>12.16396544</td></tr>
<tr><td>244</td><td>1</td><td>1</td><td>5.322532783</td><td>5.322532783</td><td>2.650575093</td><td>2.650575093</td><td>8.021753796</td><td>8.021753796</td></tr>
<tr><td>245</td><td>1</td><td>0</td><td>3.175889871</td><td>3.175889871</td><td>2.97982649</td><td>2.97982649</td><td>13.70299395</td><td>13.70299395</td></tr>
<tr><td>246</td><td>1</td><td>0</td><td>3.13068865</td><td>3.13068865</td><td>1.069481492</td><td>1.069481492</td><td>10.60682202</td><td>10.60682202</td></tr>
<tr><td>348</td><td>1</td><td>1</td><td>0.458237306</td><td>0.458237306</td><td>4.815515062</td><td>4.815515062</td><td>11.82866313</td><td>11.82866313</td></tr>
<tr><td>349</td><td>2</td><td>0</td><td>3.87640071</td><td>3.87640071</td><td>2.26527851</td><td>2.26527851</td><td>14.05172019</td><td>14.05172019</td></tr>
<tr><td>350</td><td>2</td><td>0</td><td>3.870224673</td><td>3.870224673</td><td>3.907005045</td><td>3.907005045</td><td>11.4008662</td><td>11.4008662</td></tr>
<tr><td>411</td><td>2</td><td>1</td><td>3.110166144</td><td>3.110166144</td><td>5.012422479</td><td>5.012422479</td><td>11.88334576</td><td>11.88334576</td></tr>
<tr><td>412</td><td>3</td><td>0</td><td>6.623475335</td><td>6.623475335</td><td>2.198141415</td><td>2.198141415</td><td>13.57823748</td><td>13.57823748</td></tr>
<tr><td>413</td><td>3</td><td>0</td><td>4.602007028</td><td>4.602007028</td><td>2.170149172</td><td>2.170149172</td><td>11.27811304</td><td>11.27811304</td></tr>
<tr><td>629</td><td>3</td><td>1</td><td>3.38177966</td><td>3.38177966</td><td>2.872602566</td><td>2.872602566</td><td>11.34593209</td><td>11.34593209</td></tr>
<tr><td>630</td><td>4</td><td>0</td><td>7.19632784</td><td>7.19632784</td><td>2.141980995</td><td>2.141980995</td><td>13.24935667</td><td>13.24935667</td></tr>
<tr><td>631</td><td>4</td><td>0</td><td>2.565855719</td><td>2.565855719</td><td>1.733466689</td><td>1.733466689</td><td>16.88449123</td><td>16.88449123</td></tr>
<tr><td>666</td><td>4</td><td>1</td><td>5.062404636</td><td>5.062404636</td><td>5.094146173</td><td>5.094146173</td><td>13.53548963</td><td>13.53548963</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Group sizes.** The (TAG 1, TAG 0) counts per cohort, 93/254, 10/53, 51/167 and 7/30, equal the n in Table 1.
2. **Means equal Table 1.** The mean of each cohort x TAG x column group, rounded to 2 decimals, equals the Table 1 value in 24 of 24 cases. The largest absolute difference is 7.5e-10, which is the size of the rounding of the cells. This also holds for each of the 30 block-level groups, so both blocks of cohort 1 have the same mean as Table 1's cohort 1.
3. **The match is not through `a`.** The generator's location `a` differs from the realised mean (for example block 1 SUVmean TAG 1: `a` = 2.147, mean 3.020), because redrawing raises the mean. A procedure that adjusts `a` until the realised mean hits a target would give this pattern. Table 1 prints no SDs, so the scale `b` cannot be compared with the paper.
4. **Table 1 p-values.** Recomputing from the published values (Levene, then Student or Welch, as in Methods), nine of 12 comparisons are below their printed thresholds. In cohort 4 none is: SUVmean p = 0.18 (printed "P < 0.01"), Volume p = 0.36 (printed "P < 0.01"), TLG p = 0.25 (printed "P < 0.05"). Cohort 4 has 7 epi and 30 non-epi foci.
5. **Redraws.** 167 cells are redraws (SUVmean 124, Volume 43). At most 16 of the 51 cells of one group (block 4 SUVmean TAG 1).
6. **Precision.** All 1,995 texts have at most 11 characters (SUVmean: 596 of 665 have exactly 11; Volume 610; TLG 599). This is the form of Excel's General display; shorter texts are consistent with trailing zeros dropped (the replay reproduces them).
7. **Other columns.** No other column matches the stream: the largest correlation between the first 175 rows of any of the other 44 columns and any 175-draw window of the first 40,000 seed-42 normal draws is 0.39. `rngdetect screen` (CPU, ordered, sorted and trend matchers, every generator and seed of the main index) on those 45 columns, in five files of nine columns, found no hit in any of 3,370 sequences (`screen/`; the TAG column is included). The GPU `--deep` matchers were not run.

## Not explained

- How the 30 pairs `a`, `b` were chosen, and why every group mean equals Table 1's value to 1e-9.
- Why cohort 1 (347 foci, the "Retrospective cohort of Center 1", 57 patients in S1 Table) is made of two blocks (243 and 104 foci), each with its own parameters.
- The 44 other columns (radiomics features and TAG) are not reproduced by any generator we tried. That does not show they are measured.
- Table 1's cohort 4 p-values are not reproduced from S1 Data (observation 4).
- The 51 cells of the six small groups are weaker evidence, as described above.
- The screen's own fit marked 65 values as near-misses (61 within one unit of the last printed digit, 4 within its tolerance) and 3 as clipped. All of them are reproduced exactly here, with one `a`, `b` per group; we assume the screen's per-run fits were slightly too coarse, and did not investigate further.

## Open checks

- Whether the authors hold patient-level source data and how S1 Data was made from it.
- S7 Fig plots the predictive performance of these three columns. We did not recompute it.
- Whether the Table 1 values were computed from S1 Data or S1 Data was built to match them.
- A Europe PMC search for a preprint or earlier version of this study found none.

## Technical notes

- The detector's name for the stream is `numpy_legacy:normal:even`, seed 42. `RandomState.normal(a, b, n)` is `a + b * z`, with `z` from the legacy polar method, which produces draws in pairs and caches the second of a pair between calls. `replay.py` therefore calls `rs.normal` in the same order as the groups, and the redraws of a round take one call.
- Stream positions in `fit_parameters.py` count single normal draws of `RandomState(42).standard_normal()`; a group starts where the previous group, including its redraws, ended. The checks pass for all 30 groups at the positions the chain predicts.
- The "Generator details" table below counts, per screen block, the cells that its single fitted `a`, `b` reproduces exactly (for example 153 of 167 for F1B2). `replay.py` here fits one pair per group and reproduces all of them; the kit is kept as the screen's own record.
- Python's `format` rounds the exact binary value; Excel rounds the 15-digit decimal. No cell differs between the two here.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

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
| F1B1 | , column 'TLG (Clinical data-Cohort1: AB2-348; Cohort2: AB349-411; Coh' | `np.random.seed(42)`, then `np.random.normal(12.45526101213, 1.84355068476, 806)` | — | 631–805 | 175 of 175 |
| F1B2 | , column 'TLG (Clinical data-Cohort1: AB2-348; Cohort2: AB349-411; Coh' | `np.random.seed(42)`, then `np.random.normal(12.600219333764086, 1.1703091708653666, 707)` | — | 540–706 | 153 of 167 |
| F1B3 | , column 'TLG (Clinical data-Cohort1: AB2-348; Cohort2: AB349-411; Coh' | `np.random.seed(42)`, then `np.random.normal(12.293467490740392, 1.8196030082388144, 338)` | — | 259–337 | 76 of 79 |
| F1B4 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(3.4778674186149803, 2.061939466165572, 366)` | — | 298–365 | 66 of 68 |
| F1B5 | , column 'TLG (Clinical data-Cohort1: AB2-348; Cohort2: AB349-411; Coh' | `np.random.seed(42)`, then `np.random.normal(11.078478268802089, 1.8060787911965694, 631)` | — | 563–630 | 67 of 68 |
| F1B6 | , column 'TLG (Clinical data-Cohort1: AB2-348; Cohort2: AB349-411; Coh' | `np.random.seed(42)`, then `np.random.normal(12.9968704355, 1.29665326447, 191)` | — | 138–190 | 53 of 53 |
| F1B7 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.934998905237245, 1.1826294902235805, 127)` | — | 75–126 | 40 of 52 |
| F1B8 | , column 'TLG (Clinical data-Cohort1: AB2-348; Cohort2: AB349-411; Coh' | `np.random.seed(42)`, then `np.random.normal(12.0357582182, 1.195763313, 540)` | — | 489–539 | 51 of 51 |
| F1B9 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(4.0453612981, 1.982446674, 308)` | — | 263–307 | 45 of 45 |
| F1B10 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.335059751305, 1.861076839217, 189)` | — | 151–188 | 38 of 38 |
| F1B11 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.5635613933871673, 1.807286140165948, 346)` | — | 309–345 | 35 of 37 |
| F1B12 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.5635613935, 1.8072861403, 382)` | — | 347–381 | 35 of 35 |
| F1B13 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(3.463139097870456, 3.1492103979626296, 189)` | — | 159–188 | 28 of 30 |
| F1B14 | , column 'TLG (Clinical data-Cohort1: AB2-348; Cohort2: AB349-411; Coh' | `np.random.seed(42)`, then `np.random.normal(12.844465509183753, 4.170801233866923, 120)` | — | 90–119 | 28 of 29 |
| F1B15 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.5635613935, 1.8072861403, 471)` | — | 443–470 | 28 of 28 |
| F1B16 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(5.114294157605788, 2.6712261243109863, 37)` | — | 10–36 | 19 of 27 |
| F1B17 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.418999426257773, 1.9279779901354566, 471)` | — | 445–470 | 23 of 26 |
| F1B18 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(5.1142941575, 2.6712261248, 63)` | — | 38–62 | 25 of 25 |
| F1B19 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(4.1928337069, 2.4858248616, 151)` | — | 126–150 | 25 of 25 |
| F1B20 | , column 'TLG (Clinical data-Cohort1: AB2-348; Cohort2: AB349-411; Coh' | `np.random.seed(42)`, then `np.random.normal(11.0305575377, 1.798266471, 259)` | — | 234–258 | 25 of 25 |
| F1B21 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.6810152993138545, 1.399789945491906, 74)` | — | 51–73 | 21 of 23 |
| F1B22 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(3.0893699007, 3.3288396068, 182)` | — | 161–181 | 21 of 21 |
| F1B23 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.4189994263, 1.9279779904, 520)` | — | 503–519 | 17 of 17 |
| F1B24 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(3.4631390977, 3.149210398, 221)` | — | 205–220 | 16 of 16 |
| F1B25 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.4189994261923524, 1.9279779906813628, 382)` | — | 366–381 | 14 of 16 |
| F1B26 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.4189994263, 1.9279779903, 429)` | — | 413–428 | 16 of 16 |
| F1B27 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.3350597512, 1.8610768394, 221)` | — | 205–220 | 16 of 16 |
| F1B28 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(3.08936990111775, 3.328839605827723, 221)` | — | 206–220 | 10 of 15 |
| F1B29 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(3.2227599179, 3.4725692302, 95)` | — | 80–94 | 15 of 15 |
| F1B30 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.335059751710328, 1.8610768393386223, 204)` | — | 190–203 | 9 of 14 |
| F1B31 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(2.147256239, 3.1640981087, 13)` | — | 0–12 | 13 of 13 |
| F1B32 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.4189994263, 1.9279779903, 499)` | — | 486–498 | 13 of 13 |
| F1B33 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.5635613936, 1.8072861403, 396)` | — | 383–395 | 13 of 13 |
| F1B34 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(3.2227599178, 3.4725692302, 62)` | — | 50–61 | 12 of 12 |
| F1B35 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(4.323372119, 3.74358315, 35)` | — | 24–34 | 11 of 11 |
| F1B36 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(2.4189994263, 1.9279779906, 412)` | — | 401–411 | 11 of 11 |
| F1B37 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(3.0893699001129837, 3.3288396083831016, 158)` | — | 148–157 | 5 of 8 |
| F1B38 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(3.2227599177, 3.4725692302, 74)` | — | 64–73 | 10 of 10 |
| F1B39 | , column 'SUVmean (Clinical data-Cohort1: Z2-348; Cohort2: Z349-411; C' | `np.random.seed(42)`, then `np.random.normal(3.4631390979, 3.1492103979, 234)` | — | 224–233 | 10 of 10 |
| F1B40 | , column 'Volume (Clinical data-Cohort1: AA2-348; Cohort2: AA349-411; ' | `np.random.seed(42)`, then `np.random.normal(3.4439771451, 1.0024297403, 74)` | — | 64–73 | 10 of 10 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PLOS-Digital-Health-2026-PMC12944716-10.1371--journal.pdig.0001259-tsc-radiomics-clinical-foci.csv` | S1 Data as published (text unchanged) with `sheet_row` and `cohort` added |
| `replay.py` | regenerates SUVmean, Volume and TLG with NumPy; writes `compare.csv`; exits non-zero on any mismatch |
| `compare.csv` | published, generated (exact) and difference for every cell |
| `fit_parameters.py` | fits the 30 pairs `a`, `b` to the published values (needs scipy) |
| `checks.py` | group sizes, means vs Table 1, p-values, redraws, other columns |
| `screen/` | saved `rngdetect screen` output for the other 45 columns |
| `requirements.txt`, `.gitignore` | numpy, scipy; `sources/` is not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python fit_parameters.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding statement). "This work was supported by the National Natural Science Foundation of China (Grant numbers: 82171448 to SL, Grant numbers: 82201613 to ZW), Natural Science Foundation of Chongqing (Grant number: CSTB2022NSCQ-MSX1550 to ZW), Chongqing medical scientific research project (Grant number: 2024QNXM001 to ZW) and UCB Foundation of China Association Against Epilepsy (Grant number: CU-2024-021 to ZW)."
