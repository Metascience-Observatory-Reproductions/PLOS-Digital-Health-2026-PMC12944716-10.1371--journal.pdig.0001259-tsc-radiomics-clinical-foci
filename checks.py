"""Consistency checks on S1 Data (pdig.0001259.s004.csv) that need no generator, plus summaries of
the replay's draws.  Needs numpy and scipy.   Run:  python checks.py
"""

import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy import stats

import replay as R

HERE = Path(__file__).resolve().parent
head, body, idx = R.load()
N = len(body)
coh = np.array([int(r[1]) for r in body])
tag = np.array([int(r[-1]) for r in body])
val = {c: np.array([float(r[idx[c]]) for r in body]) for c in R.COLUMNS}
text = {c: [r[idx[c]] for r in body] for c in R.COLUMNS}

# Table 1 of the paper (Epi foci, Non-Epi foci) per cohort, as printed
TABLE1 = {
    "Volume":  {1: (3.67, 2.73, "p < 0.01"), 2: (4.07, 2.94, "p < 0.01"), 3: (4.1, 2.85, "P < 0.01"), 4: (3.76, 3.02, "P < 0.01")},
    "SUVmean": {1: (3.02, 4.13, "p < 0.05"), 2: (2.95, 4.37, "p < 0.05"), 3: (3.07, 4.34, "P < 0.05"), 4: (2.77, 4.21, "P < 0.01")},
    "TLG":     {1: (11.24, 12.38, "p < 0.01"), 2: (11.92, 13.11, "p < 0.01"), 3: (11.77, 12.59, "P < 0.01"), 4: (10.97, 12.76, "P < 0.05")},
}
N_TABLE1 = {1: (93, 254), 2: (10, 53), 3: (51, 167), 4: (7, 30)}   # (Epi, Non-Epi) per cohort

print("1. Rows and group sizes")
print(f"   {N} rows, {len(head) - 2} data columns; cohorts (rows) =", {int(k): v for k, v in sorted(Counter(coh).items())})
same = all((int(((coh == k) & (tag == 1)).sum()), int(((coh == k) & (tag == 0)).sum())) == N_TABLE1[k] for k in N_TABLE1)
print("   (TAG=1, TAG=0) per cohort equal Table 1's (Epi, Non-Epi) n:", same,
      {k: (int(((coh == k) & (tag == 1)).sum()), int(((coh == k) & (tag == 0)).sum())) for k in N_TABLE1})

print("2. Printed precision of the three clinical columns")
for c in R.COLUMNS:
    L = Counter(len(t) for t in text[c])
    print(f"   {c}: text length (characters) {dict(sorted(L.items()))}; longest {max(L)}; "
          f"values <= 0: {int((val[c] <= 0).sum())}; range {val[c].min():.9f} to {val[c].max():.9f}")

print("3. Means of the published values vs Table 1 (cohort x TAG x column, 24 comparisons)")
dev, n_eq = [], 0
for c in R.COLUMNS:
    for k in (1, 2, 3, 4):
        for t, j in ((1, 0), (0, 1)):
            m = val[c][(coh == k) & (tag == t)].mean()
            tab = TABLE1[c][k][j]
            dev.append(abs(m - tab))
            n_eq += round(m, 2) == tab
print(f"   mean rounded to 2 decimals equals Table 1 in {n_eq} of 24; largest |mean - Table 1 value| = {max(dev):.2e}")

print("4. Means of the 30 replay groups (block x column x TAG) vs Table 1")
gen, used = R.generate()
dev2 = []
rows4 = []
for name, cohort, rg in R.BLOCKS:
    for c in R.COLUMNS:
        for t, j in ((1, 0), (0, 1)):
            r0, r1 = rg[t]
            m = val[c][r0:r1 + 1].mean()
            dev2.append(abs(m - TABLE1[c][cohort][j]))
            rows4.append((name, c, t, r1 - r0 + 1, m, TABLE1[c][cohort][j], R.PARAMS[(name, c, t)][0]))
print(f"   largest |group mean - Table 1 value| over the 30 groups = {max(dev2):.1e}")
print("   (the cells are rounded to 9 decimals, or 8 for TLG values from 10 up: up to 5e-10 or 5e-9 per cell)")
print("   The group means are not the generator's location a: a differs from the realised mean by")
print(f"   up to {max(abs(r[4] - r[6]) for r in rows4):.2f} (redrawing non-positive values raises the mean).")
print("   block column  TAG   n   realised mean   Table 1   location a")
for r in rows4:
    print(f"   {r[0]} {r[1]:8s} {r[2]} {r[3]:4d}   {r[4]:.9f}   {r[5]:6.2f}   {r[6]:.6f}")

print("5. Table 1 p-values recomputed from the published values (Levene, then Student or Welch, as in Methods)")
for c in R.COLUMNS:
    for k in (1, 2, 3, 4):
        a = val[c][(coh == k) & (tag == 1)]
        b = val[c][(coh == k) & (tag == 0)]
        lev = stats.levene(a, b).pvalue
        p = stats.ttest_ind(a, b, equal_var=lev > 0.05).pvalue
        pw = stats.ttest_ind(a, b, equal_var=False).pvalue
        printed = TABLE1[c][k][2]
        thr = float(printed.split("<")[1])
        flag = "" if p < thr else "   <-- not below the printed threshold"
        print(f"   {c:8s} cohort {k}: printed '{printed}'; Levene p={lev:.3f}; test p={p:.2e} (Welch {pw:.2e}){flag}")

print("6. Redraws in the replay (draws replaced because the value was <= 0)")
tot_red = Counter()
tot_n = Counter()
for (name, c, t), (n, r) in used.items():
    tot_red[c] += r
    tot_n[c] += n
for c in R.COLUMNS:
    print(f"   {c}: {tot_red[c]} redrawn values for {tot_n[c]} cells")
big = max(used.items(), key=lambda kv: kv[1][1] / kv[1][0])
print(f"   largest share of redraws in one group: {big[0]} with {big[1][1]} redraws for {big[1][0]} cells")

print("7. Other columns of the sheet against the seed-42 normal stream (any position below 40,000)")
Zs = np.random.RandomState(R.SEED).standard_normal(40000)
n = 175
W = np.lib.stride_tricks.sliding_window_view(Zs, n)
Wc = W - W.mean(1, keepdims=True)
Wn = np.linalg.norm(Wc, axis=1)
best = []
for i, h in enumerate(head):
    if i < 2 or i in (idx["SUVmean"], idx["Volume"], idx["TLG"]) or i == len(head) - 1:
        continue
    x = np.array([float(r[i]) for r in body[:n]])
    xc = x - x.mean()
    if not np.linalg.norm(xc):
        continue
    cc = (Wc @ xc) / (Wn * np.linalg.norm(xc))
    best.append((float(np.abs(cc).max()), h.split(" (")[0]))
best.sort(reverse=True)
print(f"   {len(best)} other columns, first {n} rows each: largest |correlation| with any 175-draw window = "
      f"{best[0][0]:.2f} ({best[0][1]}); a window that generated a column would give 1.0 for an affine map")

print("8. Saved rngdetect screen of the other 45 columns (screen/; CPU, default matchers, 9 columns per file)")
outs = sorted((HERE / "screen").glob("*.json"))
if not outs:
    print("   no screen output saved")
for p in outs:
    d = json.loads(p.read_text())
    print(f"   {p.name}: sequences tested = {d['n_sequences']}; hits = {len(d['hits'])}; error = {d['error']}")
