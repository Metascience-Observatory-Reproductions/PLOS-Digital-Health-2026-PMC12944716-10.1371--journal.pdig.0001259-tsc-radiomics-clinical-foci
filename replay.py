"""Regenerate the SUVmean, Volume and TLG columns of S1 Data (pdig.0001259.s004.csv) with NumPy.

Recipe (NumPy legacy RandomState, seed 42; one seeding per block of foci):

    rs = np.random.RandomState(42)
    for column in (SUVmean, Volume, TLG):
        for tag in (1, 0):                       # epi foci first, then non-epi foci
            x = rs.normal(a, b, n)               # a, b: one pair per (block, column, tag), see PARAMS
            while (x <= 0).any():                # non-positive draws are redrawn, round by round
                x[x <= 0] = rs.normal(a, b, (x <= 0).sum())

The 665 foci form five blocks (see BLOCKS). Each block is seeded afresh, and its three columns
are drawn one after the other from the same stream. The sheet lists the non-epi foci (TAG = 0)
of a block before its epi foci (TAG = 1).

The published cell text has at most 11 characters (Excel "General" display: 9 decimals below 10,
8 decimals from 10 to 99.99...), so a cell counts as reproduced when the generated value, rounded
to that display, equals the printed text. `compare.csv` holds published, generated (exact) and
published - generated.

Run:  python replay.py      (exit status 0 only if every cell is reproduced)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / f"{HERE.name}.csv"
SEED = 42

# name, cohort, {TAG: (first, last)} as 0-based data rows (sheet row = index + 2)
BLOCKS = [
    ("B1", 1, {0: (0, 174), 1: (175, 242)}),
    ("B2", 1, {0: (243, 321), 1: (322, 346)}),
    ("B3", 2, {0: (347, 399), 1: (400, 409)}),
    ("B4", 3, {0: (410, 576), 1: (577, 627)}),
    ("B5", 4, {0: (628, 657), 1: (658, 664)}),
]
# columns in stream order (the CSV header of each starts with this name + " (Clinical data")
COLUMNS = ["SUVmean", "Volume", "TLG"]

# (block, column, TAG) -> (a, b): the location and scale given to rs.normal(a, b, n).
# They are fitted to the published values (fit_parameters.py); the draws themselves are not.
PARAMS = {
    ('B1', 'SUVmean', 1): (2.147256239, 3.1640981086),
    ('B1', 'SUVmean', 0): (3.08936990066, 3.3288396068),
    ('B1', 'Volume', 1): (3.47786741859, 2.06193946607),
    ('B1', 'Volume', 0): (2.41899942624, 1.92797799038),
    ('B1', 'TLG', 1): (11.0784782686, 1.806078791),
    ('B1', 'TLG', 0): (12.45526101206, 1.84355068473),
    ('B2', 'SUVmean', 1): (2.3164048105, 3.4133476698),
    ('B2', 'SUVmean', 0): (3.22275991782, 3.47256923017),
    ('B2', 'Volume', 1): (4.1928337069, 2.4858248616),
    ('B2', 'Volume', 0): (2.33505975122, 1.86107683933),
    ('B2', 'TLG', 1): (11.0305575373, 1.798266471),
    ('B2', 'TLG', 0): (12.2934674909, 1.8196030086),
    ('B3', 'SUVmean', 1): (2.190581674, 1.6948989905),
    ('B3', 'SUVmean', 0): (5.11429415744, 2.67122612482),
    ('B3', 'Volume', 1): (3.443977145, 1.0024297403),
    ('B3', 'Volume', 0): (2.93499890502, 1.18262949031),
    ('B3', 'TLG', 1): (12.318671358, 1.351684625),
    ('B3', 'TLG', 0): (12.9968704353, 1.2966532645),
    ('B4', 'SUVmean', 1): (2.38721636383, 3.06884446521),
    ('B4', 'SUVmean', 0): (3.46313909778, 3.14921039811),
    ('B4', 'Volume', 1): (4.0453612981, 1.982446674),
    ('B4', 'Volume', 0): (2.5635613935, 1.80728614028),
    ('B4', 'TLG', 1): (12.035758218, 1.1957633126),
    ('B4', 'TLG', 0): (12.6002193344, 1.1703091692),
    ('B5', 'SUVmean', 1): (1.6445465559, 2.1642795994),
    ('B5', 'SUVmean', 0): (4.3233721192, 3.7435831502),
    ('B5', 'Volume', 1): (4.4846527223, 1.8806652231),
    ('B5', 'Volume', 0): (2.68101529933, 1.39978994575),
    ('B5', 'TLG', 1): (11.3375726, 4.28220628),
    ('B5', 'TLG', 0): (12.8444655086, 4.170801233),
}


def draw_group(rs, a, b, n):
    """n normal draws; any value <= 0 is redrawn (all redraws of a round in one call)."""
    x = rs.normal(a, b, n)
    redraws = 0
    bad = x <= 0
    while bad.any():
        k = int(bad.sum())
        x[bad] = rs.normal(a, b, k)
        redraws += k
        bad = x <= 0
    return x, redraws


def generate(params=None):
    """Return ({(block, column): values in sheet order}, {(block, column, tag): (n, redraws)})."""
    params = PARAMS if params is None else params
    out, used = {}, {}
    for name, cohort, rows in BLOCKS:
        n0 = rows[0][1] - rows[0][0] + 1
        n1 = rows[1][1] - rows[1][0] + 1
        rs = np.random.RandomState(SEED)
        for col in COLUMNS:
            parts = {}
            for tag, n in ((1, n1), (0, n0)):
                a, b = params[(name, col, tag)]
                parts[tag], r = draw_group(rs, a, b, n)
                used[(name, col, tag)] = (n, r)
            out[(name, col)] = np.concatenate([parts[0], parts[1]])   # sheet order: TAG 0, then TAG 1
    return out, used


def display(x):
    """Excel 'General' display of x: 11 characters, i.e. 10 - (digits before the point) decimals."""
    return float(f"{x:.{10 - len(str(int(abs(x))))}f}")


def load():
    with open(DATA, newline="") as fh:
        rows = list(csv.reader(fh))
    head, body = rows[0], rows[1:]
    idx = {c: next(i for i, h in enumerate(head) if h.startswith(c + " (Clinical data")) for c in COLUMNS}
    return head, body, idx


def main():
    head, body, idx = load()
    gen, used = generate()
    tag_i = len(head) - 1
    out_rows, bad, per_col = [], [], {c: [0, 0] for c in COLUMNS}
    for name, cohort, rows in BLOCKS:
        r0 = rows[0][0]
        for k in range(rows[1][1] - r0 + 1):
            r = r0 + k
            rec = {"sheet_row": body[r][0], "cohort": body[r][1], "block": name, "TAG": body[r][tag_i]}
            for col in COLUMNS:
                text = body[r][idx[col]]
                g = float(gen[(name, col)][k])
                pub = float(text)
                rec[f"{col}_published"] = text
                rec[f"{col}_generated"] = repr(g)
                rec[f"{col}_diff"] = "0" if pub == g else f"{pub - g:.2e}"
                per_col[col][1] += 1
                if display(g) == pub:
                    per_col[col][0] += 1
                else:
                    bad.append((body[r][0], col, text, g))
            out_rows.append(rec)
    with open(HERE / "compare.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0]))
        w.writeheader()
        w.writerows(out_rows)
    for col in COLUMNS:
        print(f"{col}: {per_col[col][0]} of {per_col[col][1]} cells reproduced")
    for s in bad[:10]:
        print("  not reproduced: sheet row", s[0], s[1], "published", s[2], "generated", repr(s[3]))
    ok = sum(v[0] for v in per_col.values())
    tot = sum(v[1] for v in per_col.values())
    print(f"{ok} of {tot} cells reproduced (SUVmean, Volume, TLG; 665 rows each)")
    return 0 if ok == tot else 1


if __name__ == "__main__":
    sys.exit(main())
