"""Fit the (a, b) of every (block, column, TAG) group to the published values.

replay.py needs a location a and scale b for each group of draws (30 groups: 5 blocks x 3 columns
x 2 TAG values). They are not given in the paper, so they are fitted here to the published
values, assuming that value = a + b * z, where z is the next accepted standard-normal draw of
the seed-42 stream, with the redraw rule described in replay.py. The stream position of each group
follows from the groups before it in the same block (the previous groups' draws, including their
redraws), so only a and b are free. Then the roundest (a, b) that still reproduces every cell of
the group exactly (as printed) is kept.

    python fit_parameters.py          prints the fitted table and checks it against replay.py
    python fit_parameters.py --emit   prints the PARAMS literal for replay.py

Needs scipy (linear programming for the minimax fit).
"""

import sys
import warnings

import numpy as np
from scipy.optimize import linprog

import replay as R

warnings.filterwarnings("ignore")
Z = np.random.RandomState(R.SEED).standard_normal(5000)


def simulate(a, b, n, s):
    """Values and next stream position for a group starting at stream position s."""
    vals = a + b * Z[s:s + n]
    nxt = s + n
    bad = np.where(vals <= 0)[0]
    while len(bad):
        k = len(bad)
        vals[bad] = a + b * Z[nxt:nxt + k]
        nxt += k
        bad = np.where(vals <= 0)[0]
    return vals, nxt


def half_step(x):
    return 0.5 * 10.0 ** (-(10 - np.array([len(str(int(abs(v)))) for v in x])))


def exact(x, vals):
    return all(R.display(g) == p for g, p in zip(vals, x))


def minimax(x, z):
    """Smallest t with |x - (a + b z)| <= t * half_step(x); returns a, b, t."""
    w = half_step(x)
    zc, xc = z.mean(), x.mean()
    A, B = [], []
    for xi, zi, wi in zip(x - xc, z - zc, w):
        A.append([-1 / wi, -zi / wi, -1]); B.append(-xi / wi)
        A.append([1 / wi, zi / wi, -1]); B.append(xi / wi)
    r = linprog([0, 0, 1], A_ub=np.array(A), b_ub=np.array(B),
                bounds=[(None, None), (None, None), (0, None)], method="highs-ds")
    a0, b, t = r.x
    return xc + a0 - b * zc, b, t


def locate(x, s):
    """Find (a, b) with every value equal to a + b z, trying pairs of rows as primary draws."""
    n = len(x)
    z0 = Z[s:s + n]
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if abs(z0[i] - z0[j]) > 1.2]
    np.random.RandomState(0).shuffle(pairs)
    best = (-1, None)
    for i, j in pairs[:4000]:
        b = (x[i] - x[j]) / (z0[i] - z0[j])
        if b <= 0:
            continue
        a = x[i] - b * z0[i]
        vals, _ = simulate(a, b, n, s)
        ok = int((np.abs(vals - x) < 1e-5 * max(1, abs(a))).sum())
        if ok > best[0]:
            best = (ok, (a, b))
        if ok == n:
            break
    return best


def stream_values(a, b, n, s):
    """The standard-normal draw that each row of a group ended up with (primary draw or redraw)."""
    cur = list(range(s, s + n))
    nxt = s + n
    bad = [i for i in range(n) if a + b * Z[cur[i]] <= 0]
    while bad:
        for i in bad:
            cur[i] = nxt
            nxt += 1
        bad = [i for i in bad if a + b * Z[cur[i]] <= 0]
    return Z[cur]


def roundest(x, s, a, b):
    n = len(x)
    for dd in range(2, 15):
        step = 10.0 ** -dd
        for ia in range(-3, 4):
            for ib in range(-3, 4):
                a2 = round(a, dd) + ia * step
                b2 = round(b, dd) + ib * step
                if b2 > 0 and exact(x, simulate(a2, b2, n, s)[0]):
                    return round(a2, dd), round(b2, dd)
    return a, b


def main():
    head, body, idx = R.load()
    params, rows = {}, []
    for name, cohort, rg in R.BLOCKS:
        pos = 0
        for col in R.COLUMNS:
            for tag in (1, 0):
                r0, r1 = rg[tag]
                x = np.array([float(body[r][idx[col]]) for r in range(r0, r1 + 1)])
                ok, ab = locate(x, pos)
                if ok < len(x):
                    sys.exit(f"{name} {col} TAG {tag}: only {ok} of {len(x)} rows fit at stream position {pos}")
                a, b = ab
                z_used = stream_values(a, b, len(x), pos)
                a, b, t = minimax(x, z_used)
                a, b = roundest(x, pos, a, b)
                vals, nxt = simulate(a, b, len(x), pos)
                assert exact(x, vals), (name, col, tag)
                a, b = float(a), float(b)
                params[(name, col, tag)] = (a, b)
                rows.append((name, col, tag, len(x), pos, nxt - pos - len(x), a, b, t))
                pos = nxt
    if "--emit" in sys.argv:
        for k, (a, b) in params.items():
            print(f"    {k!r}: ({a!r}, {b!r}),")
        return
    print("block column  TAG   n  stream_start redraws  a  b  (minimax fit, in half-steps)")
    for r in rows:
        print(f"{r[0]} {r[1]:8s} {r[2]} {r[3]:4d} {r[4]:5d} {r[5]:4d}  {r[6]!r}  {r[7]!r}  ({r[8]:.2f})")
    gen, _ = R.generate(params)
    ok = 0
    for name, cohort, rg in R.BLOCKS:
        for col in R.COLUMNS:
            for k, g in enumerate(gen[(name, col)]):
                ok += R.display(float(g)) == float(body[rg[0][0] + k][idx[col]])
    print(f"replay.generate with these parameters reproduces {ok} of {3 * len(body)} cells")


if __name__ == "__main__":
    main()
