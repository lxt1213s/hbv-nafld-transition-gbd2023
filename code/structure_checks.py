"""Two structural checks for the decomposition (Tables S10 and S11).

S10  Between-cause dependence.  The main analysis draws the HBV and NAFLD
     counts independently.  Both causes sit inside the same GBD envelope (same
     population, same overall mortality pool), so their estimation errors are
     probably correlated.  This script re-runs the 10,000-draw analysis with a
     cross-cause correlation rho_cross in {-1, -0.5, -0.25, 0, 0.25, 0.5, 1}.
     rho_cross = 0 uses the published random stream, so its intervals
     reproduce Table 1 exactly; +1 and -1 are the Frechet bounds.

S11  One common age structure.  The four-component decomposition carries two
     age-structure terms because the age profiles differ, but both come from
     a single change in the world's age distribution.  Shapley over three
     factors (HBV rates, NAFLD rates, one age structure) is exact.

Run:  python code/structure_checks.py
Out:  output/structure_checks_out.txt
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import config as C

import itertools
from math import factorial

import numpy as np
import pandas as pd

BAND = os.path.join(C.DATA, "daly_band_2023.csv")
OUTFILE = os.path.join(C.OUT, "structure_checks_out.txt")

NDRAW = 10000
SEED = 20261110
RHO_IN = 0.30
HB, NA = 1026, 1028
Y0, Y1 = 1990, 2023
AGES = [1, 23, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 30, 31, 32, 235]

# ------------------------------------------------------------------ inputs
d = pd.read_csv(BAND, encoding="utf-8-sig")
d["metric_name"] = d["metric_name"].replace({"数量": "Number", "率": "Rate"})
d["age_id"] = d["age_id"].astype(int)
d["cause_id"] = d["cause_id"].astype(int)
num = d[d.metric_id == 1]
rat = d[d.metric_id == 3]
years = sorted(num.year.unique())
assert len(sorted(num.age_id.unique())) == 19


def cube(df):
    out = {}
    for c in (HB, NA):
        for y in years:
            s = df[(df.cause_id == c) & (df.year == y)].set_index("age_id").reindex(AGES)
            assert s.val.notna().all(), (c, y)
            out[(c, y)] = s.val.values.astype(float)
    return out


N, R = cube(num), cube(rat)

SIG = {}
for c in (HB, NA):
    for y in years:
        s = num[(num.cause_id == c) & (num.year == y)].set_index("age_id").reindex(AGES)
        v = s.val.values.astype(float)
        lo = s.lower.values.astype(float)
        hi = s.upper.values.astype(float)
        sg = np.zeros(19)
        ok = (v > 0) & (lo > 0) & (hi > 0)
        sg[ok] = (np.log(hi[ok]) - np.log(lo[ok])) / 3.92
        SIG[(c, y)] = sg

POP = {}
for y in (Y0, Y1):
    p = []
    for i in range(19):
        cand = [N[(c, y)][i] / R[(c, y)][i] * 1e5 for c in (HB, NA) if R[(c, y)][i] > 0]
        p.append(float(np.mean(cand)) if cand else 0.0)
    POP[y] = np.array(p)
P = {y: POP[y].sum() for y in (Y0, Y1)}
S = {y: POP[y] / P[y] for y in (Y0, Y1)}

NMS = ["HBV rate", "HBV age", "NAFLD rate", "NAFLD age"]
PL = [("HBV_rate", HB, "rate"), ("HBV_age", HB, "age"),
      ("NAFLD_rate", NA, "rate"), ("NAFLD_age", NA, "age")]


def shapley_w(n):
    for i in range(n):
        others = [j for j in range(n) if j != i]
        for k in range(n):
            for sub in itertools.combinations(others, k):
                yield i, set(sub), factorial(k) * factorial(n - k - 1) / factorial(n)


def decomp4(R0h, R1h, R0n, R1n):
    h0 = float((R0h * S[Y0]).sum())
    h1 = float((R1h * S[Y1]).sum())
    n0 = float((R0n * S[Y0]).sum())
    n1 = float((R1n * S[Y1]).sum())
    delta = {
        "HBV_rate": float(((S[Y0] + S[Y1]) / 2 * (R1h - R0h)).sum()),
        "HBV_age": float(((R0h + R1h) / 2 * (S[Y1] - S[Y0])).sum()),
        "NAFLD_rate": float(((S[Y0] + S[Y1]) / 2 * (R1n - R0n)).sum()),
        "NAFLD_age": float(((R0n + R1n) / 2 * (S[Y1] - S[Y0])).sum()),
    }
    L = lambda h, n: n / (h + n)
    L0, L1 = L(h0, n0), L(h1, n1)

    def val(idx):
        h, n = h0, n0
        for i in idx:
            nm, cause, _ = PL[i]
            if cause == HB:
                h += delta[nm]
            else:
                n += delta[nm]
        return L(h, n)

    phi = {p[0]: 0.0 for p in PL}
    for i, sub, w in shapley_w(4):
        phi[PL[i][0]] += w * (val(sub | {i}) - val(sub))
    return L0, L1, np.array([phi[k] for k, _, _ in PL])


def decomp3(R0h, R1h, R0n, R1n):
    s0 = S[Y0]
    s1 = S[Y1]

    def state(idx):
        s = s1 if 2 in idx else s0
        rh = R1h if 0 in idx else R0h
        rn = R1n if 1 in idx else R0n
        return float((rh * s).sum()), float((rn * s).sum())

    L = lambda h, n: n / (h + n)
    L0, L1 = L(*state(set())), L(*state({0, 1, 2}))
    phi = [0.0, 0.0, 0.0]
    for i in range(3):
        others = [j for j in range(3) if j != i]
        for k in range(3):
            for sub in itertools.combinations(others, k):
                w = factorial(k) * factorial(3 - k - 1) / factorial(3)
                a = set(sub)
                phi[i] += w * (L(*state(a | {i})) - L(*state(a)))
    return L0, L1, np.array(phi)


# --------------------------------------------------- random stream (one pass)
rng = np.random.default_rng(SEED)
Yn = len(years)
i0, i1 = years.index(Y0), years.index(Y1)

# Same order as w23_mc10k.py, so that rho_cross = 0 reproduces Table 1.
Z0H = rng.standard_normal((NDRAW, Yn, 1))
EPSH = rng.standard_normal((NDRAW, Yn, len(AGES)))
Z0N = rng.standard_normal((NDRAW, Yn, 1))
EPSN = rng.standard_normal((NDRAW, Yn, len(AGES)))


def z_of(z0, eps):
    """Within-cause correlation across bands; the same draw in both years."""
    z = np.sqrt(RHO_IN) * z0 + np.sqrt(1 - RHO_IN) * eps
    return z[:, [0], :]


ZZH = z_of(Z0H, EPSH)


def rate_pair(cause, zz, k):
    """One draw shared by both years (zz already collapsed to a single slice)."""
    z = zz[k, 0, :]
    lo = N[(cause, Y0)] * np.exp(SIG[(cause, Y0)] * z) / POP[Y0] * 1e5
    hi = N[(cause, Y1)] * np.exp(SIG[(cause, Y1)] * z) / POP[Y1] * 1e5
    return lo, hi


def q(x):
    return float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))


# ------------------------------------------------------------- point values
L0, L1, phi4 = decomp4(R[(HB, Y0)], R[(HB, Y1)], R[(NA, Y0)], R[(NA, Y1)])
_, _, phi3 = decomp3(R[(HB, Y0)], R[(HB, Y1)], R[(NA, Y0)], R[(NA, Y1)])

out = []
W = out.append
W("structure_checks.py   NDRAW=%d  seed=%d  rho_within=%.2f  shared years"
  % (NDRAW, SEED, RHO_IN))
W("")
W("POINT  LDTI %.5f -> %.5f   change %+.4f pp  (%.1f%% relative)"
  % (L0, L1, 100 * (L1 - L0), 100 * (L1 / L0 - 1)))
W("POINT  four components (pp): "
  + ", ".join("%s %+.4f" % (n, 100 * phi4[i]) for i, n in enumerate(NMS)))
W("POINT  age terms %+.4f pp ; rate terms %+.4f pp"
  % (100 * (phi4[1] + phi4[3]), 100 * (phi4[0] + phi4[2])))
W("")
W("POINT  three factors (pp): HBV rates %+.4f, NAFLD rates %+.4f, common age structure %+.4f"
  % tuple(100 * phi3))
W("       sum %+.4f pp" % (100 * phi3.sum()))

# -------------------------------------------------------- S10: rho_cross grid
W("")
W("=" * 100)
W("S10  between-cause correlation of the sampling draws (four components, pp)")
W("=" * 100)
W("%-6s %-24s %-24s %-24s %-24s %-20s"
  % ("rho", *NMS, "change in index"))
for rc in (-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0):
    if abs(rc) >= 1.0:
        z0n = np.sign(rc) * Z0H
    else:
        z0n = rc * Z0H + np.sqrt(1 - rc * rc) * Z0N
    ZZN = z_of(z0n, EPSN)
    mc = np.zeros((NDRAW, 4))
    mcL = np.zeros((NDRAW, 2))
    for k in range(NDRAW):
        h0, h1 = rate_pair(HB, ZZH, k)
        n0, n1 = rate_pair(NA, ZZN, k)
        a, b, ph = decomp4(h0, h1, n0, n1)
        mc[k] = ph
        mcL[k] = (a, b)
    dL = mcL[:, 1] - mcL[:, 0]
    cells = []
    for i in range(4):
        lo, hi = q(mc[:, i])
        cells.append("%+6.2f [%+6.2f,%+6.2f]" % (100 * phi4[i], 100 * lo, 100 * hi))
    lo, hi = q(dL)
    flag = "spans zero" if (q(mc[:, 2])[0] < 0 < q(mc[:, 2])[1]) else "excludes zero"
    W("%-6s %-24s %-24s %-24s %-24s %+6.2f [%+6.2f,%+6.2f]  NAFLD rate %s"
      % ("%+.2f" % rc, *cells, 100 * (L1 - L0), 100 * lo, 100 * hi, flag))

# ------------------------------------------------- S11: one age structure
W("")
W("=" * 100)
W("S11  one common age structure instead of two (three-factor Shapley, pp)")
W("=" * 100)
mc3 = np.zeros((NDRAW, 3))
for k in range(NDRAW):
    h0, h1 = rate_pair(HB, ZZH, k)
    n0, n1 = rate_pair(NA, ZZN, k)
    _, _, ph = decomp3(h0, h1, n0, n1)
    mc3[k] = ph
for i, n in enumerate(["HBV rates", "NAFLD rates", "age structure"]):
    lo, hi = q(mc3[:, i])
    W("  %-14s point %+7.4f  UI [%+7.4f, %+7.4f]" % (n, 100 * phi3[i], 100 * lo, 100 * hi))
W("  sum of the three   %+7.4f   (change in the index %+.4f)" % (100 * phi3.sum(), 100 * (L1 - L0)))

open(OUTFILE, "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out))
