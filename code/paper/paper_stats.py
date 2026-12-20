"""Recompute the manuscript's summary numbers from the MV-CAL result tables.

Usage:
    python paper_stats.py [--results ../../results] [--boot 2000] [--seed 2026]

Prints: performance by level of each analytic choice (Table 2), the default
specification's performance, and paired-bootstrap AUC differences between the
multiverse summaries / best specification and the default specification.
Bootstrap intervals can differ slightly from the manuscript with another seed.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--results", default=str(HERE.parents[1] / "results"))
ap.add_argument("--boot", type=int, default=2000)
ap.add_argument("--seed", type=int, default=2026)
args = ap.parse_args()
RES = Path(args.results)

sp = pd.read_csv(RES / "tables/reference_spec_performance.csv")
ps = pd.read_csv(RES / "tables/reference_pair_summary.csv")
est = pd.read_csv(RES / "tables/reference_multiverse_estimates.csv.gz")


def auc(score, truth):
    score, truth = np.asarray(score, float), np.asarray(truth, int)
    ok = np.isfinite(score); score, truth = score[ok], truth[ok]
    r = pd.Series(score).rank().values
    n1, n0 = truth.sum(), len(truth) - truth.sum()
    return (r[truth == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


# Table 2
rows = []
for dim in ["dedup", "role", "reporter", "masking", "adjust"]:
    for lev, g in sp.groupby(dim):
        rows.append(dict(choice=dim, level=lev, n_specs=len(g), mean_auc=g.auc.mean(),
                         med_type1_raw=g.type1_raw.median(), med_type1_cal=g.type1_cal.median(),
                         med_sens_raw=g.sens_raw.median(), med_sens_cal=g.sens_cal.median()))
print("Performance by level (Table 2)\n", pd.DataFrame(rows).round(3).to_string(index=False))
print("\nAUC across specifications: min %.3f, median %.3f, max %.3f" % (sp.auc.min(), sp.auc.median(), sp.auc.max()))
print("Type I error uncalibrated: median %.3f (%.3f-%.3f); calibrated: median %.3f (%.3f-%.3f)" % (
    sp.type1_raw.median(), sp.type1_raw.min(), sp.type1_raw.max(),
    sp.type1_cal.median(), sp.type1_cal.min(), sp.type1_cal.max()))
print("\nDefault specification\n", sp[sp.is_default].round(3).T.to_string())

# paired bootstrap of AUC differences from the default specification
key = ["drug", "event"]
default_spec = sp.loc[sp.is_default, "spec"].iloc[0]
best_spec = sp.sort_values("auc").spec.iloc[-1]
dflt = est[est.spec == default_spec].set_index(key)["logror"].rename("default")
best = est[est.spec == best_spec].set_index(key)["logror"].rename("best")
df = ps.set_index(key)[["truth", "CRS", "median_zcal", "share_sig_raw"]].join([dflt, best]).dropna(subset=["default"])
rng = np.random.default_rng(args.seed)
idx = np.arange(len(df)); t = df.truth.values
print(f"\nPairs: {len(df)}; default spec: {default_spec}; best spec: {best_spec}")
for c in ["CRS", "median_zcal", "share_sig_raw", "best"]:
    base = auc(df[c], t) - auc(df["default"], t)
    diffs = []
    for _ in range(args.boot):
        b = rng.choice(idx, len(idx), replace=True)
        diffs.append(auc(df[c].values[b], t[b]) - auc(df["default"].values[b], t[b]))
    lo, hi = np.nanpercentile(diffs, [2.5, 97.5])
    print(f"{c:14s} AUC {auc(df[c], t):.3f}  minus default {base:+.3f} (95% CI {lo:+.3f} to {hi:+.3f})")

# direction flips
print("\nPairs with significant results in both directions: %d of %d" % (ps.direction_flip.sum(), len(ps)))
