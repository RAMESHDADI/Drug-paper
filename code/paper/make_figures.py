"""Redraw the five manuscript figures from the MV-CAL result tables.

Usage:
    python make_figures.py [--results ../../results] [--out ../../figures]

Inputs (written by code/multiverse/faers_multiverse.py):
    results.json, tables/reference_spec_performance.csv,
    tables/reference_variance_decomposition.csv, tables/case_variance_decomposition.csv,
    tables/case_multiverse_estimates.csv.gz, tables/case_event_summary.csv
Figures are sized for Drug Safety: 84 mm single column, 174 mm double column.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--results", default=str(HERE.parents[1] / "results"))
ap.add_argument("--out", default=str(HERE.parents[1] / "figures"))
args = ap.parse_args()
RES, OUT = Path(args.results), Path(args.out)
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left",
    "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42,
})
OI = dict(blue="#0072B2", orange="#E69F00", green="#009E73", verm="#D55E00",
          sky="#56B4E9", pink="#CC79A7", grey="#6B6B6B")
W1, W2 = 3.31, 6.85  # 84 mm, 174 mm

sp = pd.read_csv(RES / "tables/reference_spec_performance.csv")
vr = pd.read_csv(RES / "tables/reference_variance_decomposition.csv")
vc = pd.read_csv(RES / "tables/case_variance_decomposition.csv")
cs = pd.read_csv(RES / "tables/case_multiverse_estimates.csv.gz")
ce = pd.read_csv(RES / "tables/case_event_summary.csv")
R = json.load(open(RES / "results.json"))
a = R["reference"]["auc_summaries"]

# Fig 1: AUC of each specification
s = sp.sort_values("auc").reset_index(drop=True)
d = s[s.is_default]
fig, ax = plt.subplots(figsize=(W1, 2.5))
ax.scatter(s.index, s.auc, s=7, color=OI["grey"], label="Single specification", zorder=2)
ax.scatter(d.index, d.auc, s=28, color="black", marker="D", label="Default specification", zorder=3)
ax.axhline(a["median_zcal"][0], color=OI["blue"], ls=":", lw=1.3, label="Median calibrated z")
ax.axhline(a["CRS"][0], color=OI["verm"], ls="--", lw=1.3, label="Calibrated robustness score")
ax.set_xlabel("Specification (ranked by AUC)"); ax.set_ylabel("AUC"); ax.set_ylim(0.64, 0.96)
ax.legend(loc="upper left", handletextpad=0.4, borderaxespad=0.2); ax.margins(x=0.03)
fig.savefig(OUT / "fig1_auc_specs.png"); plt.close(fig)

# Fig 2: variance decomposition
order = ["role", "reporter", "reference", "adjust", "masking", "dedup", "interactions"]
names = dict(role="Drug role", reporter="Reporter type", reference="Reference group", adjust="Adjustment",
             masking="Masking", dedup="Deduplication", interactions="Interactions")
col = dict(role=OI["blue"], reporter=OI["orange"], reference=OI["verm"], adjust=OI["pink"],
           masking=OI["green"], dedup=OI["sky"], interactions="#BBBBBB")
shares = {}
for lab, v in [("Reference set\n(289 pairs)", vr), ("GLP-1 RA\n(8 events)", vc)]:
    m = v.groupby("dimension").share.mean(); shares[lab] = m / m.sum()
fig, ax = plt.subplots(figsize=(2.95, 2.5))
for i, (lab, m) in enumerate(shares.items()):
    left = 0
    for k in order:
        val = m.get(k, 0)
        if val <= 0:
            continue
        ax.barh(i, val, left=left, color=col[k], edgecolor="white", height=0.55, label=names[k])
        if val >= 0.09:
            ax.text(left + val / 2, i, f"{val*100:.0f}%", ha="center", va="center", fontsize=7,
                    color="white" if k in ("role", "reference") else "black")
        left += val
ax.set_yticks([0, 1]); ax.set_yticklabels(list(shares)); ax.invert_yaxis()
ax.set_xlim(0, 1); ax.xaxis.set_major_formatter(mt.PercentFormatter(1.0))
ax.set_xlabel("Share of variance in log ROR")
h, l = ax.get_legend_handles_labels(); u = dict(zip(l, h))
ax.legend([u[names[k]] for k in order], [names[k] for k in order], ncol=2, loc="upper center",
          bbox_to_anchor=(0.35, -0.3), handlelength=1, columnspacing=0.8)
fig.savefig(OUT / "fig2_variance.png"); plt.close(fig)

# Fig 3: false-positive rate vs sensitivity, before and after calibration
fig, ax = plt.subplots(figsize=(W1, 2.6))
for _, r in sp.iterrows():
    ax.plot([r.type1_raw, r.type1_cal], [r.sens_raw, r.sens_cal], color="#DDDDDD", lw=0.5, zorder=1)
ax.scatter(sp.type1_raw, sp.sens_raw, s=10, color=OI["orange"], label="Uncalibrated", zorder=2)
ax.scatter(sp.type1_cal, sp.sens_cal, s=10, color=OI["blue"], marker="s", label="Calibrated", zorder=2)
ax.axvline(0.05, color=OI["grey"], ls=":", lw=0.8)
ax.text(0.06, 0.93, "nominal 5%", fontsize=7, color=OI["grey"], transform=ax.get_xaxis_transform())
ax.set_xlim(0, 0.8); ax.set_ylim(0, 0.9)
ax.xaxis.set_major_formatter(mt.PercentFormatter(1.0, decimals=0))
ax.yaxis.set_major_formatter(mt.PercentFormatter(1.0, decimals=0))
ax.set_xlabel("False-positive rate (negative controls)"); ax.set_ylabel("Sensitivity (positive controls)")
ax.legend(loc="lower right")
fig.savefig(OUT / "fig3_tradeoff.png"); plt.close(fig)

# Fig 4: GLP-1 RA, share of specifications with a calibrated signal
o = ce.assign(k=ce.CRS - ce.CRS_protective).sort_values("k")
yy = np.arange(len(o))
fig, ax = plt.subplots(figsize=(2.85, 2.5))
ax.barh(yy, o.CRS, color=OI["verm"], height=0.6, label="ROR > 1")
ax.barh(yy, -o.CRS_protective, color=OI["blue"], height=0.6, hatch="////", edgecolor="white", label="ROR < 1")
ax.set_yticks(yy); ax.set_yticklabels(o.event)
ax.axvline(0, color="black", lw=0.7); ax.set_xlim(-1, 1); ax.set_xticks([-1, -0.5, 0, 0.5, 1])
ax.xaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{abs(v)*100:.0f}%"))
ax.set_xlabel("Specifications with calibrated p < 0.05")
ax.legend(loc="upper left", borderaxespad=0.1)
fig.savefig(OUT / "fig4_glp1_crs.png"); plt.close(fig)

# Fig 5: specification curves, suicidality and pancreatitis
ev = cs[~cs.is_nc.astype(bool)]
dims = ["reference", "reporter", "role", "adjust", "masking", "dedup"]
lev_name = {"database": "all reports", "comparator": "SGLT2i", "all": "all", "HCP": "HCP only",
            "PS": "PS", "PS+SS": "PS+SS", "PS+SS+I": "PS+SS+I", "crude": "crude", "MH": "MH",
            "none": "none", "masked": "masked", "caseid": "case ID", "twostage": "two-stage"}
fig = plt.figure(figsize=(W2, 5.0))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], hspace=0.06, wspace=0.1)
for j, e in enumerate(["Suicidality", "Pancreatitis"]):
    g = ev[(ev.event == e) & np.isfinite(ev.logror)].sort_values("logror").reset_index(drop=True)
    ax = fig.add_subplot(gs[0, j])
    lo, hi = np.exp(g.logror - 1.96 * g.se), np.exp(g.logror + 1.96 * g.se)
    ax.vlines(g.index, lo, hi, color="#C8C8C8", lw=0.6)
    harm = (g.p_cal < .05) & (g.logror > 0); prot = (g.p_cal < .05) & (g.logror < 0); ns = ~(harm | prot)
    h1 = ax.scatter(g.index[harm], np.exp(g.logror[harm]), s=6, color=OI["verm"], marker="o", zorder=3)
    h2 = ax.scatter(g.index[prot], np.exp(g.logror[prot]), s=6, color=OI["blue"], marker="s", zorder=3)
    h3 = ax.scatter(g.index[ns], np.exp(g.logror[ns]), s=6, color=OI["grey"], marker="^", zorder=3)
    ax.axhline(1, color="black", lw=0.7, ls=":"); ax.set_yscale("log")
    ticks = [0.1, 0.2, 0.5, 1, 2, 5] if e == "Suicidality" else [1, 2, 5, 10, 20, 50]
    ax.yaxis.set_major_locator(mt.FixedLocator(ticks)); ax.yaxis.set_minor_formatter(mt.NullFormatter())
    ax.yaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylim(min(ticks) * 0.9 if e == "Suicidality" else 0.9, max(hi.max(), 1) * 1.15)
    ax.set_xticks([]); ax.set_title(e)
    ax.text(-0.18, 1.02, "ab"[j], transform=ax.transAxes, fontweight="bold", fontsize=10)
    if j == 0:
        ax.set_ylabel("ROR (95% CI)")
    ax2 = fig.add_subplot(gs[1, j], sharex=ax); labs = []; y = 0
    for k in dims:
        for lev in sorted(g[k].unique()):
            on = (g[k] == lev).values
            ax2.scatter(g.index[on], np.full(on.sum(), y), s=2.2, color=col[k], marker="s", linewidths=0)
            labs.append(f"{names[k]}: {lev_name[lev]}"); y += 1
    ax2.set_yticks(range(len(labs))); ax2.set_yticklabels(labs if j == 0 else [], fontsize=7)
    ax2.set_ylim(len(labs) - 0.5, -0.5); ax2.tick_params(axis="y", length=0)
    ax2.set_xlabel("Specification (ranked by ROR)"); ax2.tick_params(axis="x", bottom=False, labelbottom=False)
    for side in ("left", "bottom"):
        ax2.spines[side].set_visible(False)
fig.legend([h1, h2, h3], ["Calibrated p < 0.05, ROR > 1", "Calibrated p < 0.05, ROR < 1", "Calibrated p ≥ 0.05"],
           loc="lower center", ncol=3, fontsize=7, bbox_to_anchor=(0.55, -0.02), handletextpad=0.3)
fig.subplots_adjust(bottom=0.12)
fig.savefig(OUT / "fig5_spec_curves.png"); plt.close(fig)
print(f"Saved 5 figures to {OUT}")
