#!/usr/bin/env python3
"""
Paper 2 - sequence models for litigation attribution (run after run 3).

Compares, on identical grouped folds (5-fold GroupKFold by drug, episodes up to 2022Q4)
and the same temporal test (episodes starting 2023Q1-2025Q2):
  1. Gradient boosting on the 29 occupation-free features (reference)
  2. 1D-CNN on each episode's raw quarterly count series (16 quarters: 4 before the
     episode start to 11 after; channels = log count, log expected, log ratio,
     log drug volume, episode mask, valid-quarter mask)
  3. Hybrid: the same 1D-CNN plus the 29 features
No input uses reporter occupation.  Output: sequence_models.csv with CV and test AUROC/AUPRC,
bootstrap 95% CI of test AUPRC, precision at 100, and paired bootstrap CI of the
AUPRC difference (gradient boosting minus method).

Usage:  python faers_sequence_models.py [--results DIR] [--epochs 10] [--out DIR]
DIR is the run-3 'surge_results' folder (it must contain series/ and tables/episodes.csv.gz).
"""
import argparse, glob, os, sys, time
import numpy as np, pandas as pd
from scipy import sparse

FEATURES = ["len_q", "log_peak_n", "log_peak_ratio", "peak_z", "log_excess", "rise", "fall",
            "us_share", "ctrymiss_share", "exp_share", "agemiss_share", "sexmiss_share", "evmiss_share",
            "template_share", "mean_npt", "mean_ndrug", "mean_loglag", "lag_missing",
            "d_us", "d_exp", "d_agemiss", "d_template", "d_npt", "d_loglag",
            "drug_concurrency", "event_concurrency", "pelt_ncp", "pelt_log_ratio", "log_pair_n"]
TRAIN_END_Q = (2022 - 2004) * 4 + 3   # 2022 Q4
SEED = 2026


def find_results(given):
    if given:
        return given
    for pat in ["/kaggle/working/surge_results", "/kaggle/input/**/surge_results", "./surge_results"]:
        for d in glob.glob(pat, recursive=True):
            if os.path.exists(os.path.join(d, "series", "Y_pair_quarter.npz")):
                return d
    sys.exit("Could not find surge_results/series. Upload the run-3 surge_results.zip as a Kaggle "
             "dataset (Add Input) or pass --results PATH.")


def expected_counts(Y, M, chunk=100_000):
    """Same trimmed pooled-rate expectation as faers_surge.py."""
    out = []
    for i in range(0, len(Y), chunk):
        y = Y[i:i + chunk].astype(float); m = M[i:i + chunk].astype(float)
        elig = m >= 1
        rate = np.where(elig, y / np.maximum(m, 1), -np.inf)
        ne = elig.sum(1)
        order = np.argsort(-rate, axis=1)
        rank = np.empty_like(order)
        np.put_along_axis(rank, order, np.arange(y.shape[1])[None, :].repeat(len(y), 0), 1)
        kept = elig & (rank >= np.floor(0.25 * ne).astype(int)[:, None])
        ys = (y * kept).sum(1); ms = (m * kept).sum(1)
        b = np.where(ms > 0, ys / np.maximum(ms, 1), 0)
        b = np.maximum(b, 0.5 / np.maximum(np.where(ms > 0, ms, m.sum(1)), 1))
        out.append((b[:, None] * m).astype(np.float32))
    return np.vstack(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=None)
    ap.add_argument("--out", default=".")
    ap.add_argument("--epochs", type=int, default=10)
    ap.add_argument("--quick", action="store_true", help="small test run")
    a = ap.parse_args()
    import torch, torch.nn as nn
    from sklearn.model_selection import GroupKFold
    from sklearn.metrics import roc_auc_score, average_precision_score
    from sklearn.preprocessing import QuantileTransformer
    from sklearn.ensemble import HistGradientBoostingClassifier
    t0 = time.time(); torch.manual_seed(SEED); np.random.seed(SEED)
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    R = find_results(a.results); print("results folder:", R, "| device:", dev, flush=True)

    ep = pd.read_csv(os.path.join(R, "tables", "episodes.csv.gz"))
    pr = pd.read_csv(os.path.join(R, "series", "pairs.csv.gz"))
    Y = sparse.load_npz(os.path.join(R, "series", "Y_pair_quarter.npz")).toarray().astype(np.float32)
    rq = np.load(os.path.join(R, "series", "root_quarter_totals.npz"))["root_q"].astype(np.float32)
    T = Y.shape[1]
    M = rq[pr["root"].values][:, :T] - Y
    E = expected_counts(Y, M)
    if a.quick:
        ep = ep.sample(30000, random_state=SEED).reset_index(drop=True)
    print(f"episodes {len(ep):,}; series {Y.shape}; {time.time() - t0:.0f} s", flush=True)

    K0, K = 4, 16
    P = ep["pair"].values; S = ep["start"].values; En = ep["end"].values
    idx = S[:, None] - K0 + np.arange(K)[None, :]
    valid = (idx >= 0) & (idx < T); ic = np.clip(idx, 0, T - 1)
    y_ = Y[P[:, None], ic]; e_ = E[P[:, None], ic]; m_ = M[P[:, None], ic]
    mask = ((idx >= S[:, None]) & (idx <= En[:, None])).astype(np.float32)
    Xs = np.stack([np.log1p(y_), np.log1p(e_), np.log((y_ + 1) / (e_ + 1)), np.log1p(m_),
                   mask, valid.astype(np.float32)], 1)
    Xs[:, :4] *= valid[:, None, :]
    Xs = Xs.astype(np.float32); del Y, M, E
    yv = ep["label"].values.astype(np.float32); grp = ep["drug"].values
    Xt = ep[FEATURES].astype(float).values
    tr = S <= TRAIN_END_Q; te = ~tr
    itrain = np.where(tr)[0]; itest = np.where(te)[0]
    print(f"train {len(itrain):,} (pos {int(yv[tr].sum())}); test {len(itest):,} (pos {int(yv[te].sum())})", flush=True)

    class Net(nn.Module):
        def __init__(s, ntab=0):
            super().__init__()
            s.conv = nn.Sequential(nn.Conv1d(6, 32, 3, padding=1), nn.BatchNorm1d(32), nn.ReLU(),
                                   nn.Conv1d(32, 64, 3, padding=1), nn.BatchNorm1d(64), nn.ReLU(),
                                   nn.Conv1d(64, 64, 3, padding=2, dilation=2), nn.BatchNorm1d(64), nn.ReLU())
            s.ntab = ntab
            if ntab:
                s.tab = nn.Sequential(nn.Linear(ntab, 64), nn.ReLU(), nn.Dropout(0.2))
            s.head = nn.Sequential(nn.Linear(128 + (64 if ntab else 0), 64), nn.ReLU(), nn.Dropout(0.2), nn.Linear(64, 1))

        def forward(s, xs, xt=None):
            h = s.conv(xs); h = torch.cat([h.mean(2), h.amax(2)], 1)
            if s.ntab:
                h = torch.cat([h, s.tab(xt)], 1)
            return s.head(h).squeeze(1)

    def fit_nn(itr, ite, use_tab):
        torch.manual_seed(SEED)
        xs_tr = torch.tensor(Xs[itr]).to(dev); xs_te = torch.tensor(Xs[ite]).to(dev)
        ytr = torch.tensor(yv[itr]).to(dev)
        if use_tab:
            qt = QuantileTransformer(output_distribution="normal", n_quantiles=1000, subsample=200000, random_state=0)
            xt_tr = torch.tensor(np.nan_to_num(qt.fit_transform(Xt[itr]), nan=0.0), dtype=torch.float32).to(dev)
            xt_te = torch.tensor(np.nan_to_num(qt.transform(Xt[ite]), nan=0.0), dtype=torch.float32).to(dev)
        net = Net(len(FEATURES) if use_tab else 0).to(dev)
        opt = torch.optim.AdamW(net.parameters(), 1e-3, weight_decay=1e-4)
        pw = torch.tensor((1 - yv[itr].mean()) / yv[itr].mean(), device=dev)
        lossf = nn.BCEWithLogitsLoss(pos_weight=pw); n = len(itr)
        for _ in range(a.epochs):
            net.train(); perm = torch.randperm(n, device=dev)
            for i in range(0, n, 1024):
                j = perm[i:i + 1024]; opt.zero_grad()
                lossf(net(xs_tr[j], xt_tr[j] if use_tab else None), ytr[j]).backward(); opt.step()
        net.eval(); ps = []
        with torch.no_grad():
            for i in range(0, len(ite), 8192):
                ps.append(torch.sigmoid(net(xs_te[i:i + 8192], xt_te[i:i + 8192] if use_tab else None)).cpu().numpy())
        return np.concatenate(ps)

    def fit_gb(itr, ite):
        m = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=31,
                                           l2_regularization=1.0, class_weight="balanced", random_state=0)
        m.fit(Xt[itr], yv[itr]); return m.predict_proba(Xt[ite])[:, 1]

    folds = list(GroupKFold(5).split(itrain, groups=grp[itrain]))
    methods = [("Gradient boosting, 29 features (same folds)", fit_gb),
               ("1D-CNN on quarterly count series", lambda i, j: fit_nn(i, j, False)),
               ("Hybrid: 1D-CNN series + 29 features", lambda i, j: fit_nn(i, j, True))]
    preds = {}
    for name, fn in methods:
        oof = np.zeros(len(itrain))
        for k, (i, j) in enumerate(folds):
            oof[j] = fn(itrain[i], itrain[j])
        pt = fn(itrain, itest); preds[name] = (oof, pt)
        print(f"{name}: CV AUPRC {average_precision_score(yv[itrain], oof):.3f}, test AUPRC "
              f"{average_precision_score(yv[itest], pt):.3f} ({time.time() - t0:.0f} s)", flush=True)

    rng = np.random.default_rng(1); yt = yv[itest]
    bs = [rng.integers(0, len(itest), len(itest)) for _ in range(1000)]
    ref = preds[methods[0][0]][1]
    rows = []
    for name, (oof, pt) in preds.items():
        aps = np.array([average_precision_score(yt[i], pt[i]) for i in bs])
        d = None if name == methods[0][0] else np.array(
            [average_precision_score(yt[i], ref[i]) - average_precision_score(yt[i], pt[i]) for i in bs])
        rows.append(dict(method=name, cv_auroc=roc_auc_score(yv[itrain], oof), cv_auprc=average_precision_score(yv[itrain], oof),
                         test_auroc=roc_auc_score(yt, pt), test_auprc=average_precision_score(yt, pt),
                         test_auprc_lo=np.percentile(aps, 2.5), test_auprc_hi=np.percentile(aps, 97.5),
                         test_p_at_100=float(yt[np.argsort(-pt)[:100]].mean()),
                         gb_minus_lo=np.nan if d is None else np.percentile(d, 2.5),
                         gb_minus_hi=np.nan if d is None else np.percentile(d, 97.5)))
    res = pd.DataFrame(rows)
    os.makedirs(a.out, exist_ok=True)
    res.to_csv(os.path.join(a.out, "sequence_models.csv"), index=False)
    print(res.round(3).to_string(index=False)); print(f"total {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
