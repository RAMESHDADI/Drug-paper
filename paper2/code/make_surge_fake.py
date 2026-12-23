"""Synthetic FAERS-shaped data with planted litigation (lawyer, templated) and media (consumer)
surges. Writes the parsed-dataset CSVs (2004Q1-2023Q4) and FDA-style quarterly ASCII files
(2023Q3-2025Q2, overlapping 2023 to test cross-source deduplication)."""
import os
import sys
import numpy as np
import pandas as pd

rng = np.random.default_rng(11)
out = sys.argv[1]
main_dir, new_dir = os.path.join(out, "main"), os.path.join(out, "newq", "ASCII")
os.makedirs(main_dir, exist_ok=True); os.makedirs(new_dir, exist_ok=True)

T = 86                                   # 2004Q1 .. 2025Q2
drugs = [f"DRUGX{i:03d}" for i in range(150)] + ["RIVAROXABAN", "RANITIDINE", "PIOGLITAZONE",
                                                   "SEMAGLUTIDE", "ARIPIPRAZOLE", "OMEPRAZOLE"]
pts = [f"EVENT{i:03d}" for i in range(120)] + ["GASTROINTESTINAL HAEMORRHAGE", "GASTRIC CANCER",
                                                "BLADDER CANCER", "GASTROPARESIS", "GAMBLING",
                                                "CHRONIC KIDNEY DISEASE", "NAUSEA"]
D, P = len(drugs), len(pts)
pop = rng.dirichlet(np.ones(D) * 0.7)
ptp = rng.dirichlet(np.ones(P) * 0.6)
# background reports per quarter grows over time
base_q = (2000 + 120 * np.arange(T)).astype(int)
rows = []          # (q, drug, pts list, occ, templated, country)


def add_reports(n, q, drug_idx, pt_lists, occ, templ=False, ctry="US"):
    for k in range(n):
        rows.append((q, drug_idx[k] if hasattr(drug_idx, "__len__") else drug_idx,
                     pt_lists[k] if isinstance(pt_lists, list) else pt_lists, occ, templ, ctry))


for q in range(T):
    n = base_q[q]
    dsel = rng.choice(D, n, p=pop)
    npt = rng.integers(1, 4, n)
    occ = rng.choice(["MD", "CN", "PH", "OT", "LW"], n, p=[.3, .45, .1, .145, .005])
    ctry = rng.choice(["US", "GB", "JP", "FR", ""], n, p=[.6, .1, .1, .1, .1])
    for i in range(n):
        rows.append((q, dsel[i], list(rng.choice(P, npt[i], replace=False, p=ptp)), occ[i], False, ctry[i]))

dname = {d: i for i, d in enumerate(drugs)}; pname = {p: i for i, p in enumerate(pts)}
planted = []
# litigation surges: (drug, pt, start q, length, peak reports/quarter)
lit = [("RIVAROXABAN", "GASTROINTESTINAL HAEMORRHAGE", 44, 6, 150),
       ("RANITIDINE", "GASTRIC CANCER", 64, 8, 300),
       ("PIOGLITAZONE", "BLADDER CANCER", 30, 5, 120),
       ("SEMAGLUTIDE", "GASTROPARESIS", 80, 5, 200),         # in the newer quarters
       ("OMEPRAZOLE", "CHRONIC KIDNEY DISEASE", 54, 6, 160)]
for i in range(25):                                           # anonymous litigation surges
    lit.append((drugs[rng.integers(0, 150)], pts[rng.integers(0, 120)], int(rng.integers(8, 82)),
                int(rng.integers(2, 6)), int(rng.integers(40, 160))))
for d, p, s, L, pk in lit:
    for j in range(L):
        q = s + j
        if q >= T:
            break
        n = int(pk * np.exp(-0.5 * ((j - L / 2) / (L / 3)) ** 2)) + 10
        add_reports(n, q, dname[d], [[pname[p]]] * n, "LW", templ=True, ctry="US")
    planted.append((d, p, s, "litigation"))
# media (consumer) surges
for i in range(35):
    d, p = rng.integers(0, D), rng.integers(0, P)
    s, L, pk = int(rng.integers(8, 82)), int(rng.integers(2, 5)), int(rng.integers(40, 150))
    for j in range(L):
        q = s + j
        if q >= T:
            break
        n = int(pk * np.exp(-0.5 * ((j - L / 2) / (L / 3)) ** 2)) + 10
        pl = [[p] + list(rng.choice(P, rng.integers(0, 3), p=ptp)) for _ in range(n)]
        add_reports(n, q, d, pl, rng.choice(["CN", "MD"], p=[.8, .2]), templ=False,
                    ctry=rng.choice(["US", "GB", "CA"]))
    planted.append((drugs[d], pts[p], s, "media"))
pd.DataFrame(planted, columns=["drug", "event", "start_q", "kind"]).to_csv(os.path.join(out, "planted.csv"), index=False)

N = len(rows)
q = np.array([r[0] for r in rows]); dr = np.array([r[1] for r in rows])
occ = np.array([r[3] for r in rows]); templ = np.array([r[4] for r in rows]); ctry = np.array([r[5] for r in rows])
pid = np.arange(N) * 10 + 7
caseid = pid // 10
year, quarter = 2004 + q // 4, q % 4
month = 3 * quarter + rng.integers(1, 4, N)
day = rng.integers(1, 28, N)
init = year * 10000 + month * 100 + day
lagd = np.where(templ, rng.integers(400, 2500, N), rng.integers(5, 200, N))
ev = pd.to_datetime(pd.DataFrame({"year": year, "month": month, "day": day})) - pd.to_timedelta(lagd, "D")
event_dt = np.where(templ & (rng.random(N) < 0.6), "", ev.dt.strftime("%Y%m%d"))
age = np.where(templ & (rng.random(N) < 0.5), np.nan, rng.normal(55, 15, N).round())
sex = rng.choice(["F", "M", ""], N, p=[.55, .43, .02])
rept = np.where(templ, rng.choice(["EXP", "PER"], N, p=[.9, .1]), rng.choice(["EXP", "PER", "DIR"], N, p=[.5, .3, .2]))
demo = pd.DataFrame(dict(primaryid=pid, caseid=caseid, caseversion=1, init_fda_dt=init, fda_dt=init,
                         event_dt=event_dt, age=age, age_cod="YR", sex=sex, occp_cod=occ,
                         reporter_country=ctry, rept_cod=rept))
# a few follow-up versions (same case, new primaryid) to exercise case deduplication
fu = rng.choice(N, N // 50, replace=False)
f = demo.iloc[fu].copy(); f["primaryid"] = f["primaryid"] + 1; f["caseversion"] = 2
demo = pd.concat([demo, f], ignore_index=True)
drug = pd.DataFrame(dict(primaryid=pid, caseid=caseid, drug_seq=1, role_cod="PS",
                         drugname=np.array(drugs, dtype=object)[dr], prod_ai=np.array(drugs, dtype=object)[dr]))
conc = rng.integers(0, 150, N)
drug2 = pd.DataFrame(dict(primaryid=pid, caseid=caseid, drug_seq=2, role_cod="C",
                          drugname=np.array(drugs, dtype=object)[conc], prod_ai=""))
drug = pd.concat([drug, drug2], ignore_index=True)
fd = drug[drug.primaryid.isin(f.primaryid - 1)].copy(); fd["primaryid"] += 1
drug = pd.concat([drug, fd], ignore_index=True)
reac = pd.DataFrame([(pid[i], caseid[i], pts[p]) for i, r in enumerate(rows) for p in set(r[2])],
                    columns=["primaryid", "caseid", "pt"])
fr = reac[reac.primaryid.isin(f.primaryid - 1)].copy(); fr["primaryid"] += 1
reac = pd.concat([reac, fr], ignore_index=True)

ym = demo["init_fda_dt"] // 10000
mq = (demo["init_fda_dt"] // 100) % 100
qq = (ym - 2004) * 4 + (mq - 1) // 3
main_ids = demo.primaryid[qq < 80]                     # 2004Q1..2023Q4 in the parsed dataset
new_ids = demo.primaryid[qq >= 78]                     # 2023Q3..2025Q2 as FDA quarterly files (overlap)
demo[demo.primaryid.isin(main_ids)].to_csv(os.path.join(main_dir, "DEMOGRAPHIC.csv"), index=False)
drug[drug.primaryid.isin(main_ids)].to_csv(os.path.join(main_dir, "DRUG.csv"), index=False)
reac[reac.primaryid.isin(main_ids)].to_csv(os.path.join(main_dir, "REACTION.csv"), index=False)
dq = demo[demo.primaryid.isin(new_ids)].copy()
dq["qlab"] = [f"{(int(y) - 2000):02d}Q{int(m - 1) // 3 + 1}" for y, m in zip(dq.init_fda_dt // 10000, (dq.init_fda_dt // 100) % 100)]
for lab, g in dq.groupby("qlab"):
    ids = set(g.primaryid)
    gg = g.drop(columns="qlab").assign(i_f_code="I", mfr_sndr="X", age_grp="")
    gg.to_csv(os.path.join(new_dir, f"DEMO{lab}.txt"), sep="$", index=False)
    drug[drug.primaryid.isin(ids)].assign(val_vbm=1).to_csv(os.path.join(new_dir, f"DRUG{lab}.txt"), sep="$", index=False)
    reac[reac.primaryid.isin(ids)].assign(drug_rec_act="").to_csv(os.path.join(new_dir, f"REAC{lab}.txt"), sep="$", index=False)
print(f"{N:,} reports; planted {len(planted)} surges; files in {out}")
