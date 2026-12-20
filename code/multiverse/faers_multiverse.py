#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
MV-CAL: multiverse disproportionality analysis with specification-specific empirical
calibration, benchmarked on a ground-truth reference set (CPU only)
=====================================================================================

Research question (methods paper):
  How much do FAERS disproportionality results depend on defensible analytic choices,
  which choices matter most, and does a calibrated multiverse summary detect true
  adverse drug reactions better than the single analysis that papers usually report?

Method (four parts):
  1. MULTIVERSE. Every drug-event pair is analysed under a full factorial of analytic
     choices: deduplication (none / caseid / two-stage) x drug role (PS / PS+SS /
     PS+SS+interacting) x reporter (all / healthcare professionals) x masking
     (none / remove reports with the top masking drugs) x adjustment (crude ROR /
     Mantel-Haenszel ROR stratified by sex, age group and report period) = 72
     specifications. The GLP-1 case study adds the reference group (all reports /
     active comparator SGLT2i) = 144 specifications.
  2. DECOMPOSITION. For each pair, the variance of log ROR across the factorial is split
     into the share explained by each analytic choice (balanced-design sums of squares).
  3. CALIBRATION. For each specification separately, an empirical null distribution of
     systematic error is fitted to negative-control pairs (log ROR ~ N(mu, sigma^2 + se^2),
     maximum likelihood); calibrated p-values follow Schuemie et al. (Stat Med 2014).
     Negative controls are scored leave-one-out to avoid optimism.
  4. BENCHMARK. On the OMOP reference set (Ryan et al., Drug Saf 2013; 165 positive and
     234 negative drug-outcome pairs) each specification and each multiverse summary is
     scored by AUC, sensitivity, specificity and type I error, with bootstrap CIs.
     Summaries: calibrated robustness score (CRS) = share of specifications with a
     calibrated p < 0.05 in the harmful direction; median calibrated z.

Usage on Kaggle (attach the FAERS dataset, Internet ON for the reference-set download):
    !python faers_multiverse.py                       # builds cache (~35 min), runs all
    !python faers_multiverse.py --reference omop.csv  # use a reference CSV you saved
Second run reuses the cache (/kaggle/working/mv_cache) and takes minutes.

Reference set: by default downloaded from the OHDSI MethodEvaluation repository
(data/omopReferenceSet.rda, read with pyreadr, which parses data only and runs no code).
Or export it yourself in an R cell:
    load(url("https://raw.githubusercontent.com/OHDSI/MethodEvaluation/main/data/omopReferenceSet.rda"))
    write.csv(omopReferenceSet, "/kaggle/working/omop.csv", row.names = FALSE)
Any CSV with columns for drug name, outcome name and ground truth (1/0) works.
"""

import argparse
import json
import os
import re
import sqlite3
import sys
import time
import warnings
from itertools import product

import numpy as np
import pandas as pd
from scipy import stats, optimize

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

warnings.filterwarnings("ignore")
pd.options.mode.chained_assignment = None

# =============================================================================
# CONFIGURATION
# =============================================================================
DEFAULT_BASE = "/kaggle/input/datasets/rangan25102/faers-parsed"
DEFAULT_OUT = "/kaggle/working/mv_results"
DEFAULT_CACHE = "/kaggle/working/mv_cache"
REFSET_URL = "https://raw.githubusercontent.com/OHDSI/MethodEvaluation/main/data/omopReferenceSet.rda"
CHUNK = 2_000_000
MIN_EXPOSED = 3            # pairs with fewer exposed cases in the default spec are skipped
N_MASK = 5                 # masking drugs removed per event
N_BOOT = 1000              # bootstrap resamples for AUC CIs
SEED = 2026
HCP_CODES = {"MD", "PH", "OT", "HP", "RN", "1", "2", "3"}
ROLE_CODE = {"PS": 1, "SS": 2, "C": 3, "I": 4}

# Outcome definitions for the OMOP reference set (MedDRA PTs, upper case).
# Matched to the reference set's outcome names by keyword. Check against your MedDRA
# version / SMQs and report the lists in the supplement.
OMOP_OUTCOMES = {
    "liver": ["DRUG-INDUCED LIVER INJURY", "HEPATOTOXICITY", "LIVER INJURY", "HEPATITIS ACUTE",
              "ACUTE HEPATIC FAILURE", "HEPATIC FAILURE", "HEPATOCELLULAR INJURY",
              "HEPATITIS FULMINANT", "HEPATITIS TOXIC", "JAUNDICE CHOLESTATIC",
              "MIXED LIVER INJURY", "CHOLESTATIC LIVER INJURY"],
    "kidney": ["ACUTE KIDNEY INJURY", "RENAL FAILURE ACUTE", "RENAL FAILURE", "RENAL INJURY",
               "NEPHROPATHY TOXIC", "RENAL TUBULAR NECROSIS", "ACUTE PRERENAL FAILURE"],
    "mi": ["ACUTE MYOCARDIAL INFARCTION", "MYOCARDIAL INFARCTION"],
    "gib": ["UPPER GASTROINTESTINAL HAEMORRHAGE", "GASTROINTESTINAL HAEMORRHAGE",
            "GASTRIC ULCER HAEMORRHAGE", "DUODENAL ULCER HAEMORRHAGE", "HAEMATEMESIS", "MELAENA",
            "PEPTIC ULCER HAEMORRHAGE", "GASTRIC HAEMORRHAGE"],
}
OUTCOME_KEYWORDS = {"liver": ["LIVER", "HEPAT"], "kidney": ["KIDNEY", "RENAL"],
                    "mi": ["MYOCARDIAL", "INFARCT"], "gib": ["GASTRO", "GI ", "BLEED", "HEMORRHAGE", "HAEMORRHAGE"]}

# Case study: GLP-1 RA, active comparator SGLT2i
GLP1_NAMES = ["SEMAGLUTIDE", "OZEMPIC", "WEGOVY", "RYBELSUS", "LIRAGLUTIDE", "VICTOZA", "SAXENDA",
              "XULTOPHY", "DULAGLUTIDE", "TRULICITY", "EXENATIDE", "BYETTA", "BYDUREON",
              "LIXISENATIDE", "ADLYXIN", "LYXUMIA", "SOLIQUA", "SULIQUA", "ALBIGLUTIDE", "TANZEUM",
              "EPERZAN", "TIRZEPATIDE", "MOUNJARO", "ZEPBOUND"]
SGLT2_NAMES = ["EMPAGLIFLOZIN", "JARDIANCE", "SYNJARDY", "GLYXAMBI", "TRIJARDY", "DAPAGLIFLOZIN",
               "FARXIGA", "FORXIGA", "XIGDUO", "QTERN", "QTERNMET", "CANAGLIFLOZIN", "INVOKANA",
               "INVOKAMET", "ERTUGLIFLOZIN", "STEGLATRO", "SEGLUROMET", "STEGLUJAN", "BEXAGLIFLOZIN",
               "BRENZAVVY", "SOTAGLIFLOZIN", "INPEFA"]
CASE_EVENTS = {
    "Pancreatitis": ["PANCREATITIS", "PANCREATITIS ACUTE", "PANCREATITIS NECROTISING",
                     "PANCREATITIS HAEMORRHAGIC", "OEDEMATOUS PANCREATITIS"],
    "GI obstruction": ["GASTROPARESIS", "DIABETIC GASTROPARESIS", "GASTROINTESTINAL HYPOMOTILITY",
                       "ILEUS", "ILEUS PARALYTIC", "MECHANICAL ILEUS", "INTESTINAL OBSTRUCTION",
                       "SMALL INTESTINAL OBSTRUCTION", "OBSTRUCTION GASTRIC", "IMPAIRED GASTRIC EMPTYING"],
    "Suicidality": ["SUICIDAL IDEATION", "SUICIDE ATTEMPT", "COMPLETED SUICIDE", "SUICIDAL BEHAVIOUR",
                    "INTENTIONAL SELF-INJURY"],
    "Optic neuropathy": ["OPTIC ISCHAEMIC NEUROPATHY", "NON-ARTERITIC ANTERIOR ISCHAEMIC OPTIC NEUROPATHY",
                         "ISCHAEMIC OPTIC NEUROPATHY"],
    "Nausea/vomiting": ["NAUSEA", "VOMITING"],
    "Gallbladder": ["CHOLELITHIASIS", "CHOLECYSTITIS", "CHOLECYSTITIS ACUTE", "CHOLECYSTITIS CHRONIC",
                    "BILIARY COLIC", "GALLBLADDER DISORDER"],
    "DKA": ["DIABETIC KETOACIDOSIS", "EUGLYCAEMIC DIABETIC KETOACIDOSIS", "KETOACIDOSIS"],
    "Genital mycotic": ["GENITAL INFECTION FUNGAL", "VULVOVAGINAL CANDIDIASIS",
                        "VULVOVAGINAL MYCOTIC INFECTION", "BALANITIS CANDIDA", "GENITAL CANDIDIASIS"],
}
# Negative-control OUTCOMES for the GLP-1 vs SGLT2i comparison (used to calibrate the
# active-comparator specifications). CANDIDATES ONLY: events with no expected causal link
# to either class. Before publication, have them reviewed clinically and against both
# classes' labels and literature, and report the final list. Each is its own control.
GLP1_NEGATIVE_CONTROL_PTS = [
    "INGROWING NAIL", "OTITIS EXTERNA", "CONTACT DERMATITIS", "TOOTH FRACTURE", "LIGAMENT SPRAIN",
    "ROTATOR CUFF SYNDROME", "CARPAL TUNNEL SYNDROME", "PLANTAR FASCIITIS", "SEASONAL ALLERGY",
    "CONJUNCTIVITIS ALLERGIC", "TINEA PEDIS", "LACERATION", "SUNBURN", "HORDEOLUM",
    "MUSCLE STRAIN", "TENDONITIS", "BURSITIS", "DENTAL CARIES", "ONYCHOMYCOSIS", "EPICONDYLITIS",
]

LOG_LINES = []


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    LOG_LINES.append(line)


ALIASES = {
    "pid": ["primaryid", "primary_id", "safetyreportid", "report_id", "isr"],
    "caseid": ["caseid", "case_id", "case_num", "case"],
    "cver": ["caseversion", "case_version"],
    "fda_dt": ["fda_dt", "init_fda_dt", "receivedate", "rept_dt", "fda_date"],
    "event_dt": ["event_dt", "event_date"],
    "age": ["age", "patientonsetage"],
    "age_cod": ["age_cod", "patientonsetageunit", "age_unit"],
    "sex": ["sex", "gndr_cod", "patientsex"],
    "occp": ["occp_cod", "qualification", "reporter_qualification"],
    "country": ["reporter_country", "occr_country", "occurcountry", "primarysourcecountry"],
    "seq": ["drug_seq", "drugseq", "drug_seq_num"],
    "role": ["role_cod", "drugcharacterization", "role"],
    "drugname": ["drugname", "medicinalproduct", "drug_name"],
    "prod_ai": ["prod_ai", "activesubstancename", "active_ingredient"],
    "pt": ["pt", "reactionmeddrapt", "reaction", "pt_name"],
    "outc": ["outc_cod", "outc_code", "outcome"],
    "indi_seq": ["indi_drug_seq", "drug_seq"],
    "indi_pt": ["indi_pt", "drugindication", "indication"],
    "ther_seq": ["dsg_drug_seq", "drug_seq"],
    "start_dt": ["start_dt", "drugstartdate"],
}
TABLE_NAMES = {
    "demo": ["DEMOGRAPHIC", "DEMO"],
    "drug": ["DRUG"],
    "reac": ["REACTION", "REAC"],
    "outc": ["OUTCOME", "OUTC"],
    "indi": ["INDICATION", "INDI"],
    "ther": ["THERAPY", "THER"],
}

# Okabe-Ito colour-blind-safe colours
C_GLP1, C_SGLT2 = "#0072B2", "#E69F00"
C_BLACK, C_GREEN, C_GREY = "#000000", "#009E73", "#6B6B6B"



class Source:
    def __init__(self, base, sqlite_path=None):
        self.files = {}
        # Search the given folder AND all its subfolders. If it does not exist or holds no
        # FAERS tables, search every attached Kaggle dataset under /kaggle/input instead.
        roots = [base] if os.path.isdir(base) else []
        if not os.path.isdir(base):
            log(f"NOTE: folder {base} does not exist - searching /kaggle/input for FAERS files")
        roots.append("/kaggle/input")
        wanted = {n + ext for names in TABLE_NAMES.values() for n in names
                  for ext in (".CSV", ".TXT", ".CSV.GZ", ".TXT.GZ")}
        for root in roots:
            if not os.path.isdir(root):
                continue
            for dirpath, _, fnames in os.walk(root):
                for f in fnames:
                    up = f.upper()
                    if (up in wanted or up.endswith((".SQLITE", ".DB", ".SQLITE3"))) and up not in self.files:
                        self.files[up] = os.path.join(dirpath, f)
            if any(k in self.files for k in wanted):
                break
        found_dirs = sorted({os.path.dirname(p) for p in self.files.values()})
        self.base = found_dirs[0] if found_dirs else base
        if not self.files:
            log("No FAERS files found. Folders under /kaggle/input:")
            if os.path.isdir("/kaggle/input"):
                for dirpath, dirs, fnames in os.walk("/kaggle/input"):
                    depth = dirpath.count(os.sep) - "/kaggle/input".count(os.sep)
                    if depth <= 3:
                        log(f"  {dirpath}  ({len(fnames)} files: {fnames[:8]})")
            else:
                log("  /kaggle/input does not exist - is the dataset attached to this notebook?")
        self.sqlite = None
        cand = sqlite_path or next((p for k, p in self.files.items()
                                    if k.endswith((".SQLITE", ".DB", ".SQLITE3"))), None)
        if cand and os.path.exists(cand):
            self.sqlite = cand
            con = sqlite3.connect(cand)
            self.sql_tables = pd.read_sql("SELECT name FROM sqlite_master WHERE type='table'",
                                          con)["name"].tolist()
            con.close()
        else:
            self.sql_tables = []

    def _csv_path(self, key):
        for name in TABLE_NAMES[key]:
            for ext in (".CSV", ".TXT", ".CSV.GZ", ".TXT.GZ"):
                if name + ext in self.files:
                    return self.files[name + ext]
        return None

    def _sql_table(self, key):
        upper = {t.upper(): t for t in self.sql_tables}
        for name in TABLE_NAMES[key]:
            if name in upper:
                return upper[name]
        return None

    @staticmethod
    def _sniff(path):
        import gzip
        op = gzip.open if path.lower().endswith(".gz") else open
        with op(path, "rt", encoding="utf-8", errors="replace") as fh:
            first = fh.readline()
        counts = {s: first.count(s) for s in [",", "$", "|", "\t", ";"]}
        return max(counts, key=counts.get)

    @staticmethod
    def _map_columns(cols, wanted):
        """key -> list of ALL matching columns, in alias order (they are coalesced later).
        Needed because legacy AERS (2004-2012) and FAERS (2012+) rows sit in the same files
        with different column names (ISR vs PRIMARYID, CASE_NUM vs CASEID, GNDR_COD vs SEX)."""
        low = {c.lower().strip(): c for c in cols}
        out = {}
        for k in wanted:
            hits = [low[a] for a in ALIASES[k] if a in low]
            if hits:
                out[k] = hits
        return out

    @staticmethod
    def _coalesce(ch, cmap):
        res = pd.DataFrame(index=ch.index)
        for k, cols in cmap.items():
            v = None
            for c in cols:
                col = ch[c]
                col = col.where(col.astype(str).str.strip().ne("") & col.notna(), None)
                if k == "pid" and c.lower() == "isr":
                    # legacy AERS id: offset so it can never collide with a FAERS primaryid
                    num = pd.to_numeric(col, errors="coerce") + LEGACY_OFFSET
                    col = num.map(lambda x: None if pd.isna(x) else str(int(x)))
                v = col if v is None else v.where(v.notna(), col)
            res[k] = v
        return res

    def has(self, key):
        return self._csv_path(key) is not None or self._sql_table(key) is not None

    def columns(self, key):
        p = self._csv_path(key)
        if p:
            sep = self._sniff(p)
            q = 3 if sep == "$" else 0
            return list(pd.read_csv(p, sep=sep, nrows=0, quoting=q,
                                    encoding_errors="replace").columns)
        t = self._sql_table(key)
        con = sqlite3.connect(self.sqlite)
        cols = pd.read_sql(f"PRAGMA table_info('{t}')", con)["name"].tolist()
        con.close()
        return cols

    def iter(self, key, wanted, required):
        """Yield chunks with standardised column names (all strings)."""
        cols = self.columns(key)
        cmap = self._map_columns(cols, wanted)
        missing = [k for k in required if k not in cmap]
        if missing:
            raise SystemExit(
                f"\n[SCHEMA] Table '{key}' is missing required columns {missing}.\n"
                f"Columns found: {cols}\n"
                f"Add the right name to ALIASES at the top of the script and re-run.\n")
        usecols = sorted({c for cs in cmap.values() for c in cs})
        p = self._csv_path(key)
        if p:
            sep = self._sniff(p)
            q = 3 if sep == "$" else 0
            reader = pd.read_csv(p, sep=sep, usecols=usecols, dtype=str,
                                 chunksize=CHUNK, quoting=q, on_bad_lines="skip",
                                 encoding_errors="replace", low_memory=False)
            for ch in reader:
                yield self._coalesce(ch, cmap)
        else:
            t = self._sql_table(key)
            con = sqlite3.connect(self.sqlite)
            sel = ", ".join(f'"{c}"' for c in usecols)
            for ch in pd.read_sql_query(f'SELECT {sel} FROM "{t}"', con, chunksize=CHUNK):
                for c in ch.columns:
                    ch[c] = ch[c].astype("string").astype(object)
                yield self._coalesce(ch, cmap)
            con.close()
        return

    def describe(self):
        log(f"Data folder: {self.base}")
        log(f"SQLite: {self.sqlite or 'not found'}")
        for key in TABLE_NAMES:
            src = self._csv_path(key) or (f"sqlite:{self._sql_table(key)}"
                                          if self._sql_table(key) else None)
            if src:
                log(f"  {key:5s} <- {os.path.basename(str(src))}  columns: {self.columns(key)}")
            else:
                log(f"  {key:5s} <- NOT FOUND")


# =============================================================================
# SMALL HELPERS
# =============================================================================
MASK40 = (1 << 40) - 1
LEGACY_OFFSET = 10 ** 12  # added to legacy AERS ISR numbers


def to_int_id(s):
    v = pd.to_numeric(s, errors="coerce")
    return v


def norm_date(s):
    s = s.fillna("").astype(str).str.replace(r"\.0$", "", regex=True)
    s = s.str.replace(r"[^0-9]", "", regex=True).str[:8]
    return s


def str_hash40(s):
    h = pd.util.hash_pandas_object(s.fillna(""), index=False).values
    return (h & np.uint64(MASK40)).astype(np.int64)


def age_years(age, unit):
    a = pd.to_numeric(age, errors="coerce")
    u = unit.fillna("YR").astype(str).str.upper().str.strip()
    f = pd.Series(1.0, index=a.index)
    f[u.isin(["YR", "801", "Y"])] = 1.0
    f[u.isin(["MON", "802", "M"])] = 1 / 12
    f[u.isin(["WK", "803", "W"])] = 1 / 52
    f[u.isin(["DY", "804", "D"])] = 1 / 365.25
    f[u.isin(["HR", "805", "H"])] = 1 / 8766
    f[u.isin(["DEC", "800"])] = 10.0
    y = a * f
    y[(y < 0) | (y > 120)] = np.nan
    return y


def build_regex(names):
    return r"\b(?:" + "|".join(re.escape(n) for n in names) + r")\b"



# =============================================================================
# 1. CACHE: compact arrays for all reports, all drugs, all reactions
# =============================================================================
def build_cache(base, cache_dir, sqlite_path=None):
    os.makedirs(cache_dir, exist_ok=True)
    src = Source(base, sqlite_path)
    src.describe()
    for k in ("demo", "drug", "reac"):
        if not src.has(k):
            raise SystemExit(f"Required table '{k}' not found under {base} or /kaggle/input")

    log("Cache 1/4: DEMOGRAPHIC")
    parts = []
    for ch in src.iter("demo", ["pid", "caseid", "cver", "fda_dt", "event_dt", "age", "age_cod",
                                "sex", "occp", "country"], required=["pid"]):
        out = pd.DataFrame({"pid": to_int_id(ch["pid"])})
        if "caseid" in ch:
            cid = ch["caseid"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.lstrip("0")
            out["caseh"] = str_hash40(cid)
            out.loc[ch["caseid"].isna().values, "caseh"] = -1
        else:
            out["caseh"] = -1
        out["cver"] = pd.to_numeric(ch["cver"], errors="coerce") if "cver" in ch else np.nan
        fd = norm_date(ch["fda_dt"]) if "fda_dt" in ch else pd.Series("", index=ch.index)
        out["fda"] = pd.to_numeric(fd, errors="coerce")
        yr = pd.to_numeric(fd.str[:4], errors="coerce")
        out["year"] = yr.where((yr >= 1990) & (yr <= 2035))
        ev = norm_date(ch["event_dt"]) if "event_dt" in ch else pd.Series("", index=ch.index)
        out["event_dt"] = pd.to_numeric(ev.where(ev.str.len() == 8, None), errors="coerce")
        out["age_y"] = (age_years(ch["age"], ch["age_cod"] if "age_cod" in ch else pd.Series("YR", index=ch.index))
                        if "age" in ch else np.nan)
        sx = ch["sex"].astype(str).str.upper().str.strip() if "sex" in ch else pd.Series("", index=ch.index)
        sx = sx.replace({"1": "M", "2": "F", "MALE": "M", "FEMALE": "F"})
        out["sex"] = np.select([sx == "F", sx == "M"], [0, 1], 2).astype(np.int8)
        oc = ch["occp"].astype(str).str.upper().str.strip() if "occp" in ch else pd.Series("", index=ch.index)
        out["hcp"] = oc.isin(HCP_CODES).values.astype(np.int8)
        ct = ch["country"].astype(str).str.upper().str.strip() if "country" in ch else pd.Series("", index=ch.index)
        out["ctry"] = str_hash40(ct.replace({"UNITED STATES": "US", "USA": "US"}))
        parts.append(out.dropna(subset=["pid"]))
    demo = pd.concat(parts, ignore_index=True); del parts
    demo["pid"] = demo["pid"].astype(np.int64)
    demo["cver"] = demo["cver"].fillna(-1); demo["fda"] = demo["fda"].fillna(0)
    demo = demo.sort_values(["pid", "fda"]).drop_duplicates("pid", keep="last").reset_index(drop=True)
    nocase = demo["caseh"] < 0
    demo.loc[nocase, "caseh"] = -demo.loc[nocase, "pid"] - 1
    NREP = len(demo)
    pid_index = pd.Index(demo["pid"].values)
    log(f"  {NREP:,} reports")

    log("Cache 2/4: DRUG (all drugs, ingredient-coded)")
    ing_codes, rid_p, ing_p, role_p, sig_p = {}, [], [], [], []
    for ch in src.iter("drug", ["pid", "role", "drugname", "prod_ai"], required=["pid", "drugname"]):
        pid = to_int_id(ch["pid"])
        dn = ch["drugname"].fillna("").astype(str).str.upper()
        ai = ch["prod_ai"].fillna("").astype(str).str.upper() if "prod_ai" in ch else pd.Series("", index=ch.index)
        ing = ai.where(ai.str.strip() != "", dn)
        ing = ing.str.replace(r"[^A-Z0-9 ]", " ", regex=True).str.replace(r"\s+", " ", regex=True).str.strip()
        # keep brand names visible to the matcher: "INGREDIENT | DRUGNAME"
        key = (ing + " | " + dn.str.replace(r"[^A-Z0-9 ]", " ", regex=True).str.replace(r"\s+", " ", regex=True).str.strip())
        role = (ch["role"].fillna("").astype(str).str.upper().str.strip().replace({"1": "SS", "2": "C", "3": "I"})
                if "role" in ch else pd.Series("SS", index=ch.index))
        rc = role.map(ROLE_CODE).fillna(0).astype(np.int8).values
        ok = pid.notna().values & (ing != "").values
        pidv = pid.values[ok].astype(np.int64)
        sdf = pd.DataFrame({"pid": pidv, "ing": ing.values[ok]}).drop_duplicates()
        sdf["h"] = str_hash40(sdf["ing"])
        sig_p.append(sdf.groupby("pid")["h"].sum())
        for u in pd.unique(key.values[ok]):
            if u not in ing_codes:
                ing_codes[u] = len(ing_codes)
        codes = pd.Series(key.values[ok]).map(ing_codes).values.astype(np.int32)
        rid = pid_index.get_indexer(pidv)
        keep = rid >= 0
        rid_p.append(rid[keep].astype(np.int32)); ing_p.append(codes[keep]); role_p.append(rc[ok][keep])
    drug_rid = np.concatenate(rid_p); drug_ing = np.concatenate(ing_p); drug_role = np.concatenate(role_p)
    del rid_p, ing_p, role_p
    ing_names = np.empty(len(ing_codes), dtype=object)
    for k, v in ing_codes.items():
        ing_names[v] = k
    drug_sig = pd.concat(sig_p).groupby(level=0).sum(); del sig_p
    order = np.argsort(drug_ing, kind="stable")
    drug_rid, drug_ing, drug_role = drug_rid[order], drug_ing[order], drug_role[order]
    log(f"  {len(drug_rid):,} drug rows, {len(ing_names):,} distinct ingredient/name keys")

    log("Cache 3/4: REACTION")
    pt_codes, rp, cp, rsig = {}, [], [], []
    for ch in src.iter("reac", ["pid", "pt"], required=["pid", "pt"]):
        pid = to_int_id(ch["pid"])
        pt = ch["pt"].fillna("").astype(str).str.upper().str.strip()
        ok = pid.notna().values & (pt != "").values
        sdf = pd.DataFrame({"pid": pid.values[ok].astype(np.int64), "pt": pt.values[ok]}).drop_duplicates()
        sdf["h"] = str_hash40(sdf["pt"])
        rsig.append(sdf.groupby("pid")["h"].sum())
        for u in pd.unique(sdf["pt"]):
            if u not in pt_codes:
                pt_codes[u] = len(pt_codes)
        rid = pid_index.get_indexer(sdf["pid"].values)
        code = sdf["pt"].map(pt_codes).values.astype(np.int32)
        keep = rid >= 0
        rp.append(rid[keep].astype(np.int32)); cp.append(code[keep])
    NPT = len(pt_codes)
    key = np.unique(np.concatenate(rp).astype(np.int64) * NPT + np.concatenate(cp)); del rp, cp
    reac_rid = (key // NPT).astype(np.int32); reac_pt = (key % NPT).astype(np.int32); del key
    pt_names = np.empty(NPT, dtype=object)
    for k, v in pt_codes.items():
        pt_names[v] = k
    reac_sig = pd.concat(rsig).groupby(level=0).sum(); del rsig
    log(f"  {len(reac_rid):,} report-PT pairs, {NPT:,} PTs")

    log("Cache 4/4: deduplication flags")
    d1 = demo.sort_values(["caseh", "cver", "fda", "pid"]).drop_duplicates("caseh", keep="last")
    f_d1 = np.zeros(NREP, bool); f_d1[d1.index.values] = True
    dd = demo.loc[f_d1, ["pid", "event_dt", "age_y", "sex", "ctry", "fda"]].copy()
    dd["dsig"] = dd["pid"].map(drug_sig).fillna(0).astype(np.int64)
    dd["rsig"] = dd["pid"].map(reac_sig).fillna(0).astype(np.int64)
    dd["age_r"] = dd["age_y"].round(0).fillna(-1)
    valid = dd["event_dt"].notna() & (dd["dsig"] != 0) & (dd["rsig"] != 0) & ((dd["age_r"] >= 0) | (dd["sex"] != 2))
    v = dd[valid].sort_values(["fda", "pid"])
    dup = v.duplicated(subset=["event_dt", "age_r", "sex", "ctry", "dsig", "rsig"], keep="last")
    f_d2 = f_d1.copy(); f_d2[v.index[dup.values]] = False
    log(f"  reports: all {NREP:,}; caseid {int(f_d1.sum()):,}; two-stage {int(f_d2.sum()):,}")

    age = demo["age_y"].values
    agegrp = np.select([np.isnan(age), age < 18, age < 45, age < 65], [4, 0, 1, 2], 3).astype(np.int16)
    yr = demo["year"].fillna(0).values.astype(np.int16)
    yrgrp = np.select([yr == 0, yr <= 2012, yr <= 2017, yr <= 2020], [4, 0, 1, 2], 3).astype(np.int16)
    np.savez(os.path.join(cache_dir, "arrays.npz"),
             f_d1=f_d1, f_d2=f_d2, hcp=demo["hcp"].values.astype(bool), sex=demo["sex"].values,
             agegrp=agegrp, yrgrp=yrgrp, year=yr,
             drug_rid=drug_rid, drug_ing=drug_ing, drug_role=drug_role,
             reac_rid=reac_rid, reac_pt=reac_pt)
    np.save(os.path.join(cache_dir, "ing_names.npy"), ing_names, allow_pickle=True)
    np.save(os.path.join(cache_dir, "pt_names.npy"), pt_names, allow_pickle=True)
    log(f"Cache written to {cache_dir}")


def norm_name(n):
    """Upper case, drop parenthetical qualifiers such as (USP), punctuation to spaces."""
    n = re.sub(r"\([^)]*\)", " ", str(n).upper())
    n = re.sub(r"[^A-Z0-9 ]", " ", n)
    return re.sub(r"\s+", " ", n).strip()


class Data:
    def __init__(self, cache_dir):
        z = np.load(os.path.join(cache_dir, "arrays.npz"))
        for k in z.files:
            setattr(self, k, z[k])
        self.ing_names = np.load(os.path.join(cache_dir, "ing_names.npy"), allow_pickle=True)
        self.pt_names = np.load(os.path.join(cache_dir, "pt_names.npy"), allow_pickle=True)
        self.NREP = len(self.f_d1)
        self.pt_index = {p: i for i, p in enumerate(self.pt_names)}
        self.has_reac = np.zeros(self.NREP, bool); self.has_reac[self.reac_rid] = True
        self.strata = (self.sex.astype(np.int16) * 25 + self.agegrp * 5 + self.yrgrp).astype(np.int16)
        self.NSTR = 75
        self.ing_starts = np.searchsorted(self.drug_ing, np.arange(len(self.ing_names) + 1))
        self.ing_series = pd.Series(self.ing_names.astype(str))
        self._exp_cache = {}
        self._codes_cache = {}
        self.ing_root = np.array([n.split(" | ")[0] for n in self.ing_names.astype(str)], dtype=object)
        self.root_codes = {k: v.values for k, v in pd.Series(np.arange(len(self.ing_root))).groupby(self.ing_root)}

    def codes_for(self, names):
        key = tuple(sorted(norm_name(n) for n in names))
        if key not in self._codes_cache:
            rx = build_regex(list(key))
            self._codes_cache[key] = np.where(self.ing_series.str.contains(rx, regex=True).values)[0]
        return self._codes_cache[key]

    def exposure(self, name_key, names, roles):
        """Sorted unique report indices where any of `names` appears with a role in `roles`."""
        k = (name_key, roles)
        if k in self._exp_cache:
            return self._exp_cache[k]
        codes = self.codes_for(names)
        if len(codes) == 0:
            out = np.zeros(0, np.int32)
        else:
            sl = np.concatenate([np.arange(self.ing_starts[c], self.ing_starts[c + 1]) for c in codes])
            r = self.drug_rid[sl]; ro = self.drug_role[sl]
            out = np.unique(r[np.isin(ro, roles)])
        self._exp_cache[k] = out
        return out

    def event_flag(self, pts):
        codes = [self.pt_index[p] for p in pts if p in self.pt_index]
        f = np.zeros(self.NREP, bool)
        if codes:
            f[self.reac_rid[np.isin(self.reac_pt, codes)]] = True
        return f, [p for p in pts if p in self.pt_index]


# =============================================================================
# 2. ESTIMATION: crude and Mantel-Haenszel ROR from stratum counts
# =============================================================================
def ror_from_strata(a, n1, e, N):
    """a, n1, e, N: per-stratum arrays (exposed cases, exposed, events, total).
    Returns crude (log ROR, se) and MH (log ROR, se; Robins-Breslow-Greenland)."""
    b = n1 - a; c = e - a; d = N - n1 - c
    A, B, C, D = a.sum(), b.sum(), c.sum(), d.sum()
    if min(A + B, C + D, A + C) <= 0:
        return (np.nan, np.nan), (np.nan, np.nan), int(A)
    if min(A, B, C, D) == 0:
        A, B, C, D = A + 0.5, B + 0.5, C + 0.5, D + 0.5
    crude = (np.log(A * D / (B * C)), np.sqrt(1 / A + 1 / B + 1 / C + 1 / D))
    n = a + b + c + d
    ok = n > 0
    a, b, c, d, n = a[ok], b[ok], c[ok], d[ok], n[ok]
    R = a * d / n; S = b * c / n; P = (a + d) / n; Q = (b + c) / n
    sR, sS = R.sum(), S.sum()
    if sR <= 0 or sS <= 0:
        mh = (np.nan, np.nan)
    else:
        var = (P * R).sum() / (2 * sR ** 2) + (P * S + Q * R).sum() / (2 * sR * sS) + (Q * S).sum() / (2 * sS ** 2)
        mh = (np.log(sR / sS), np.sqrt(var))
    return crude, mh, int(a.sum())


DEDUP = ["none", "caseid", "twostage"]
ROLES = {"PS": (1,), "PS+SS": (1, 2), "PS+SS+I": (1, 2, 4)}
REPORTER = ["all", "HCP"]
MASKING = ["none", "masked"]
ADJUST = ["crude", "MH"]
DEFAULT_SPEC = dict(dedup="twostage", role="PS+SS", reporter="all", masking="none", adjust="crude",
                    reference="database")


def base_mask(D, dedup, reporter):
    m = {"none": np.ones(D.NREP, bool), "caseid": D.f_d1, "twostage": D.f_d2}[dedup] & D.has_reac
    return m & D.hcp if reporter == "HCP" else m


def masking_drugs(D, ev, bg, k=15):
    """Candidate masking drugs for an event, at INGREDIENT level: all name variants of an
    ingredient are grouped (suspect role, >= 20 event reports) and ranked by ROR.
    Returns a list of (ingredient, code array). Per pair, the target's own ingredient is
    skipped and the top N_MASK of the rest are used."""
    ev_idx = np.where(bg & ev)[0]
    if len(ev_idx) == 0:
        return []
    inrow = np.isin(D.drug_rid, ev_idx) & np.isin(D.drug_role, (1, 2))
    tmp = pd.DataFrame({"rid": D.drug_rid[inrow], "root": D.ing_root[D.drug_ing[inrow]]}).drop_duplicates()
    cnt_ev = tmp["root"].value_counts()
    cnt_ev = cnt_ev[(cnt_ev >= 20) & (cnt_ev.index != "")].head(200)
    if cnt_ev.empty:
        return []
    N, E = bg.sum(), (bg & ev).sum()
    rows = []
    for root, a in cnt_ev.items():
        codes = D.root_codes[root]
        sl = np.concatenate([np.arange(D.ing_starts[c], D.ing_starts[c + 1]) for c in codes])
        r = np.unique(D.drug_rid[sl][np.isin(D.drug_role[sl], (1, 2))])
        n1 = bg[r].sum()
        b, c = n1 - a, E - a
        d = N - n1 - c
        if min(b, c, d) <= 0:
            continue
        rows.append((root, codes, (a * d) / (b * c)))
    rows.sort(key=lambda x: -x[2])
    return [(root, codes) for root, codes, _ in rows[:k]]


def run_multiverse(D, pairs, comparator=None, label=""):
    """pairs: list of dict(drug, names, event, pts). Returns long table of estimates per spec.
    comparator: optional dict(names=[...]) adds the reference='comparator' dimension."""
    rows = []
    refs = ["database"] + (["comparator"] if comparator else [])
    events = {}
    for p in pairs:
        if p["event"] not in events:
            events[p["event"]] = D.event_flag(p["pts"])[0]
    bgs = {(dd_, rp_): base_mask(D, dd_, rp_) for dd_ in DEDUP for rp_ in REPORTER}
    # candidate masking drugs per event (ranked once, default background)
    mask_rank = {ename: masking_drugs(D, ev, bgs[("twostage", "all")]) for ename, ev in events.items()}
    cmp_codes = set(D.codes_for(comparator["names"]).tolist()) if comparator else set()
    rm_cache, masking_info, flag_cache, nk_cache = {}, {}, {}, {}

    def rm_flag(chosen, rm):
        if chosen not in flag_cache:
            if len(flag_cache) >= 8:
                flag_cache.pop(next(iter(flag_cache)))
            f = np.zeros(D.NREP, bool); f[rm] = True
            flag_cache[chosen] = f
        return flag_cache[chosen]

    def db_counts(key_bg, bgr, ev, ename, chosen, rm):
        k = (key_bg, ename, chosen)
        if k not in nk_cache:
            Nk = np.bincount(D.strata[bgr], minlength=D.NSTR).astype(float)
            Ek = np.bincount(D.strata[bgr & ev], minlength=D.NSTR).astype(float)
            if rm is not None and len(rm):
                rmb = rm[bgr[rm]]
                Nk -= np.bincount(D.strata[rmb], minlength=D.NSTR)
                Ek -= np.bincount(D.strata[rmb[ev[rmb]]], minlength=D.NSTR)
            nk_cache[k] = (Nk, Ek)
        return nk_cache[k]

    pairs = sorted(pairs, key=lambda q: q["event"])
    t0 = time.time()
    for ip, p in enumerate(pairs):
        ev = events[p["event"]]
        own = set(D.codes_for(p["names"]).tolist()) | cmp_codes
        picked = [(root, codes) for root, codes in mask_rank[p["event"]] if not (set(codes.tolist()) & own)][:N_MASK]
        chosen = tuple(root for root, _ in picked)
        if chosen not in rm_cache:
            idx = []
            for _, codes in picked:
                sl = np.concatenate([np.arange(D.ing_starts[c], D.ing_starts[c + 1]) for c in codes])
                idx.append(np.unique(D.drug_rid[sl][np.isin(D.drug_role[sl], (1, 2))]))
            rm_cache[chosen] = np.unique(np.concatenate(idx)) if idx else np.zeros(0, np.int32)
        rm_pair = rm_cache[chosen]
        masking_info[f"{p['drug']}|{p['event']}"] = list(chosen)
        for role_name, roles in ROLES.items():
            X_all = D.exposure(p["drug"], p["names"], roles)
            Cmp_all = D.exposure("__comparator__", comparator["names"], roles) if comparator else None
            for (dd_, rp_), bg in bgs.items():
                for ref in refs:
                    if ref == "database":
                        bgr = bg
                        X = X_all[bg[X_all]]
                    else:
                        both = np.intersect1d(X_all, Cmp_all, assume_unique=True)
                        Xo = np.setdiff1d(X_all, both, assume_unique=True)
                        Co = np.setdiff1d(Cmp_all, both, assume_unique=True)
                        X = Xo[bg[Xo]]
                        Cc = Co[bg[Co]]
                        bgr = None
                    for mk in MASKING:
                        rm = rm_pair if mk == "masked" else None
                        fl = rm_flag(chosen, rm_pair) if (rm is not None and len(rm)) else None
                        if ref == "database":
                            Xm = X[~fl[X]] if fl is not None else X
                            Nk, Ek = db_counts((dd_, rp_), bgr, ev, p["event"], chosen if rm is not None else None, rm)
                        else:
                            Xm = X[~fl[X]] if fl is not None else X
                            Cm = Cc[~fl[Cc]] if fl is not None else Cc
                            pool = np.concatenate([Xm, Cm])
                            Nk = np.bincount(D.strata[pool], minlength=D.NSTR).astype(float)
                            Ek = np.bincount(D.strata[pool[ev[pool]]], minlength=D.NSTR).astype(float)
                        n1k = np.bincount(D.strata[Xm], minlength=D.NSTR).astype(float)
                        ak = np.bincount(D.strata[Xm[ev[Xm]]], minlength=D.NSTR).astype(float)
                        crude, mh, A = ror_from_strata(ak, n1k, Ek, Nk)
                        for adj, (lr, se) in (("crude", crude), ("MH", mh)):
                            rows.append(dict(drug=p["drug"], event=p["event"], truth=p.get("truth", np.nan),
                                             dedup=dd_, role=role_name, reporter=rp_, masking=mk,
                                             adjust=adj, reference=ref, a=A, n_exposed=int(n1k.sum()),
                                             logror=lr, se=se))
        if (ip + 1) % 25 == 0 or ip == len(pairs) - 1:
            log(f"  {label}: {ip + 1}/{len(pairs)} pairs ({time.time() - t0:.0f} s)")
    df = pd.DataFrame(rows)
    df["spec"] = df[["dedup", "role", "reporter", "masking", "adjust", "reference"]].agg("|".join, axis=1)
    return df, masking_info


# =============================================================================
# 3. EMPIRICAL CALIBRATION (Schuemie et al., Stat Med 2014)
# =============================================================================
def fit_null(lr, se):
    lr, se = np.asarray(lr, float), np.asarray(se, float)
    ok = np.isfinite(lr) & np.isfinite(se) & (se > 0)
    lr, se = lr[ok], se[ok]
    if len(lr) < 5:
        return np.nan, np.nan

    def nll(th):
        mu, ls = th
        s2 = np.exp(2 * ls) + se ** 2
        return 0.5 * np.sum(np.log(2 * np.pi * s2) + (lr - mu) ** 2 / s2)
    r = optimize.minimize(nll, x0=[np.median(lr), np.log(max(np.std(lr), 0.05))], method="Nelder-Mead",
                          options=dict(xatol=1e-6, fatol=1e-8, maxiter=2000))
    return float(r.x[0]), float(np.exp(r.x[1]))


def calibrated_p(lr, se, mu, sigma):
    z = (lr - mu) / np.sqrt(sigma ** 2 + se ** 2)
    return 2 * stats.norm.sf(np.abs(z)), z


def calibrate(df, neg_mask, group_cols=("spec",)):
    """Adds p_raw, z_raw, p_cal, z_cal. Null is fitted per spec on rows where neg_mask is True;
    a negative control is scored with a null fitted without it (leave-one-out)."""
    df = df.copy()
    df["z_raw"] = df["logror"] / df["se"]
    df["p_raw"] = 2 * stats.norm.sf(np.abs(df["z_raw"]))
    df["p_cal"] = np.nan; df["z_cal"] = np.nan; df["null_mu"] = np.nan; df["null_sigma"] = np.nan
    nulls = {}
    for key, g in df.groupby(list(group_cols)):
        key = key[0] if isinstance(key, tuple) and len(key) == 1 else key
        neg = g[neg_mask.loc[g.index]]
        mu, sg = fit_null(neg.logror, neg.se)
        nulls[key] = (mu, sg, len(neg))
        if not np.isfinite(mu):
            continue
        p, z = calibrated_p(g.logror.values, g.se.values, mu, sg)
        df.loc[g.index, ["p_cal", "z_cal", "null_mu", "null_sigma"]] = np.c_[p, z, np.full(len(g), mu), np.full(len(g), sg)]
        # leave-one-out for the negatives themselves
        nidx = neg.index[np.isfinite(neg.logror) & np.isfinite(neg.se)]
        for i in nidx:
            rest = neg.drop(index=i)
            m2, s2 = fit_null(rest.logror, rest.se)
            if np.isfinite(m2):
                p2, z2 = calibrated_p(df.at[i, "logror"], df.at[i, "se"], m2, s2)
                df.at[i, "p_cal"], df.at[i, "z_cal"] = p2, z2
    return df, nulls


# =============================================================================
# 4. EVALUATION
# =============================================================================
def auc(score, truth):
    s, t = np.asarray(score, float), np.asarray(truth, int)
    ok = np.isfinite(s)
    s, t = s[ok], t[ok]
    n1, n0 = t.sum(), (1 - t).sum()
    if n1 == 0 or n0 == 0:
        return np.nan
    r = stats.rankdata(s)
    return (r[t == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def boot_auc(score, truth, rng, B=N_BOOT):
    s, t = np.asarray(score, float), np.asarray(truth, int)
    out = []
    for _ in range(B):
        i = rng.integers(0, len(s), len(s))
        out.append(auc(s[i], t[i]))
    out = np.array(out)
    out = out[np.isfinite(out)]
    return np.percentile(out, [2.5, 97.5]) if len(out) else (np.nan, np.nan)


def summarize_pairs(df):
    """Multiverse summaries per drug-event pair."""
    g = df.groupby(["drug", "event"])
    out = g.agg(truth=("truth", "first"), n_specs=("logror", lambda x: np.isfinite(x).sum()),
                median_logror=("logror", "median"),
                iqr_logror=("logror", lambda x: np.nanpercentile(x, 75) - np.nanpercentile(x, 25)),
                share_sig_raw=("p_raw", lambda x: np.nan),
                median_zcal=("z_cal", "median")).reset_index()
    sig_raw = df.assign(s=(df.p_raw < 0.05) & (df.logror > 0)).groupby(["drug", "event"])["s"].mean()
    sig_cal = df.assign(s=(df.p_cal < 0.05) & (df.logror > 0)).groupby(["drug", "event"])["s"].mean()
    neg_sig = df.assign(s=(df.p_raw < 0.05) & (df.logror < 0)).groupby(["drug", "event"])["s"].mean()
    neg_cal = df.assign(s=(df.p_cal < 0.05) & (df.logror < 0)).groupby(["drug", "event"])["s"].mean()
    out["share_sig_raw"] = out.set_index(["drug", "event"]).index.map(sig_raw).values
    out["CRS"] = out.set_index(["drug", "event"]).index.map(sig_cal).values
    out["share_sig_protective"] = out.set_index(["drug", "event"]).index.map(neg_sig).values
    out["CRS_protective"] = out.set_index(["drug", "event"]).index.map(neg_cal).values
    out["direction_flip"] = (out["share_sig_raw"] > 0) & (out["share_sig_protective"] > 0)
    return out


def variance_decomposition(df, dims):
    """Per pair: share of the total sum of squares of log ROR explained by each dimension's
    main effect (balanced full factorial, so main effects are orthogonal); remainder =
    interactions. Returns long table."""
    rows = []
    for (dr, ev), g in df.groupby(["drug", "event"]):
        g = g[np.isfinite(g.logror)]
        if len(g) < 8:
            continue
        y = g.logror.values; m = y.mean(); sst = ((y - m) ** 2).sum()
        if sst <= 0:
            continue
        acc = 0
        for d in dims:
            if g[d].nunique() < 2:
                continue
            means = g.groupby(d)["logror"].transform("mean").values
            ss = ((means - m) ** 2).sum()
            acc += ss
            rows.append(dict(drug=dr, event=ev, dimension=d, share=ss / sst))
        rows.append(dict(drug=dr, event=ev, dimension="interactions", share=max(0.0, 1 - acc / sst)))
    return pd.DataFrame(rows)


# =============================================================================
# 5. REFERENCE SET
# =============================================================================
def load_reference(path, out_dir):
    if path is None:
        path = os.path.join(out_dir, "omop_reference_set.csv")
        if not os.path.exists(path):
            log("Downloading the OMOP reference set (OHDSI MethodEvaluation)...")
            try:
                import pyreadr
            except ImportError:
                os.system(f"{sys.executable} -m pip install -q pyreadr")
                import pyreadr
            import urllib.request
            tmp = os.path.join(out_dir, "omopReferenceSet.rda")
            urllib.request.urlretrieve(REFSET_URL, tmp)
            res = pyreadr.read_r(tmp)          # parses the data file; runs no R code
            ref = list(res.values())[0]
            ref.to_csv(path, index=False)
    ref = pd.read_csv(path)
    cols = {c.lower().replace("_", ""): c for c in ref.columns}
    pick = lambda opts: next((cols[o] for o in opts if o in cols), None)
    cd, co, ct = pick(["exposurename", "drugname", "drug", "exposure"]), pick(["outcomename", "outcome", "event"]), \
        pick(["groundtruth", "truth", "label", "statu", "status"])
    if not (cd and co and ct):
        raise SystemExit(f"Reference set needs drug, outcome and ground-truth columns; found {list(ref.columns)}")
    ref = ref[[cd, co, ct]].rename(columns={cd: "drug", co: "outcome", ct: "truth"})
    ref["drug"] = ref["drug"].astype(str).str.upper().str.strip()
    ref["truth"] = pd.to_numeric(ref["truth"], errors="coerce")
    ref = ref.dropna(subset=["truth"])

    def outcome_key(name):
        n = str(name).upper()
        for k, kws in OUTCOME_KEYWORDS.items():
            if any(w in n for w in kws):
                return k
        return None
    ref["okey"] = ref["outcome"].map(outcome_key)
    miss = ref["okey"].isna().sum()
    if miss:
        log(f"  {miss} reference rows with an outcome name not mapped to a PT set were dropped: "
            f"{ref.loc[ref.okey.isna(), 'outcome'].unique()[:5]}")
    ref = ref.dropna(subset=["okey"])
    log(f"Reference set: {len(ref)} pairs ({int(ref.truth.sum())} positive, {int((1 - ref.truth).sum())} negative)")
    return ref


# =============================================================================
# 6. FIGURES (plain matplotlib, journal column width, Okabe-Ito colours)
# =============================================================================
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left",
    "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})
OI = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "verm": "#D55E00",
      "sky": "#56B4E9", "pink": "#CC79A7", "grey": "#6B6B6B", "black": "#000000"}
DIM_COL = {"dedup": OI["sky"], "role": OI["blue"], "reporter": OI["orange"], "masking": OI["green"],
           "adjust": OI["pink"], "reference": OI["verm"], "interactions": "#BBBBBB"}


def fig_auc_multiverse(spec_auc, summary_auc, path):
    fig, ax = plt.subplots(figsize=(3.3, 2.6))
    s = spec_auc.sort_values("auc").reset_index(drop=True)
    ax.scatter(s.index, s.auc, s=8, color=OI["grey"], label="single specification", zorder=2)
    dflt = s[s.is_default]
    ax.scatter(dflt.index, dflt.auc, s=30, color=OI["black"], marker="D", label="default specification", zorder=3)
    for name, (val, lo, hi), col, ls in [("CRS (calibrated multiverse)", summary_auc["CRS"], OI["verm"], "--"),
                                         ("median calibrated z", summary_auc["median_zcal"], OI["blue"], ":")]:
        if np.isfinite(val):
            ax.axhline(val, color=col, lw=1.2, ls=ls, label=name)
    ax.set_xlabel("Specifications, ranked by AUC")
    ax.set_ylabel("AUC (reference set)")
    ax.legend(loc="lower right", fontsize=7, handletextpad=0.3)
    ax.margins(x=0.03, y=0.12)
    fig.savefig(path); plt.close(fig)


def fig_variance(vd_list, path):
    fig, ax = plt.subplots(figsize=(3.3, 2.2))
    labels, lefts = [], []
    for i, (lab, vd) in enumerate(vd_list):
        m = vd.groupby("dimension")["share"].mean()
        m = m / m.sum()
        left = 0
        for dim in ["reference", "adjust", "masking", "reporter", "role", "dedup", "interactions"]:
            if dim in m:
                ax.barh(i, m[dim], left=left, color=DIM_COL[dim], edgecolor="white", height=0.6,
                        label=dim if i == 0 or dim == "reference" else None)
                if m[dim] > 0.08:
                    ax.text(left + m[dim] / 2, i, f"{m[dim]*100:.0f}%", ha="center", va="center", fontsize=7,
                            color="white" if dim in ("role", "reference", "adjust") else "black")
                left += m[dim]
        labels.append(lab)
    ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels)
    ax.set_xlim(0, 1); ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
    ax.set_xlabel("Share of variance in log ROR across specifications")
    h, l = ax.get_legend_handles_labels(); seen = {}
    for hh, ll in zip(h, l):
        seen.setdefault(ll, hh)
    ax.legend(seen.values(), seen.keys(), ncol=4, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.45, -0.35),
              handlelength=1, columnspacing=0.8)
    fig.savefig(path); plt.close(fig)


def fig_type1(t1, path):
    fig, ax = plt.subplots(figsize=(3.3, 2.4))
    t1 = t1.sort_values("raw").reset_index(drop=True)
    ax.vlines(t1.index, t1.cal, t1.raw, color="#CCCCCC", lw=0.6)
    ax.scatter(t1.index, t1.raw, s=7, color=OI["orange"], label="uncalibrated")
    ax.scatter(t1.index, t1.cal, s=7, color=OI["blue"], marker="s", label="calibrated")
    ax.axhline(0.05, color=OI["grey"], ls=":", lw=0.8, label="nominal 5%")
    ax.set_xlabel("Specifications, ranked by uncalibrated error")
    ax.set_ylabel("Negative controls with p < 0.05")
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.legend(loc="upper left", fontsize=7)
    ax.set_ylim(0, max(0.1, t1.raw.max() * 1.1))
    fig.savefig(path); plt.close(fig)


def fig_spec_curve(df, event, path, dims):
    g = df[(df.event == event) & np.isfinite(df.logror)].copy()
    if g.empty:
        return False
    g = g.sort_values("logror").reset_index(drop=True)
    sig = np.where(g.p_cal.notna(), g.p_cal < 0.05, g.p_raw < 0.05)
    fig = plt.figure(figsize=(3.3, 3.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.3, 1], hspace=0.08)
    ax = fig.add_subplot(gs[0])
    lo, hi = np.exp(g.logror - 1.96 * g.se), np.exp(g.logror + 1.96 * g.se)
    ax.vlines(g.index, lo, hi, color="#BBBBBB", lw=0.6)
    ax.scatter(g.index[sig], np.exp(g.logror[sig]), s=6, color=OI["verm"], label="p < 0.05*", zorder=3)
    ax.scatter(g.index[~sig], np.exp(g.logror[~sig]), s=6, color=OI["grey"], label="p ≥ 0.05*", zorder=3)
    ax.axhline(1, color="black", lw=0.7, ls=":")
    ax.set_yscale("log"); ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylabel("ROR (95% CI)"); ax.set_xticks([]); ax.set_title(event)
    ax.legend(loc="upper left", fontsize=7, handletextpad=0.2)
    ax2 = fig.add_subplot(gs[1], sharex=ax)
    ylab = []; y = 0
    for d in dims:
        for lev in sorted(g[d].unique()):
            on = (g[d] == lev).values
            ax2.scatter(g.index[on], np.full(on.sum(), y), s=2.5, color=DIM_COL.get(d, "black"), marker="s")
            ylab.append(f"{d}: {lev}"); y += 1
    ax2.set_yticks(range(len(ylab))); ax2.set_yticklabels(ylab, fontsize=6)
    ax2.invert_yaxis(); ax2.set_xlabel("Specifications, ranked by ROR")
    ax2.tick_params(axis="x", bottom=False, labelbottom=False)
    for sp in ("left", "bottom"):
        ax2.spines[sp].set_visible(False)
    fig.savefig(path); plt.close(fig)
    return True


def fig_case_crs(case_sum, path):
    fig, ax = plt.subplots(figsize=(3.3, 2.4))
    s = case_sum.sort_values("CRS")
    y = np.arange(len(s))
    ax.barh(y, s.CRS, color=OI["verm"], height=0.6, label="harmful, calibrated")
    ax.barh(y, -s.CRS_protective, color=OI["blue"], height=0.6, label="protective, calibrated")
    ax.set_yticks(y); ax.set_yticklabels(s.event)
    ax.axvline(0, color="black", lw=0.7)
    ax.set_xlim(-1, 1)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{abs(v)*100:.0f}%"))
    ax.set_xlabel("Share of specifications with calibrated p < 0.05")
    ax.legend(loc="upper left", fontsize=7)
    fig.savefig(path); plt.close(fig)


# =============================================================================
# 7. MAIN
# =============================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DEFAULT_BASE)
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--cache", default=DEFAULT_CACHE)
    ap.add_argument("--sqlite", default=None)
    ap.add_argument("--reference", default=None, help="CSV of the reference set (drug, outcome, truth)")
    ap.add_argument("--rebuild", action="store_true", help="rebuild the cache")
    ap.add_argument("--skip-case", action="store_true", help="skip the GLP-1 case study")
    ap.add_argument("--max-pairs", type=int, default=None, help="limit reference pairs (quick test)")
    args, _ = ap.parse_known_args()
    rng = np.random.default_rng(SEED)
    t_start = time.time()
    for sub in ("tables", "figures"):
        os.makedirs(os.path.join(args.out, sub), exist_ok=True)

    if args.rebuild or not os.path.exists(os.path.join(args.cache, "arrays.npz")):
        build_cache(args.base, args.cache, args.sqlite)
    D = Data(args.cache)
    log(f"Loaded cache: {D.NREP:,} reports, {len(D.drug_rid):,} drug rows, {len(D.reac_rid):,} report-PT pairs")
    T = lambda n: os.path.join(args.out, "tables", n)
    F = lambda n: os.path.join(args.out, "figures", n)
    results = {}

    # ---------------------------------------------------------------- reference set
    ref = load_reference(args.reference, args.out)
    if args.max_pairs:
        ref = ref.sample(min(args.max_pairs, len(ref)), random_state=SEED)
    pairs, skipped = [], []
    for _, r in ref.iterrows():
        names = [r.drug]
        if len(D.codes_for(names)) == 0:
            skipped.append((r.drug, r.outcome, "drug not found")); continue
        pairs.append(dict(drug=r.drug, names=names, event=r.okey, pts=OMOP_OUTCOMES[r.okey], truth=int(r.truth)))
    log(f"Reference pairs found in FAERS: {len(pairs)}; skipped {len(skipped)}")
    pd.DataFrame(skipped, columns=["drug", "outcome", "reason"]).to_csv(T("reference_skipped.csv"), index=False)
    for k, pts in OMOP_OUTCOMES.items():
        found = D.event_flag(pts)[1]
        results.setdefault("outcome_pts_found", {})[k] = found

    mv, mask_info = run_multiverse(D, pairs, label="reference set")
    # exclude pairs with too few exposed cases in the default spec
    dflt = mv[(mv.dedup == "twostage") & (mv.role == "PS+SS") & (mv.reporter == "all") &
              (mv.masking == "none") & (mv.adjust == "crude")]
    keep = dflt[dflt.a >= MIN_EXPOSED][["drug", "event"]]
    mv = mv.merge(keep, on=["drug", "event"])
    log(f"Pairs with >= {MIN_EXPOSED} exposed cases in the default spec: {len(keep)}")
    mv, nulls = calibrate(mv, mv.truth == 0)
    mv.to_csv(T("reference_multiverse_estimates.csv.gz"), index=False)

    # per-spec performance
    dims = ["dedup", "role", "reporter", "masking", "adjust"]
    spec_rows = []
    for spec, g in mv.groupby("spec"):
        g = g[np.isfinite(g.logror)]
        neg, pos = g[g.truth == 0], g[g.truth == 1]
        row = dict(spec=spec, **{d: g[d].iloc[0] for d in dims}, n_pairs=len(g),
                   auc=auc(g.logror, g.truth), auc_zcal=auc(g.z_cal, g.truth),
                   sens_raw=((pos.p_raw < 0.05) & (pos.logror > 0)).mean(),
                   spec_raw=1 - ((neg.p_raw < 0.05) & (neg.logror > 0)).mean(),
                   sens_cal=((pos.p_cal < 0.05) & (pos.logror > 0)).mean(),
                   spec_cal=1 - ((neg.p_cal < 0.05) & (neg.logror > 0)).mean(),
                   type1_raw=(neg.p_raw < 0.05).mean(), type1_cal=(neg.p_cal < 0.05).mean(),
                   null_mu=nulls[spec][0] if spec in nulls else np.nan,
                   null_sigma=nulls[spec][1] if spec in nulls else np.nan)
        spec_rows.append(row)
    spec_perf = pd.DataFrame(spec_rows)
    spec_perf["is_default"] = ((spec_perf.dedup == "twostage") & (spec_perf.role == "PS+SS") &
                               (spec_perf.reporter == "all") & (spec_perf.masking == "none") &
                               (spec_perf.adjust == "crude"))
    spec_perf.to_csv(T("reference_spec_performance.csv"), index=False)

    pair_sum = summarize_pairs(mv)
    pair_sum.to_csv(T("reference_pair_summary.csv"), index=False)
    summ_auc = {}
    for col in ["CRS", "median_zcal", "share_sig_raw", "median_logror"]:
        a = auc(pair_sum[col], pair_sum.truth)
        lo, hi = boot_auc(pair_sum[col].values, pair_sum.truth.values, rng)
        summ_auc[col] = (a, lo, hi)
    d_row = spec_perf[spec_perf.is_default].iloc[0]
    dsub = mv[mv.spec == d_row.spec]
    d_ci = boot_auc(dsub.logror.values, dsub.truth.values, rng)
    vd_ref = variance_decomposition(mv, dims)
    vd_ref.to_csv(T("reference_variance_decomposition.csv"), index=False)
    results["reference"] = dict(
        n_pairs=int(len(pair_sum)), n_pos=int(pair_sum.truth.sum()), n_neg=int((1 - pair_sum.truth).sum()),
        n_specs=int(len(spec_perf)),
        auc_spec_min=float(spec_perf.auc.min()), auc_spec_max=float(spec_perf.auc.max()),
        auc_spec_median=float(spec_perf.auc.median()),
        auc_default=[float(d_row.auc), float(d_ci[0]), float(d_ci[1])],
        auc_summaries={k: [float(x) for x in v] for k, v in summ_auc.items()},
        type1_raw_median=float(spec_perf.type1_raw.median()), type1_raw_range=[float(spec_perf.type1_raw.min()), float(spec_perf.type1_raw.max())],
        type1_cal_median=float(spec_perf.type1_cal.median()), type1_cal_range=[float(spec_perf.type1_cal.min()), float(spec_perf.type1_cal.max())],
        default_sens_raw=float(d_row.sens_raw), default_spec_raw=float(d_row.spec_raw),
        default_sens_cal=float(d_row.sens_cal), default_spec_cal=float(d_row.spec_cal),
        share_pairs_direction_flip=float(pair_sum.direction_flip.mean()),
        variance_share=vd_ref.groupby("dimension")["share"].mean().to_dict(),
        masking_drugs=mask_info)
    log(f"Reference: AUC across specs {spec_perf.auc.min():.3f}-{spec_perf.auc.max():.3f}; default {d_row.auc:.3f}; "
        f"CRS {summ_auc['CRS'][0]:.3f}; type I error raw median {spec_perf.type1_raw.median():.2f} -> "
        f"calibrated {spec_perf.type1_cal.median():.2f}")
    fig_auc_multiverse(spec_perf, summ_auc, F("fig1_auc_multiverse.png"))
    fig_type1(spec_perf.rename(columns={"type1_raw": "raw", "type1_cal": "cal"}), F("fig3_type1_error.png"))

    # ---------------------------------------------------------------- GLP-1 case study
    vd_list = [("Reference set", vd_ref)]
    if not args.skip_case:
        log("Case study: GLP-1 RA (multiverse incl. SGLT2i comparator)")
        case_pairs = [dict(drug="GLP-1 RA", names=GLP1_NAMES, event=e, pts=pts, truth=np.nan)
                      for e, pts in CASE_EVENTS.items()]
        nc_found = [p for p in GLP1_NEGATIVE_CONTROL_PTS if p in D.pt_index]
        nc_pairs = [dict(drug="GLP-1 RA", names=GLP1_NAMES, event=f"NC: {p}", pts=[p], truth=0) for p in nc_found]
        cs, cs_mask = run_multiverse(D, case_pairs + nc_pairs, comparator=dict(names=SGLT2_NAMES), label="GLP-1")
        cs["is_nc"] = cs.event.str.startswith("NC: ")
        # calibrate every specification with its own empirical null fitted to the GLP-1
        # negative-control outcomes (drug-specific systematic error)
        cs_cal, cs_nulls = calibrate(cs, cs.is_nc)
        cs_cal.to_csv(T("case_multiverse_estimates.csv.gz"), index=False)
        main_ev = cs_cal[~cs_cal.is_nc]
        case_sum = summarize_pairs(main_ev)
        case_sum.to_csv(T("case_event_summary.csv"), index=False)
        dims_c = dims + ["reference"]
        vd_case = variance_decomposition(main_ev, dims_c)
        vd_case.to_csv(T("case_variance_decomposition.csv"), index=False)
        vd_list.append(("GLP-1 case study", vd_case))
        results["case"] = dict(
            n_negative_controls_found=len(nc_found), negative_controls=nc_found,
            events=case_sum.set_index("event")[["median_logror", "iqr_logror", "share_sig_raw", "CRS",
                                                "share_sig_protective", "CRS_protective",
                                                "direction_flip"]].to_dict(orient="index"),
            variance_share=vd_case.groupby("dimension")["share"].mean().to_dict(),
            masking_drugs=cs_mask)
        fig_case_crs(case_sum, F("fig5_case_crs.png"))
        for e, fn in [("Suicidality", "fig4a_spec_curve_suicidality.png"),
                      ("Pancreatitis", "fig4b_spec_curve_pancreatitis.png")]:
            fig_spec_curve(main_ev, e, F(fn), dims_c)
    fig_variance(vd_list, F("fig2_variance_decomposition.png"))

    results["runtime_min"] = (time.time() - t_start) / 60
    with open(os.path.join(args.out, "results.json"), "w") as fh:
        json.dump(results, fh, indent=2, default=lambda o: o.item() if isinstance(o, np.generic) else str(o))
    write_summary(args.out, results)
    with open(os.path.join(args.out, "run_log.txt"), "w") as fh:
        fh.write("\n".join(LOG_LINES))
    log(f"Done in {results['runtime_min']:.1f} min. Outputs in {args.out}")


def write_summary(out, R):
    r = R["reference"]
    a = r["auc_summaries"]
    L = ["# MV-CAL results (auto-generated; numbers from this run)", "",
         "## Benchmark on the reference set",
         f"- Pairs analysed: {r['n_pairs']} ({r['n_pos']} positive, {r['n_neg']} negative); specifications: {r['n_specs']}",
         f"- AUC across single specifications: {r['auc_spec_min']:.3f} to {r['auc_spec_max']:.3f} (median {r['auc_spec_median']:.3f})",
         f"- Default specification AUC: {r['auc_default'][0]:.3f} (95% CI {r['auc_default'][1]:.3f}-{r['auc_default'][2]:.3f})",
         f"- Calibrated robustness score (CRS) AUC: {a['CRS'][0]:.3f} ({a['CRS'][1]:.3f}-{a['CRS'][2]:.3f})",
         f"- Median calibrated z AUC: {a['median_zcal'][0]:.3f} ({a['median_zcal'][1]:.3f}-{a['median_zcal'][2]:.3f})",
         f"- Uncalibrated multiverse share AUC: {a['share_sig_raw'][0]:.3f} ({a['share_sig_raw'][1]:.3f}-{a['share_sig_raw'][2]:.3f})",
         f"- Type I error on negative controls, uncalibrated: median {r['type1_raw_median']:.1%} "
         f"(range {r['type1_raw_range'][0]:.1%}-{r['type1_raw_range'][1]:.1%})",
         f"- Type I error, calibrated (leave-one-out): median {r['type1_cal_median']:.1%} "
         f"(range {r['type1_cal_range'][0]:.1%}-{r['type1_cal_range'][1]:.1%})",
         f"- Default spec sensitivity/specificity: uncalibrated {r['default_sens_raw']:.2f}/{r['default_spec_raw']:.2f}; "
         f"calibrated {r['default_sens_cal']:.2f}/{r['default_spec_cal']:.2f}",
         f"- Pairs with significant results in BOTH directions across specifications: {r['share_pairs_direction_flip']:.1%}",
         "- Mean share of variance by analytic choice: " +
         ", ".join(f"{k} {v:.1%}" for k, v in sorted(r["variance_share"].items(), key=lambda x: -x[1])), ""]
    if "case" in R:
        c = R["case"]
        L += ["## GLP-1 case study",
              f"- Negative-control outcomes found: {c['n_negative_controls_found']}",
              "- Mean share of variance by analytic choice: " +
              ", ".join(f"{k} {v:.1%}" for k, v in sorted(c["variance_share"].items(), key=lambda x: -x[1])),
              "", "| Event | median ROR | CRS (harmful) | CRS (protective) | direction flips (uncalibrated) |", "|---|---|---|---|---|"]
        for e, v in c["events"].items():
            if not np.isfinite(v["median_logror"]):
                L.append(f"| {e} | no reports | - | - | - |"); continue
            L.append(f"| {e} | {np.exp(v['median_logror']):.2f} | {v['CRS']:.0%} | {v['CRS_protective']:.0%} | {v['direction_flip']} |")
    L += ["", f"Runtime: {R['runtime_min']:.1f} min"]
    with open(os.path.join(out, "results_summary.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
