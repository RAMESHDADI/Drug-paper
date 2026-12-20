#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
FAERS conference-paper pipeline (CPU only)
==========================================

Study: "How robust are FAERS disproportionality signals? A multi-scenario analysis of
GLP-1 receptor agonists with an SGLT2-inhibitor active comparator"

What it does, end to end, on a CPU (Kaggle notebook is fine):
  1. Reads FAERS tables from CSV (or the SQLite file), detects column names automatically.
  2. Two-stage deduplication (latest case version per caseid, then fuzzy duplicates).
  3. Finds GLP-1 RA and SGLT2i reports (ingredient + brand names).
  4. Runs 7 analytic scenarios (dedup choices, PS-only, HCP-only, active comparator, T2D-only).
  5. Disproportionality for every MedDRA PT (ROR, PRR, BCPNN IC) and for 8 pre-specified
     event groups (4 events of interest + 4 positive controls with known direction).
  6. Adjusted reporting odds ratios (logistic regression) in the active-comparator design.
  7. Cumulative IC over time (when would each signal first have been detected?).
  8. Time-to-onset with Weibull shape parameter.
  9. Writes tables (CSV), figures (PNG, 400 dpi) and a ready-to-edit IEEE conference
     paper (LaTeX) with every number filled in from your run.

Usage in a Kaggle notebook cell:
    !python faers_glp1_paper.py
or with options:
    !python faers_glp1_paper.py --base /kaggle/input/... --out /kaggle/working/paper

Outputs (in --out):
    tables/*.csv, figures/*.png, paper/paper.tex, paper/figures/*, results.json,
    results_summary.md, readus_pv_checklist.md, run_log.txt
"""

import argparse
import json
import os
import re
import sqlite3
import sys
import time
import warnings

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.colors import TwoSlopeNorm

warnings.filterwarnings("ignore")
pd.options.mode.chained_assignment = None

# =============================================================================
# CONFIGURATION (edit here if needed)
# =============================================================================
DEFAULT_BASE = "/kaggle/input/datasets/rangan25102/faers-parsed"
DEFAULT_OUT = "/kaggle/working/faers_glp1_paper"
CHUNK = 2_000_000          # rows per chunk when streaming large tables (lower if RAM is tight)
MIN_CASES = 3              # minimum exposed cases for a PT to be tested
BOOTSTRAP_B = 100          # bootstrap resamples for Weibull CI
RANDOM_SEED = 2026

# Reporter qualification codes counted as healthcare professionals
# FAERS ASCII: MD physician, PH pharmacist, OT other HCP, HP/RN occasionally used
# openFDA-style: 1 physician, 2 pharmacist, 3 other HCP
HCP_CODES = {"MD", "PH", "OT", "HP", "RN", "1", "2", "3"}

# Drug dictionary: ingredient + brand names (matched as whole words, upper case).
# Fixed-dose combinations are included (no GLP-1 + SGLT2 combination product exists).
AGENTS = {
    "GLP1": {
        "semaglutide": ["SEMAGLUTIDE", "OZEMPIC", "WEGOVY", "RYBELSUS"],
        "liraglutide": ["LIRAGLUTIDE", "VICTOZA", "SAXENDA", "XULTOPHY"],
        "dulaglutide": ["DULAGLUTIDE", "TRULICITY"],
        "exenatide": ["EXENATIDE", "BYETTA", "BYDUREON"],
        "lixisenatide": ["LIXISENATIDE", "ADLYXIN", "LYXUMIA", "SOLIQUA", "SULIQUA"],
        "albiglutide": ["ALBIGLUTIDE", "TANZEUM", "EPERZAN"],
        "tirzepatide": ["TIRZEPATIDE", "MOUNJARO", "ZEPBOUND"],
    },
    "SGLT2": {
        "empagliflozin": ["EMPAGLIFLOZIN", "JARDIANCE", "SYNJARDY", "GLYXAMBI", "TRIJARDY"],
        "dapagliflozin": ["DAPAGLIFLOZIN", "FARXIGA", "FORXIGA", "XIGDUO", "QTERN", "QTERNMET"],
        "canagliflozin": ["CANAGLIFLOZIN", "INVOKANA", "INVOKAMET"],
        "ertugliflozin": ["ERTUGLIFLOZIN", "STEGLATRO", "SEGLUROMET", "STEGLUJAN"],
        "bexagliflozin": ["BEXAGLIFLOZIN", "BRENZAVVY"],
        "sotagliflozin": ["SOTAGLIFLOZIN", "INPEFA"],
    },
}
CLASS_LABEL = {"GLP1": "GLP-1 RA", "SGLT2": "SGLT2i"}

# Pre-specified event groups (MedDRA Preferred Terms, upper case).
# kind: "interest" = hypothesis; "positive" = known association used as a validity check
# expected: which class should show higher reporting in the active-comparator design
EVENTS = {
    "Pancreatitis": dict(kind="interest", expected=None, pts=[
        "PANCREATITIS", "PANCREATITIS ACUTE", "PANCREATITIS NECROTISING",
        "PANCREATITIS HAEMORRHAGIC", "OEDEMATOUS PANCREATITIS"]),
    "GI obstruction": dict(kind="interest", expected=None, pts=[
        "GASTROPARESIS", "DIABETIC GASTROPARESIS", "GASTROINTESTINAL HYPOMOTILITY",
        "ILEUS", "ILEUS PARALYTIC", "MECHANICAL ILEUS", "INTESTINAL OBSTRUCTION",
        "SMALL INTESTINAL OBSTRUCTION", "OBSTRUCTION GASTRIC", "IMPAIRED GASTRIC EMPTYING"]),
    "Suicidality": dict(kind="interest", expected=None, pts=[
        "SUICIDAL IDEATION", "SUICIDE ATTEMPT", "COMPLETED SUICIDE",
        "SUICIDAL BEHAVIOUR", "INTENTIONAL SELF-INJURY"]),
    "Optic neuropathy": dict(kind="interest", expected=None, pts=[
        "OPTIC ISCHAEMIC NEUROPATHY", "NON-ARTERITIC ANTERIOR ISCHAEMIC OPTIC NEUROPATHY",
        "ISCHAEMIC OPTIC NEUROPATHY"]),
    "Nausea/vomiting": dict(kind="positive", expected="GLP1", pts=["NAUSEA", "VOMITING"]),
    "Gallbladder": dict(kind="positive", expected="GLP1", pts=[
        "CHOLELITHIASIS", "CHOLECYSTITIS", "CHOLECYSTITIS ACUTE", "CHOLECYSTITIS CHRONIC",
        "BILIARY COLIC", "GALLBLADDER DISORDER"]),
    "DKA": dict(kind="positive", expected="SGLT2", pts=[
        "DIABETIC KETOACIDOSIS", "EUGLYCAEMIC DIABETIC KETOACIDOSIS", "KETOACIDOSIS"]),
    "Genital mycotic": dict(kind="positive", expected="SGLT2", pts=[
        "GENITAL INFECTION FUNGAL", "VULVOVAGINAL CANDIDIASIS", "VULVOVAGINAL MYCOTIC INFECTION",
        "BALANITIS CANDIDA", "GENITAL CANDIDIASIS"]),
}

SCENARIOS = [
    ("S0", "Primary: two-stage dedup, PS+SS, full database"),
    ("S1", "Caseid deduplication only"),
    ("S2", "No deduplication"),
    ("S3", "Primary-suspect role only"),
    ("S4", "Healthcare-professional reports only"),
    ("S5", "Active comparator (vs SGLT2i)"),
    ("S6", "Active comparator, diabetes indication only"),
    ("S7", "Active comparator, HCP reports only"),
]

# Column aliases (lower case). First match wins.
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

LOG_LINES = []


def log(msg):
    stamp = time.strftime("%H:%M:%S")
    line = f"[{stamp}] {msg}"
    print(line, flush=True)
    LOG_LINES.append(line)


# =============================================================================
# DATA ACCESS (CSV or SQLite, auto-detect columns)
# =============================================================================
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


def disp_stats(a, b, c, d):
    """Vectorised ROR, PRR, chi2 (Yates), BCPNN IC with credibility interval."""
    a, b, c, d = (np.asarray(x, dtype=float) for x in (a, b, c, d))
    N = a + b + c + d
    zero = (a == 0) | (b == 0) | (c == 0) | (d == 0)
    aa, bb, cc, dd = (np.where(zero, x + 0.5, x) for x in (a, b, c, d))
    ror = (aa * dd) / (bb * cc)
    se = np.sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)
    ror_lo, ror_hi = np.exp(np.log(ror) - 1.96 * se), np.exp(np.log(ror) + 1.96 * se)
    with np.errstate(divide="ignore", invalid="ignore"):
        prr = (a / (a + b)) / (c / (c + d))
        num = (np.maximum(np.abs(a * d - b * c) - N / 2, 0) ** 2) * N
        den = (a + b) * (c + d) * (a + c) * (b + d)
        chi2 = np.where(den > 0, num / den, 0.0)
        E = (a + b) * (a + c) / N
        ic = np.log2((a + 0.5) / (E + 0.5))
    ic025 = ic - 3.3 * (a + 0.5) ** -0.5 - 2 * (a + 0.5) ** -1.5
    ic975 = ic + 2.4 * (a + 0.5) ** -0.5 - 0.5 * (a + 0.5) ** -1.5
    p = stats.chi2.sf(chi2, 1)
    return dict(ROR=ror, ROR_lo=ror_lo, ROR_hi=ror_hi, PRR=prr, chi2=chi2, p=p,
                IC=ic, IC025=ic025, IC975=ic975)


def fmt_ci(est, lo, hi, nd=2):
    if any(pd.isna(x) or not np.isfinite(x) for x in (est, lo, hi)):
        return "n/a"
    return f"{est:.{nd}f} ({lo:.{nd}f}--{hi:.{nd}f})"


def fmt_n(x):
    return f"{int(x):,}"


def pct(x, n):
    return 100.0 * x / n if n else float("nan")


# =============================================================================
# MAIN PIPELINE
# =============================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DEFAULT_BASE)
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--sqlite", default=None, help="force a specific SQLite file")
    ap.add_argument("--schema-only", action="store_true", help="print columns and exit")
    args, _ = ap.parse_known_args()

    t0 = time.time()
    rng = np.random.default_rng(RANDOM_SEED)
    OUT = args.out
    for sub in ("tables", "figures", "paper", "paper/figures"):
        os.makedirs(os.path.join(OUT, sub), exist_ok=True)

    src = Source(args.base, args.sqlite)
    src.describe()
    if args.schema_only:
        return
    for k in ("demo", "drug", "reac"):
        if not src.has(k):
            raise SystemExit(f"Required table '{k}' not found. Run with --schema-only and send the "
                             f"folder listing it prints, or pass --base /path/to/the/csv/folder")

    # ------------------------------------------------------------------ DEMOGRAPHIC
    log("Reading DEMOGRAPHIC ...")
    parts = []
    for ch in src.iter("demo", ["pid", "caseid", "cver", "fda_dt", "event_dt", "age", "age_cod",
                                "sex", "occp", "country"], required=["pid"]):
        out = pd.DataFrame({"pid": to_int_id(ch["pid"])})
        if "caseid" in ch:
            cid = (ch["caseid"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True)
                   .str.lstrip("0"))
            out["caseh"] = str_hash40(cid)
        else:
            out["caseh"] = -1
        if "caseid" in ch:
            out.loc[ch["caseid"].isna().values, "caseh"] = -1
        out["cver"] = pd.to_numeric(ch["cver"], errors="coerce") if "cver" in ch else np.nan
        fd = norm_date(ch["fda_dt"]) if "fda_dt" in ch else pd.Series("", index=ch.index)
        out["fda"] = pd.to_numeric(fd, errors="coerce")
        yr = pd.to_numeric(fd.str[:4], errors="coerce")
        out["year"] = yr.where((yr >= 1990) & (yr <= 2035))
        ev = norm_date(ch["event_dt"]) if "event_dt" in ch else pd.Series("", index=ch.index)
        out["event_dt"] = ev.where(ev.str.len() == 8, None)
        out["age_y"] = (age_years(ch["age"], ch["age_cod"] if "age_cod" in ch
                                  else pd.Series("YR", index=ch.index))
                        if "age" in ch else np.nan)
        sx = ch["sex"].astype(str).str.upper().str.strip() if "sex" in ch else pd.Series("", index=ch.index)
        sx = sx.replace({"1": "M", "2": "F", "MALE": "M", "FEMALE": "F"})
        out["sex"] = sx.where(sx.isin(["M", "F"]), "U")
        oc = ch["occp"].astype(str).str.upper().str.strip() if "occp" in ch else pd.Series("", index=ch.index)
        out["hcp"] = np.where(oc.isin(HCP_CODES), 1, np.where(oc.isin(["", "NAN", "NONE"]), -1, 0))
        ct = ch["country"].astype(str).str.upper().str.strip() if "country" in ch else pd.Series("", index=ch.index)
        ct = ct.replace({"UNITED STATES": "US", "USA": "US", "NAN": "", "NONE": ""})
        out["country"] = ct.where(ct != "", "UNK")
        parts.append(out.dropna(subset=["pid"]))
    demo = pd.concat(parts, ignore_index=True)
    del parts
    demo["pid"] = demo["pid"].astype(np.int64)
    demo["cver"] = demo["cver"].fillna(-1)
    demo["fda"] = demo["fda"].fillna(0)
    # one row per primaryid (keep most recent fda date)
    demo = demo.sort_values(["pid", "fda"]).drop_duplicates("pid", keep="last").reset_index(drop=True)
    # reports without a caseid each form their own case
    nocase = demo["caseh"] < 0
    demo.loc[nocase, "caseh"] = -demo.loc[nocase, "pid"] - 1
    NREP = len(demo)
    n_legacy = int((demo["pid"] >= LEGACY_OFFSET).sum())
    log(f"DEMOGRAPHIC: {NREP:,} unique reports ({n_legacy:,} legacy AERS by ISR, "
        f"{NREP - n_legacy:,} FAERS by PRIMARYID)")
    pid_index = pd.Index(demo["pid"].values)

    def rid_of(pids):
        return pid_index.get_indexer(np.asarray(pids, dtype=np.int64))

    # ------------------------------------------------------------------ DRUG (stream)
    log("Reading DRUG (streaming; keeping GLP-1 RA / SGLT2i rows + drug-set signatures) ...")
    all_names = {cls: sum(AGENTS[cls].values(), []) for cls in AGENTS}
    any_rx = re.compile(build_regex(all_names["GLP1"] + all_names["SGLT2"]))
    agent_rx = {(cls, ag): re.compile(build_regex(names))
                for cls in AGENTS for ag, names in AGENTS[cls].items()}
    tgt_parts, sig_parts = [], []
    n_drug_rows = 0
    for ch in src.iter("drug", ["pid", "seq", "role", "drugname", "prod_ai"],
                       required=["pid", "drugname"]):
        n_drug_rows += len(ch)
        pid = to_int_id(ch["pid"])
        dn = ch["drugname"].fillna("").astype(str).str.upper()
        ai = ch["prod_ai"].fillna("").astype(str).str.upper() if "prod_ai" in ch else pd.Series("", index=ch.index)
        ing = ai.where(ai.str.strip() != "", dn).str.replace(r"[^A-Z0-9 ]", " ", regex=True) \
                .str.replace(r"\s+", " ", regex=True).str.strip()
        # drug-set signature (order-independent sum of hashes) for fuzzy deduplication
        sdf = pd.DataFrame({"pid": pid, "ing": ing}).dropna(subset=["pid"]).drop_duplicates()
        sdf["pid"] = sdf["pid"].astype(np.int64)
        sdf["h"] = str_hash40(sdf["ing"])
        sig_parts.append(sdf.groupby("pid")["h"].sum())
        txt = dn + " " + ai
        hit = txt.str.contains(any_rx, regex=True, na=False).values
        if hit.any():
            sub = pd.DataFrame({
                "pid": pid[hit],
                "seq": pd.to_numeric(ch["seq"][hit], errors="coerce") if "seq" in ch else np.nan,
                "role": (ch["role"][hit].fillna("").astype(str).str.upper().str.strip()
                         .replace({"1": "SS", "2": "C", "3": "I"}) if "role" in ch else "SS"),
            })
            t = txt[hit]
            sub["cls"], sub["agent"] = None, None
            for (cls, ag), rx in agent_rx.items():
                m = t.str.contains(rx, regex=True, na=False).values & sub["agent"].isna().values
                sub.loc[m, "cls"] = cls
                sub.loc[m, "agent"] = ag
            tgt_parts.append(sub.dropna(subset=["pid", "cls"]))
    tdrug = pd.concat(tgt_parts, ignore_index=True) if tgt_parts else pd.DataFrame(
        columns=["pid", "seq", "role", "cls", "agent"])
    tdrug["pid"] = tdrug["pid"].astype(np.int64)
    drug_sig = pd.concat(sig_parts).groupby(level=0).sum()
    del sig_parts, tgt_parts
    tdrug["rid"] = rid_of(tdrug["pid"])
    tdrug = tdrug[tdrug["rid"] >= 0]
    has_ps = (tdrug["role"] == "PS").any()
    log(f"DRUG: {n_drug_rows:,} rows read; {len(tdrug):,} GLP-1 RA/SGLT2i rows kept "
        f"(PS role present: {has_ps})")

    # ------------------------------------------------------------------ REACTION (stream)
    log("Reading REACTION (streaming) ...")
    pt_codes = {}
    rid_parts, code_parts, rsig_parts = [], [], []
    for ch in src.iter("reac", ["pid", "pt"], required=["pid", "pt"]):
        pid = to_int_id(ch["pid"])
        pt = ch["pt"].fillna("").astype(str).str.upper().str.strip()
        ok = pid.notna().values & (pt != "").values
        pid, pt = pid[ok].astype(np.int64), pt[ok]
        sdf = pd.DataFrame({"pid": pid.values, "pt": pt.values}).drop_duplicates()
        sdf["h"] = str_hash40(sdf["pt"])
        rsig_parts.append(sdf.groupby("pid")["h"].sum())
        for u in pd.unique(sdf["pt"]):
            if u not in pt_codes:
                pt_codes[u] = len(pt_codes)
        rid = rid_of(sdf["pid"].values)
        code = sdf["pt"].map(pt_codes).values.astype(np.int32)
        keep = rid >= 0
        rid_parts.append(rid[keep].astype(np.int32))
        code_parts.append(code[keep])
    reac_rid = np.concatenate(rid_parts)
    reac_pt = np.concatenate(code_parts)
    del rid_parts, code_parts
    NPT = len(pt_codes)
    key = reac_rid.astype(np.int64) * NPT + reac_pt
    key = np.unique(key)
    reac_rid = (key // NPT).astype(np.int32)
    reac_pt = (key % NPT).astype(np.int32)
    del key
    pt_names = np.empty(NPT, dtype=object)
    for k, v in pt_codes.items():
        pt_names[v] = k
    reac_sig = pd.concat(rsig_parts).groupby(level=0).sum()
    del rsig_parts
    has_reac = np.zeros(NREP, dtype=bool)
    has_reac[reac_rid] = True
    log(f"REACTION: {len(reac_rid):,} unique report-PT pairs, {NPT:,} distinct PTs")

    # ------------------------------------------------------------------ DEDUPLICATION
    log("Deduplicating ...")
    d1 = (demo.sort_values(["caseh", "cver", "fda", "pid"])
              .drop_duplicates("caseh", keep="last"))
    f_d1 = np.zeros(NREP, dtype=bool)
    f_d1[d1.index.values] = True
    dd = demo.loc[f_d1, ["pid", "event_dt", "age_y", "sex", "country", "fda"]].copy()
    dd["dsig"] = dd["pid"].map(drug_sig).fillna(0).astype(np.int64)
    dd["rsig"] = dd["pid"].map(reac_sig).fillna(0).astype(np.int64)
    dd["age_r"] = dd["age_y"].round(0).fillna(-1)
    valid = (dd["event_dt"].notna() & (dd["dsig"] != 0) & (dd["rsig"] != 0)
             & ((dd["age_r"] >= 0) | (dd["sex"] != "U")))
    v = dd[valid].sort_values(["fda", "pid"])
    dup = v.duplicated(subset=["event_dt", "age_r", "sex", "country", "dsig", "rsig"], keep="last")
    f_d2 = f_d1.copy()
    f_d2[v.index[dup.values]] = False
    n_all, n_d1, n_d2 = NREP, int(f_d1.sum()), int(f_d2.sum())
    is_leg = demo["pid"].values >= LEGACY_OFFSET
    faers_cases = demo.loc[~is_leg & (demo["caseh"].values >= 0), "caseh"]
    leg_cases = demo.loc[is_leg & (demo["caseh"].values >= 0), "caseh"]
    dedup_diag = dict(faers_reports=int((~is_leg).sum()), faers_unique_cases=int(faers_cases.nunique()),
                      legacy_reports=int(is_leg.sum()), legacy_unique_cases=int(leg_cases.nunique()),
                      legacy_cases_also_in_faers=int(pd.Index(leg_cases.unique()).isin(faers_cases.unique()).sum()))
    log(f"Dedup check: {dedup_diag}")
    log(f"Reports: all={n_all:,}; after caseid dedup={n_d1:,}; after fuzzy dedup={n_d2:,}")
    del dd, v, d1

    # ------------------------------------------------------------------ REPORT-LEVEL FLAGS
    def flag(mask_rows):
        f = np.zeros(NREP, dtype=bool)
        f[tdrug.loc[mask_rows, "rid"].values] = True
        return f

    susp = tdrug["role"].isin(["PS", "SS"])
    glp1_susp = flag((tdrug["cls"] == "GLP1") & susp)
    sglt2_susp = flag((tdrug["cls"] == "SGLT2") & susp)
    glp1_ps = flag((tdrug["cls"] == "GLP1") & (tdrug["role"] == "PS"))
    glp1_any = flag(tdrug["cls"] == "GLP1")
    sglt2_any = flag(tdrug["cls"] == "SGLT2")
    hcp = demo["hcp"].values == 1
    year = demo["year"].fillna(0).values.astype(int)

    # diabetes indication for the suspect GLP-1/SGLT2 drug
    diab = np.zeros(NREP, dtype=bool)
    indi_available = src.has("indi")
    if indi_available:
        log("Reading INDICATION (target reports only) ...")
        tset = set(tdrug["pid"].unique())
        ip = []
        for ch in src.iter("indi", ["pid", "indi_seq", "indi_pt"], required=["pid", "indi_pt"]):
            pid = to_int_id(ch["pid"])
            m = pid.isin(tset).values
            if m.any():
                ip.append(pd.DataFrame({
                    "pid": pid[m].astype(np.int64).values,
                    "seq": pd.to_numeric(ch["indi_seq"][m], errors="coerce").values
                    if "indi_seq" in ch else np.nan,
                    "indi": ch["indi_pt"][m].fillna("").str.upper().values}))
        if ip:
            ind = pd.concat(ip, ignore_index=True)
            ind = ind[ind["indi"].str.contains("DIABET", na=False)
                      & ~ind["indi"].str.contains("INSIPIDUS", na=False)]
            sd = tdrug[susp][["pid", "seq", "rid"]]
            if ind["seq"].notna().any() and sd["seq"].notna().any():
                mm = sd.merge(ind[["pid", "seq"]].drop_duplicates(), on=["pid", "seq"])
            else:
                mm = sd.merge(ind[["pid"]].drop_duplicates(), on="pid")
            diab[mm["rid"].values] = True
        log(f"Diabetes-indicated target reports: {int(diab.sum()):,}")

    # scenario definitions: (background mask, exposed mask, is_comparator)
    comp_base = f_d2 & (glp1_susp ^ sglt2_susp) & ~(glp1_any & sglt2_any)
    scen = {
        "S0": (f_d2, glp1_susp, False),
        "S1": (f_d1, glp1_susp, False),
        "S2": (np.ones(NREP, dtype=bool), glp1_susp, False),
        "S4": (f_d2 & hcp, glp1_susp, False),
        "S5": (comp_base, glp1_susp, True),
    }
    if has_ps:
        scen["S3"] = (f_d2 & ~(glp1_any & ~glp1_ps), glp1_ps, False)
    if indi_available and diab.any():
        scen["S6"] = (comp_base & diab, glp1_susp, True)
    scen["S7"] = (comp_base & hcp, glp1_susp, True)
    scen = {k: scen[k] for k, _ in SCENARIOS if k in scen}
    SCEN_DESC = dict(SCENARIOS)
    log(f"Scenarios available: {list(scen)}")

    # ------------------------------------------------------------------ ALL-PT DISPROPORTIONALITY
    def all_pt(bg, exp, comp=False):
        bg = bg & has_reac
        m = bg[reac_rid]
        tot = np.bincount(reac_pt[m], minlength=NPT)
        me = m & exp[reac_rid]
        a = np.bincount(reac_pt[me], minlength=NPT)
        N, n1 = int(bg.sum()), int((bg & exp).sum())
        keep = a >= MIN_CASES
        a_, tot_ = a[keep].astype(float), tot[keep].astype(float)
        b_, c_ = n1 - a_, tot_ - a_
        d_ = N - n1 - c_
        st = disp_stats(a_, b_, c_, d_)
        df = pd.DataFrame({"pt": pt_names[keep], "a": a_, "b": b_, "c": c_, "d": d_, **st})
        df["sig_ROR"] = df["ROR_lo"] > 1
        df["sig_PRR"] = (df["PRR"] >= 2) & (df["chi2"] >= 4)
        df["sig_IC"] = df["IC025"] > 0
        # In an active-comparator design the exposed group is most of the background, which caps
        # the IC (at log2(N/n_exposed)) and the PRR; the ROR is the appropriate measure there.
        df["signal"] = df["sig_ROR"] if comp else (df["sig_ROR"] & df["sig_PRR"] & df["sig_IC"])
        return df.sort_values("IC025", ascending=False), N, n1

    log("All-PT disproportionality per scenario ...")
    allpt, scen_n = {}, {}
    for s, (bg, ex, comp) in scen.items():
        df, N, n1 = all_pt(bg, ex, comp)
        allpt[s] = df
        scen_n[s] = (N, n1)
        df.to_csv(os.path.join(OUT, "tables", f"allPT_{s}.csv"), index=False)
        log(f"  {s}: N={N:,}, exposed={n1:,}, PTs tested={len(df):,}, signals={int(df.signal.sum()):,}")
    sglt2_all, _, _ = all_pt(f_d2, sglt2_susp)
    sglt2_all.to_csv(os.path.join(OUT, "tables", "allPT_SGLT2_S0.csv"), index=False)

    # robustness of the full signal set relative to S0
    s0_set = set(allpt["S0"].loc[allpt["S0"].signal, "pt"])
    rob_rows = []
    for s, df in allpt.items():
        ss = set(df.loc[df.signal, "pt"])
        inter, union = len(ss & s0_set), len(ss | s0_set)
        rob_rows.append(dict(scenario=s, description=SCEN_DESC[s], N=scen_n[s][0],
                             exposed=scen_n[s][1], pts_tested=len(df), signals=len(ss),
                             jaccard_vs_S0=inter / union if union else np.nan,
                             retained_from_S0=inter / len(s0_set) if s0_set else np.nan))
    robust = pd.DataFrame(rob_rows)
    robust.to_csv(os.path.join(OUT, "tables", "robustness_all_pt.csv"), index=False)
    noncomp = [s for s in allpt if not scen[s][2]]
    core = set.intersection(*[set(allpt[s].loc[allpt[s].signal, "pt"]) for s in noncomp]) if noncomp else set()

    # ------------------------------------------------------------------ PRE-SPECIFIED EVENTS
    log("Pre-specified events ...")
    ev_flag, ev_found = {}, {}
    for e, spec in EVENTS.items():
        codes = [pt_codes[p] for p in spec["pts"] if p in pt_codes]
        ev_found[e] = [p for p in spec["pts"] if p in pt_codes]
        f = np.zeros(NREP, dtype=bool)
        if codes:
            f[reac_rid[np.isin(reac_pt, codes)]] = True
        ev_flag[e] = f

    ev_rows = []
    for s, (bg, ex, comp) in scen.items():
        bgr = bg & has_reac
        for e, f in ev_flag.items():
            a = int((bgr & ex & f).sum()); b = int((bgr & ex & ~f).sum())
            c = int((bgr & ~ex & f).sum()); d = int((bgr & ~ex & ~f).sum())
            st = {k: float(np.asarray(v).ravel()[0]) for k, v in disp_stats([a], [b], [c], [d]).items()}
            ev_rows.append(dict(scenario=s, event=e, kind=EVENTS[e]["kind"], a=a, b=b, c=c, d=d, **st,
                                signal_all3=bool(a >= MIN_CASES and st["ROR_lo"] > 1 and (comp or (
                                    st["PRR"] >= 2 and st["chi2"] >= 4 and st["IC025"] > 0))),
                                ror_sig=bool(a >= MIN_CASES and st["ROR_lo"] > 1)))
    ev = pd.DataFrame(ev_rows)
    # SGLT2i vs full database (primary scenario) for context
    sg_rows = []
    bgr = f_d2 & has_reac
    for e, f in ev_flag.items():
        a = int((bgr & sglt2_susp & f).sum()); b = int((bgr & sglt2_susp & ~f).sum())
        c = int((bgr & ~sglt2_susp & f).sum()); d = int((bgr & ~sglt2_susp & ~f).sum())
        st = {k: float(np.asarray(v).ravel()[0]) for k, v in disp_stats([a], [b], [c], [d]).items()}
        sg_rows.append(dict(event=e, a=a, **st))
    ev_sglt2 = pd.DataFrame(sg_rows)
    ev.to_csv(os.path.join(OUT, "tables", "events_by_scenario.csv"), index=False)
    ev_sglt2.to_csv(os.path.join(OUT, "tables", "events_SGLT2_vs_database.csv"), index=False)

    # ------------------------------------------------------------------ ADJUSTED (comparator)
    log("Adjusted reporting odds ratios (logistic regression) ...")
    adj_rows, sens_rows = [], []
    try:
        import statsmodels.api as sm
        have_sm = True
    except Exception:
        have_sm = False
        log("  statsmodels not available - adjusted analysis skipped")
    if have_sm:
        age = demo["age_y"].values
        agegrp = np.select([np.isnan(age), age < 18, age < 45, age < 65], ["unk", "<18", "18-44", "45-64"], "65+")
        yr = demo["year"].values
        yrgrp = np.select([np.isnan(yr), yr <= 2017, yr <= 2020, yr <= 2022], ["unk", "<=2017", "2018-20", "2021-22"], ">=2023")
        region = np.where(demo["country"].values == "US", "US",
                          np.where(demo["country"].values == "UNK", "unk", "nonUS"))
        rep = np.select([demo["hcp"].values == 1, demo["hcp"].values == 0], ["HCP", "nonHCP"], "unk")
        blocks_ref = [("age", agegrp, "45-64"), ("sex", demo["sex"].values, "F"),
                      ("rep", rep, "HCP"), ("yr", yrgrp, None), ("reg", region, "US")]

        def fit_or(y, x1, blocks):
            X = np.column_stack([np.ones(len(y)), x1] + blocks) if blocks else np.column_stack([np.ones(len(y)), x1])
            keepc = [j for j in range(X.shape[1]) if j < 2 or
                     ((X[:, j] * y).sum() > 0 and (X[:, j] * (1 - y)).sum() > 0)]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fit = sm.Logit(y, X[:, keepc]).fit(disp=0, maxiter=200)
            bta, se = fit.params[1], fit.bse[1]
            return (float(np.exp(bta)), float(np.exp(bta - 1.96 * se)), float(np.exp(bta + 1.96 * se)),
                    float(fit.pvalues[1]), bool(fit.mle_retvals.get("converged", True)))

        for s in [x for x in ("S5", "S6", "S7") if x in scen]:
            bg, ex, _ = scen[s]
            idx = np.where(bg & has_reac)[0]
            x1 = ex[idx].astype(float)
            blocks = {}
            for name, arr, ref in blocks_ref:
                dm = pd.get_dummies(pd.Series(arr[idx], name=name), prefix=name, dtype=float)
                r = f"{name}_{ref}" if ref is not None and f"{name}_{ref}" in dm else dm.columns[0]
                dm = dm.drop(columns=[r])
                dm = dm.loc[:, dm.std() > 0]
                blocks[name] = dm.values
            for e, f in ev_flag.items():
                y = f[idx].astype(float)
                n_e1, n_e0 = int(y[x1 == 1].sum()), int(y[x1 == 0].sum())
                row = dict(scenario=s, event=e, cases_GLP1=n_e1, cases_SGLT2=n_e0,
                           aOR=np.nan, aOR_lo=np.nan, aOR_hi=np.nan, p=np.nan, converged=np.nan)
                if n_e1 >= 5 and n_e0 >= 5:
                    try:
                        o = fit_or(y, x1, [v for v in blocks.values() if v.shape[1]])
                        row.update(aOR=o[0], aOR_lo=o[1], aOR_hi=o[2], p=o[3], converged=o[4])
                        if s == "S5":   # which covariate moves the estimate?
                            for label, use in [("crude", [])] + [(f"+{k}", [k]) for k in blocks] + [("full", list(blocks))]:
                                oo = fit_or(y, x1, [blocks[k] for k in use if blocks[k].shape[1]])
                                sens_rows.append(dict(event=e, model=label, OR=oo[0], lo=oo[1], hi=oo[2]))
                    except Exception as exc:
                        log(f"  {s}/{e}: model failed ({exc.__class__.__name__})")
                adj_rows.append(row)
    adj = pd.DataFrame(adj_rows, columns=["scenario", "event", "cases_GLP1", "cases_SGLT2",
                                          "aOR", "aOR_lo", "aOR_hi", "p", "converged"])
    adj.to_csv(os.path.join(OUT, "tables", "events_adjusted_comparator.csv"), index=False)
    sens = pd.DataFrame(sens_rows, columns=["event", "model", "OR", "lo", "hi"])
    sens.to_csv(os.path.join(OUT, "tables", "adjustment_sensitivity_S5.csv"), index=False)

    yc = pd.Series(year[(year > 0) & f_d2]).value_counts().sort_index()
    good = yc[yc >= 10000]
    data_y0, data_y1 = (int(good.index.min()), int(good.index.max())) if len(good) else (None, None)
    last_partial = bool(len(good) >= 2 and good.iloc[-1] < 0.85 * good.iloc[-2])
    log(f"Data period: {data_y0}-{data_y1}{' (last year looks partial)' if last_partial else ''}")

    # ------------------------------------------------------------------ TEMPORAL (cumulative IC)
    log("Cumulative IC over time ...")
    bg0, ex0, _ = scen["S0"]
    bgr = bg0 & has_reac & (year >= (data_y0 or 1))
    years = np.arange(year[bgr].min(), year[bgr].max() + 1) if bgr.any() else np.array([])
    temp_rows = []
    for e, f in ev_flag.items():
        cum = np.zeros(4)
        for y in years:
            sel = bgr & (year == y)
            cum += [int((sel & ex0 & f).sum()), int((sel & ex0).sum()),
                    int((sel & f).sum()), int(sel.sum())]
            a, n1, ne, N = cum
            if N == 0 or n1 == 0:      # start once the drug class has reports
                continue
            E = n1 * ne / N
            ic = np.log2((a + 0.5) / (E + 0.5))
            temp_rows.append(dict(event=e, year=int(y), a=int(a), E=E, IC=ic,
                                  IC025=ic - 3.3 * (a + 0.5) ** -0.5 - 2 * (a + 0.5) ** -1.5,
                                  IC975=ic + 2.4 * (a + 0.5) ** -0.5 - 0.5 * (a + 0.5) ** -1.5))
    temporal = pd.DataFrame(temp_rows)
    temporal.to_csv(os.path.join(OUT, "tables", "temporal_cumulative_IC.csv"), index=False)
    first_year = {}
    for e in EVENTS:
        t = temporal[(temporal.event == e) & (temporal.IC025 > 0) & (temporal.a >= MIN_CASES)]
        first_year[e] = int(t.year.min()) if len(t) else None

    # ------------------------------------------------------------------ TIME TO ONSET
    tto_rows, tto_data = [], {}
    if src.has("ther"):
        log("Reading THERAPY (target reports only) for time-to-onset ...")
        tset = set(tdrug["pid"].unique())
        tp = []
        for ch in src.iter("ther", ["pid", "ther_seq", "start_dt"], required=["pid", "start_dt"]):
            pid = to_int_id(ch["pid"])
            m = pid.isin(tset).values
            if m.any():
                tp.append(pd.DataFrame({
                    "pid": pid[m].astype(np.int64).values,
                    "seq": pd.to_numeric(ch["ther_seq"][m], errors="coerce").values
                    if "ther_seq" in ch else np.nan,
                    "start": norm_date(ch["start_dt"][m]).values}))
        if tp:
            th = pd.concat(tp, ignore_index=True)
            th = th[th["start"].str.len() == 8]
            th["start"] = pd.to_datetime(th["start"], format="%Y%m%d", errors="coerce")
            th = th.dropna(subset=["start"])
            sd = tdrug[susp][["pid", "seq", "rid", "cls"]]
            if th["seq"].notna().any() and sd["seq"].notna().any():
                mm = sd.merge(th, on=["pid", "seq"])
            else:
                mm = sd.merge(th[["pid", "start"]], on="pid")
            mm = mm.groupby(["rid", "cls"], as_index=False)["start"].min()
            evd = pd.to_datetime(demo["event_dt"], format="%Y%m%d", errors="coerce")
            mm["event"] = evd.values[mm["rid"].values]
            mm["tto"] = (mm["event"] - mm["start"]).dt.days
            mm = mm[(mm["tto"] >= 0) & (mm["tto"] <= 3650) & f_d2[mm["rid"].values]]
            for e, f in ev_flag.items():
                for cls in ("GLP1", "SGLT2"):
                    x = mm.loc[(mm["cls"] == cls) & f[mm["rid"].values], "tto"].values.astype(float)
                    tto_data[(e, cls)] = x
                    row = dict(event=e, cls=cls, n=len(x))
                    if len(x) >= 10:
                        row.update(median=float(np.median(x)), q1=float(np.percentile(x, 25)),
                                   q3=float(np.percentile(x, 75)))
                        xx = x + 0.5
                        shape = stats.weibull_min.fit(xx, floc=0)[0]
                        bs = []
                        xs = xx if len(xx) <= 3000 else rng.choice(xx, 3000, replace=False)
                        for _ in range(BOOTSTRAP_B):
                            bs.append(stats.weibull_min.fit(rng.choice(xs, len(xs), replace=True), floc=0)[0])
                        row.update(beta=float(shape), beta_lo=float(np.percentile(bs, 2.5)),
                                   beta_hi=float(np.percentile(bs, 97.5)))
                    tto_rows.append(row)
    tto = pd.DataFrame(tto_rows, columns=["event", "cls", "n", "median", "q1", "q3", "beta", "beta_lo", "beta_hi"])
    tto.to_csv(os.path.join(OUT, "tables", "time_to_onset.csv"), index=False)

    # ------------------------------------------------------------------ DESCRIPTIVES
    log("Descriptive statistics ...")
    serious = np.zeros(NREP, dtype=bool)
    death = np.zeros(NREP, dtype=bool)
    outc_available = src.has("outc")
    if outc_available:
        tset = set(tdrug["pid"].unique())
        for ch in src.iter("outc", ["pid", "outc"], required=["pid", "outc"]):
            pid = to_int_id(ch["pid"])
            m = pid.isin(tset).values
            if m.any():
                r = rid_of(pid[m].astype(np.int64).values)
                oc = ch["outc"][m].fillna("").astype(str).str.upper().str.strip().values
                ok = r >= 0
                serious[r[ok & np.isin(oc, ["DE", "LT", "HO", "DS", "CA", "RI"])]] = True
                death[r[ok & (oc == "DE")]] = True

    def describe_group(mask):
        m = mask & f_d2 & has_reac
        n = int(m.sum())
        age = demo["age_y"].values[m]
        d = dict(n=n,
                 female=pct((demo["sex"].values[m] == "F").sum(), n),
                 male=pct((demo["sex"].values[m] == "M").sum(), n),
                 age_median=float(np.nanmedian(age)) if np.isfinite(age).any() else np.nan,
                 age_q1=float(np.nanpercentile(age, 25)) if np.isfinite(age).any() else np.nan,
                 age_q3=float(np.nanpercentile(age, 75)) if np.isfinite(age).any() else np.nan,
                 age_missing=pct(np.isnan(age).sum(), n),
                 hcp=pct((demo["hcp"].values[m] == 1).sum(), n),
                 us=pct((demo["country"].values[m] == "US").sum(), n),
                 serious=pct(serious[m].sum(), n) if outc_available else np.nan,
                 death=pct(death[m].sum(), n) if outc_available else np.nan,
                 year_min=int(year[m][year[m] > 0].min()) if (year[m] > 0).any() else None,
                 year_max=int(year[m][year[m] > 0].max()) if (year[m] > 0).any() else None)
        return d

    desc = {"GLP1": describe_group(glp1_susp), "SGLT2": describe_group(sglt2_susp)}
    agent_counts = {}
    for cls in AGENTS:
        sub = tdrug[(tdrug.cls == cls) & susp & f_d2[tdrug["rid"].values]]
        agent_counts[cls] = sub.drop_duplicates(["rid", "agent"])["agent"].value_counts().to_dict()
    yr_counts = pd.DataFrame({
        "year": years,
        "GLP1": [int((glp1_susp & f_d2 & (year == y)).sum()) for y in years],
        "SGLT2": [int((sglt2_susp & f_d2 & (year == y)).sum()) for y in years],
        "all": [int((f_d2 & has_reac & (year == y)).sum()) for y in years]})
    yr_counts.to_csv(os.path.join(OUT, "tables", "reports_per_year.csv"), index=False)
    pd.DataFrame(desc).to_csv(os.path.join(OUT, "tables", "table1_descriptives.csv"))

    # ------------------------------------------------------------------ FIGURES
    log("Figures ...")
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "xtick.direction": "out", "ytick.direction": "out", "axes.titlelocation": "left",
        "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    figs = {}

    def save(fig, name):
        p = os.path.join(OUT, "figures", name)
        fig.savefig(p)
        fig.savefig(os.path.join(OUT, "paper", "figures", name))
        plt.close(fig)
        figs[name] = p

    ev_order = list(EVENTS)

    # Fig 1: reports per year
    if len(yr_counts):
        fig, ax = plt.subplots(figsize=(3.5, 2.4))
        ax.plot(yr_counts.year, yr_counts.GLP1, "-o", color=C_GLP1, ms=3, lw=1.3)
        ax.plot(yr_counts.year, yr_counts.SGLT2, "--s", color=C_SGLT2, ms=3, lw=1.3)
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(
            lambda v, _: (f"{v/1e3:g}k" if v >= 1000 else f"{v:.0f}")))
        ax.set_ylim(bottom=0)
        ax.set_xlabel("Year FDA received report")
        ax.set_ylabel("Reports (deduplicated)")
        ax.set_title("Annual reports by drug class")
        for yv, lab, col in [(yr_counts.GLP1, "GLP-1 RA", C_GLP1), (yr_counts.SGLT2, "SGLT2i", "#B07800")]:
            ax.annotate(lab, (yr_counts.year.iloc[-1], max(yv.iloc[-1], 1)), xytext=(4, 0),
                        textcoords="offset points", color=col, fontsize=8, va="center")
        ax.margins(x=0.04)
        save(fig, "fig1_reports_per_year.png")

    # Fig 2: forest plot of pre-specified events
    rows = []
    for e in ev_order:
        r0 = ev[(ev.scenario == "S0") & (ev.event == e)].iloc[0]
        rows.append(("vs database (S0)", e, r0.ROR, r0.ROR_lo, r0.ROR_hi, int(r0.a)))
        if "S5" in scen:
            r5 = ev[(ev.scenario == "S5") & (ev.event == e)].iloc[0]
            rows.append(("vs SGLT2i, crude (S5)", e, r5.ROR, r5.ROR_lo, r5.ROR_hi, int(r5.a)))
        if len(adj):
            ra = adj[(adj.scenario == "S5") & (adj.event == e)]
            if len(ra) and np.isfinite(ra.iloc[0].aOR):
                rows.append(("vs SGLT2i, adjusted (S5)", e, ra.iloc[0].aOR, ra.iloc[0].aOR_lo,
                             ra.iloc[0].aOR_hi, int(ra.iloc[0].cases_GLP1)))
    fp = pd.DataFrame(rows, columns=["est", "event", "or", "lo", "hi", "a"])
    fp = fp[(fp.a >= MIN_CASES) & np.isfinite(fp["or"]) & (fp["or"] > 0)]
    if len(fp):
        styles = {"vs database (S0)": (C_BLACK, "o"), "vs SGLT2i, crude (S5)": (C_GLP1, "s"),
                  "vs SGLT2i, adjusted (S5)": (C_GREEN, "D")}
        fig, ax = plt.subplots(figsize=(3.5, 3.6))
        offs = {"vs database (S0)": -0.22, "vs SGLT2i, crude (S5)": 0.0, "vs SGLT2i, adjusted (S5)": 0.22}
        ypos = {e: i for i, e in enumerate(ev_order)}
        for est, g in fp.groupby("est"):
            col, mk = styles[est]
            y = np.array([ypos[e] for e in g.event]) + offs[est]
            ax.errorbar(g["or"], y, xerr=[g["or"] - g["lo"], g["hi"] - g["or"]], fmt=mk, color=col,
                        ms=3.5, lw=1, capsize=0, label=est)
        ax.axvline(1, color=C_GREY, lw=0.8, ls=":")
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.set_yticks(range(len(ev_order)))
        ax.set_yticklabels([f"{e}{'*' if EVENTS[e]['kind'] == 'positive' else ''}" for e in ev_order])
        ax.invert_yaxis()
        if any(EVENTS[e]["kind"] == "positive" for e in ev_order):
            npos = sum(EVENTS[e]["kind"] == "interest" for e in ev_order)
            ax.axhline(npos - 0.5, color=C_GREY, lw=0.5)
        ax.set_xlabel("Reporting odds ratio (log scale)")
        ax.set_title("Estimates by reference group")
        ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.17), ncol=1, handletextpad=0.3)
        ax.margins(x=0.06)
        save(fig, "fig2_forest_prespecified.png")

    # Fig 3: robustness heatmap (events x scenarios) + all-PT signal retention
    sc_list = list(scen)
    mat = np.full((len(ev_order), len(sc_list)), np.nan)
    sigm = np.zeros_like(mat, dtype=bool)
    for i, e in enumerate(ev_order):
        for j, s in enumerate(sc_list):
            r = ev[(ev.scenario == s) & (ev.event == e)].iloc[0]
            if r.a >= MIN_CASES:
                mat[i, j] = np.log2(r.ROR)
                sigm[i, j] = (r.ROR_lo > 1) or (r.ROR_hi < 1)
    fig = plt.figure(figsize=(7.2, 3.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.1, 1], wspace=0.45)
    ax = fig.add_subplot(gs[0])
    vmax = np.nanmax(np.abs(mat)) if np.isfinite(mat).any() else 1
    vmax = max(vmax, 0.5)
    im = ax.imshow(mat, cmap="RdBu_r", norm=TwoSlopeNorm(0, -vmax, vmax), aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if np.isfinite(mat[i, j]):
                val = 2 ** mat[i, j]
                txt = (f"{val:.1g}" if val < 0.1 else f"{val:.2g}") + ("*" if sigm[i, j] else "")
                col = "white" if abs(mat[i, j]) > 0.6 * vmax else "black"
                ax.text(j, i, txt, ha="center", va="center", fontsize=7, color=col)
            else:
                ax.text(j, i, "n.d.", ha="center", va="center", fontsize=7, color=C_GREY)
    ax.set_xticks(range(len(sc_list)))
    ax.set_xticklabels(sc_list)
    ax.set_yticks(range(len(ev_order)))
    ax.set_yticklabels(ev_order)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("ROR by analytic scenario")
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
    cb.set_label("ROR (log$_2$ colour; 1 = centre)", fontsize=7)
    cb.ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{2**v:.2g}"))
    ax.text(-0.02, 1.08, "a", transform=ax.transAxes, fontweight="bold", fontsize=10, ha="right")
    ax2 = fig.add_subplot(gs[1])
    rb = robust.set_index("scenario").loc[sc_list]
    ax2.bar(range(len(sc_list)), rb["signals"], color=[C_GLP1 if not scen[s][2] else C_SGLT2 for s in sc_list])
    for j, s in enumerate(sc_list):
        ax2.text(j, rb.loc[s, "signals"], f" {rb.loc[s, 'retained_from_S0']*100:.0f}%",
                 ha="center", va="bottom", fontsize=7, rotation=90)
    ax2.set_xticks(range(len(sc_list)))
    ax2.set_xticklabels(sc_list)
    ax2.set_ylabel("Signals (PTs)")
    ax2.set_title("Share of S0 signals kept (%)")
    ax2.margins(y=0.25)
    ax2.text(-0.02, 1.08, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10, ha="right")
    save(fig, "fig3_robustness.png")

    # Fig 4: cumulative IC over time
    if len(temporal):
        n = len(ev_order)
        ncol = 4
        nrow = int(np.ceil(n / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(7.2, 1.75 * nrow), sharex=True)
        axes = np.atleast_1d(axes).ravel()
        for k, e in enumerate(ev_order):
            ax = axes[k]
            t = temporal[temporal.event == e]
            ax.fill_between(t.year, t.IC025, t.IC975, color=C_GLP1, alpha=0.25, lw=0)
            ax.plot(t.year, t.IC, color=C_GLP1, lw=1.2)
            ax.axhline(0, color=C_GREY, lw=0.7, ls=":")
            if first_year.get(e):
                fy = first_year[e]
                ax.plot([fy], [t.loc[t.year == fy, "IC"].iloc[0]], "v", color=C_BLACK, ms=4)
            ax.set_title(e, fontsize=8)
            ax.margins(x=0.03, y=0.1)
            if k % ncol == 0:
                ax.set_ylabel("IC (95% CrI)", fontsize=8)
        for k in range(n, len(axes)):
            axes[k].axis("off")
        for ax in axes[-ncol:]:
            ax.tick_params(axis="x", rotation=45)
        fig.tight_layout()
        save(fig, "fig4_cumulative_IC.png")

    # Fig 5: time to onset ECDFs (events with enough data)
    show = [e for e in ev_order if max(len(tto_data.get((e, "GLP1"), [])),
                                       len(tto_data.get((e, "SGLT2"), []))) >= 20][:4]
    if show:
        fig, axes = plt.subplots(1, len(show), figsize=(7.2, 2.3), sharey=True)
        axes = np.atleast_1d(axes)
        for ax, e in zip(axes, show):
            ns = []
            for cls, col, ls in [("GLP1", C_GLP1, "-"), ("SGLT2", C_SGLT2, "--")]:
                x = np.sort(tto_data.get((e, cls), np.array([])))
                ns.append(len(x))
                if len(x) >= 5:
                    ax.step(x + 1, np.arange(1, len(x) + 1) / len(x), where="post", color=col, ls=ls,
                            lw=1.2, label=CLASS_LABEL[cls])
            ax.set_xscale("log")
            ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
            ax.set_title(f"{e}\nn = {ns[0]:,} vs {ns[1]:,}", fontsize=8)
            ax.set_xlabel("Days to onset + 1", fontsize=8)
        axes[0].set_ylabel("Cumulative fraction", fontsize=8)
        h, l = axes[0].get_legend_handles_labels()
        fig.tight_layout(rect=[0, 0.1, 1, 1])
        fig.legend(h, l, loc="lower center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, 0.0))
        save(fig, "fig5_time_to_onset.png")

    # ------------------------------------------------------------------ RESULTS JSON
    runtime_min = (time.time() - t0) / 60
    try:
        import resource
        peak_gb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2
    except Exception:
        peak_gb = float("nan")

    def ev_get(s, e):
        r = ev[(ev.scenario == s) & (ev.event == e)]
        return r.iloc[0] if len(r) else None

    def adj_get(s, e):
        r = adj[(adj.scenario == s) & (adj.event == e)] if len(adj) else []
        return r.iloc[0] if len(r) and np.isfinite(r.iloc[0].aOR) else None

    score = {}
    for e in EVENTS:
        score[e] = int(sum(bool(ev_get(s, e).ror_sig) for s in scen))

    pc_check = []
    for e, spec in EVENTS.items():
        if spec["kind"] != "positive":
            continue
        r = adj_get("S5", e)
        est = (r.aOR, r.aOR_lo, r.aOR_hi) if r is not None else (
            (ev_get("S5", e).ROR, ev_get("S5", e).ROR_lo, ev_get("S5", e).ROR_hi) if "S5" in scen else (np.nan,) * 3)
        if spec["expected"] == "GLP1":
            ok = est[1] > 1
        else:
            ok = est[2] < 1
        pc_check.append(dict(event=e, expected=spec["expected"], est=est, ok=bool(ok)))

    results = dict(
        n_reports_all=n_all, n_dedup1=n_d1, n_dedup2=n_d2, n_drug_rows=n_drug_rows,
        n_pairs=int(len(reac_rid)), n_pts=NPT, desc=desc, agent_counts=agent_counts,
        scenarios={s: dict(desc=SCEN_DESC[s], N=scen_n[s][0], exposed=scen_n[s][1]) for s in scen},
        robustness=robust.to_dict(orient="records"), n_core_signals=len(core),
        first_signal_year=first_year, robustness_score=score,
        positive_controls=[dict(event=p["event"], expected=p["expected"], ok=p["ok"],
                                est=[float(x) for x in p["est"]]) for p in pc_check],
        events_not_found={e: [p for p in EVENTS[e]["pts"] if p not in ev_found[e]] for e in EVENTS},
        runtime_min=runtime_min, peak_ram_gb=peak_gb, has_ps=bool(has_ps),
        indication_available=bool(indi_available), outcome_available=bool(outc_available),
        dedup_check=dedup_diag, data_y0=data_y0, data_y1=data_y1, last_year_partial=last_partial)
    with open(os.path.join(OUT, "results.json"), "w") as fh:
        json.dump(results, fh, indent=2, default=lambda o: o.item() if isinstance(o, np.generic) else str(o))

    # ------------------------------------------------------------------ PAPER (LaTeX)
    log("Writing paper ...")
    write_paper(OUT, results, ev, ev_sglt2, adj, robust, tto, desc, agent_counts, scen, figs,
                score, pc_check, first_year, core, sens)
    write_readus(OUT)
    with open(os.path.join(OUT, "run_log.txt"), "w") as fh:
        fh.write("\n".join(LOG_LINES))
    log(f"Done in {runtime_min:.1f} min (peak RAM ~{peak_gb:.1f} GB). Outputs in {OUT}")


# =============================================================================
# PAPER WRITER
# =============================================================================
def lc(e):
    """Lower-case an event name for running text, keeping acronyms (GI, DKA)."""
    return e if re.search(r"[A-Z]{2}", e) else e.lower()


def tex_escape(s):
    return (str(s).replace("\\", "\\textbackslash{}").replace("&", "\\&").replace("%", "\\%")
            .replace("_", "\\_").replace("#", "\\#").replace("$", "\\$"))


def write_paper(OUT, R, ev, ev_sglt2, adj, robust, tto, desc, agent_counts, scen, figs,
                score, pc_check, first_year, core, sens=None):
    g, s2 = desc["GLP1"], desc["SGLT2"]
    nscen = len(scen)
    y0 = R.get("data_y0") or "?"
    y1 = R.get("data_y1") or "?"
    y1_txt = f"{y1} (partial year)" if R.get("last_year_partial") else f"{y1}"

    def evrow(s, e):
        r = ev[(ev.scenario == s) & (ev.event == e)]
        return r.iloc[0] if len(r) else None

    def adjrow(s, e):
        if not len(adj):
            return None
        r = adj[(adj.scenario == s) & (adj.event == e)]
        return r.iloc[0] if len(r) and np.isfinite(r.iloc[0].aOR) else None

    interest = [e for e in EVENTS if EVENTS[e]["kind"] == "interest"]
    positives = [e for e in EVENTS if EVENTS[e]["kind"] == "positive"]
    s0_sig_int = [e for e in interest if evrow("S0", e) is not None and evrow("S0", e).signal_all3]
    comp_sig_int = [e for e in interest if (adjrow("S5", e) is not None and adjrow("S5", e).aOR_lo > 1)]
    robust_int = [e for e in interest if score[e] >= nscen - 1]
    pc_ok = sum(p["ok"] for p in pc_check)

    rb = robust.set_index("scenario")
    s0_signals = int(rb.loc["S0", "signals"])
    others = [s for s in rb.index if s != "S0"]
    ret_min = rb.loc[others, "retained_from_S0"].min() * 100 if others else np.nan
    ret_max = rb.loc[others, "retained_from_S0"].max() * 100 if others else np.nan
    jac_min = rb.loc[others, "jaccard_vs_S0"].min() if others else np.nan
    dedup_removed = 100 * (1 - R["n_dedup2"] / R["n_reports_all"])
    d1_removed = 100 * (1 - R["n_dedup1"] / R["n_reports_all"])

    def e_txt(e, s="S0"):
        r = evrow(s, e)
        if r is None or r.a < MIN_CASES:
            return f"{lc(e)} (fewer than {MIN_CASES} cases)"
        return f"{lc(e)} ({int(r.a):,} cases; ROR {fmt_ci(r.ROR, r.ROR_lo, r.ROR_hi)})"

    def a_txt(e):
        r = adjrow("S5", e)
        if r is None:
            return f"{lc(e)} (not estimable)"
        return f"{lc(e)} (aROR {fmt_ci(r.aOR, r.aOR_lo, r.aOR_hi)})"

    def join(lst, empty="no event of interest"):
        lst = list(lst)
        if not lst:
            return empty
        return lst[0] if len(lst) == 1 else ", ".join(lst[:-1]) + " and " + lst[-1]

    # ---------- Tables
    t1 = []
    for lab, k, f in [("Reports, n", "n", lambda v: fmt_n(v)),
                      ("Female, \\%", "female", lambda v: f"{v:.1f}"),
                      ("Age, median (IQR), y", None, None),
                      ("Age missing, \\%", "age_missing", lambda v: f"{v:.1f}"),
                      ("HCP reporter, \\%", "hcp", lambda v: f"{v:.1f}"),
                      ("US reports, \\%", "us", lambda v: f"{v:.1f}"),
                      ("Serious outcome, \\%", "serious", lambda v: f"{v:.1f}"),
                      ("Death, \\%", "death", lambda v: f"{v:.1f}")]:
        if k is None:
            a = f"{g['age_median']:.0f} ({g['age_q1']:.0f}--{g['age_q3']:.0f})" if np.isfinite(g["age_median"]) else "n/a"
            b = f"{s2['age_median']:.0f} ({s2['age_q1']:.0f}--{s2['age_q3']:.0f})" if np.isfinite(s2["age_median"]) else "n/a"
        else:
            a = f(g[k]) if np.isfinite(g[k]) else "n/a"
            b = f(s2[k]) if np.isfinite(s2[k]) else "n/a"
        t1.append(f"{lab} & {a} & {b} \\\\")
    top_g = ", ".join(f"{k} {v:,}" for k, v in list(agent_counts["GLP1"].items())[:3])
    top_s = ", ".join(f"{k} {v:,}" for k, v in list(agent_counts["SGLT2"].items())[:3])

    t2 = []
    for e in EVENTS:
        r0, r5, ra = evrow("S0", e), evrow("S5", e), adjrow("S5", e)
        c0 = fmt_ci(r0.ROR, r0.ROR_lo, r0.ROR_hi) if r0 is not None and r0.a >= MIN_CASES else "--"
        c5 = fmt_ci(r5.ROR, r5.ROR_lo, r5.ROR_hi) if r5 is not None and r5.a >= MIN_CASES else "--"
        ca = fmt_ci(ra.aOR, ra.aOR_lo, ra.aOR_hi) if ra is not None else "--"
        n0 = fmt_n(r0.a) if r0 is not None else "--"
        mark = "$^\\dagger$" if EVENTS[e]["kind"] == "positive" else ""
        t2.append(f"{tex_escape(e)}{mark} & {n0} & {c0} & {c5} & {ca} & {score[e]}/{nscen} \\\\")

    t3 = []
    for s, r in rb.iterrows():
        t3.append(f"{s} & {tex_escape(r.description)} & {fmt_n(r.N)} & {fmt_n(r.exposed)} & "
                  f"{int(r.signals):,} & {r.jaccard_vs_S0:.2f} \\\\")

    def fig_env(name, caption, wide=False):
        if name not in figs:
            return ""
        env = "figure*" if wide else "figure"
        width = "\\textwidth" if wide else "\\columnwidth"
        return (f"\\begin{{{env}}}[t]\n\\centering\n\\includegraphics[width={width}]{{figures/{name}}}\n"
                f"\\caption{{{caption}}}\n\\label{{fig:{name.split('_')[0]}}}\n\\end{{{env}}}\n")

    pc_sent = (f"Positive controls behaved as expected in {pc_ok} of {len(pc_check)} cases in the "
               f"adjusted active-comparator analysis: "
               + "; ".join(f"{lc(p['event'])} (expected higher with "
                           f"{CLASS_LABEL[p['expected']]}; {'confirmed' if p['ok'] else 'not confirmed'})"
                           for p in pc_check) + ".")
    dka0 = evrow("S0", "DKA")
    dka_conf = ""
    if dka0 is not None and dka0.a >= MIN_CASES and dka0.ROR_lo > 1:
        dka_conf = (" Notably, DKA was disproportionately reported for GLP-1 RA against the full "
                    "database (S0), but not against SGLT2i, illustrating confounding by indication when "
                    "the reference group contains few patients with diabetes.")

    tto_lines = []
    for e in interest:
        rr = tto[(tto.event == e) & (tto.cls == "GLP1")]
        if len(rr) and pd.notna(rr.iloc[0].get("median")):
            r = rr.iloc[0]
            tto_lines.append(f"{lc(e)}: median {r['median']:.0f} days (IQR {r.q1:.0f}--{r.q3:.0f}; "
                             f"n={int(r.n)}), Weibull $\\beta$={r.beta:.2f} ({r.beta_lo:.2f}--{r.beta_hi:.2f})")
    tto_sent = ("For GLP-1 RA, time to onset was " + "; ".join(tto_lines) + ". "
                "A Weibull shape parameter below 1 indicates a hazard that decreases with time since start "
                "of therapy (early-onset pattern).") if tto_lines else \
        "Time-to-onset data were insufficient (fewer than 10 reports with valid dates per event)."

    fy_txt = "; ".join(f"{lc(e)} {first_year[e]}" for e in EVENTS if first_year.get(e))
    s6_txt = ""
    if "S6" in scen:
        s6_hits = [e for e in interest if adjrow("S6", e) is not None and adjrow("S6", e).aOR_lo > 1]
        s6_txt = (f" Restricting to reports with a diabetes indication (S6), the adjusted excess remained for "
                  f"{join([lc(e) for e in s6_hits])}.")

    abstract = (
        f"Disproportionality analyses of the FDA Adverse Event Reporting System (FAERS) are published at a "
        f"rapidly growing rate, yet their sensitivity to analytic choices is rarely reported. We built a "
        f"reproducible, CPU-only pipeline and used glucagon-like peptide-1 receptor agonists (GLP-1 RA) as a "
        f"case study, with sodium-glucose cotransporter-2 inhibitors (SGLT2i) as an active comparator. "
        f"After two-stage deduplication ({fmt_n(R['n_reports_all'])} to {fmt_n(R['n_dedup2'])} reports), "
        f"we analysed {fmt_n(g['n'])} GLP-1 RA and {fmt_n(s2['n'])} SGLT2i reports across {nscen} analytic "
        f"scenarios, computing the reporting odds ratio (ROR), proportional reporting ratio and information "
        f"component for all Preferred Terms and for four pre-specified events of interest and four positive "
        f"controls. In the primary analysis, {s0_signals:,} Preferred Terms met all three signal criteria; "
        f"other scenarios retained {ret_min:.0f}--{ret_max:.0f}\\% of them, and {len(core):,} were present in "
        f"every database-reference scenario. Among events of interest, {len(s0_sig_int)} of {len(interest)} were "
        f"signals in the primary analysis and {len(comp_sig_int)} remained elevated against SGLT2i after "
        f"adjustment ({join([lc(e) for e in comp_sig_int])}). {pc_ok} of {len(pc_check)} positive controls "
        f"had the expected direction. Signal sets depend materially on deduplication, reporter type and, above "
        f"all, the choice of reference group; we recommend multi-scenario reporting with an active comparator "
        f"as a minimum standard for FAERS studies.")

    dd = R.get("dedup_check", {})
    dedup_note = ""
    if d1_removed < 1:
        dedup_note = (" The caseid step removed very few reports, indicating that the source files already "
                      "contained close to one version per case"
                      + (f" ({fmt_n(dd['faers_unique_cases'])} unique case identifiers among "
                         f"{fmt_n(dd['faers_reports'])} FAERS reports)" if dd else "") + ".")
    profile_txt = (f"Reporting profiles differed between classes: healthcare professionals submitted "
                   f"{g['hcp']:.0f}\\% of GLP-1 RA reports versus {s2['hcp']:.0f}\\% of SGLT2i reports, "
                   f"{g['us']:.0f}\\% versus {s2['us']:.0f}\\% came from the United States")
    if np.isfinite(g["serious"]):
        profile_txt += (f", and {g['serious']:.0f}\\% versus {s2['serious']:.0f}\\% had a serious outcome")
    profile_txt += "."
    names = {"age": "age group", "sex": "sex", "rep": "reporter type", "yr": "report year",
             "reg": "region"}
    sens_lines = []
    if sens is not None and len(sens):
        for e in interest:
            ss = sens[sens.event == e].set_index("model")
            if "crude" not in ss.index or "full" not in ss.index:
                continue
            cr, fu = ss.loc["crude"], ss.loc["full"]
            flipped = (cr.hi < 1 and fu.lo > 1) or (cr.lo > 1 and fu.hi < 1)
            moved = abs(np.log(fu.OR) - np.log(cr.OR)) > np.log(1.5)
            if flipped or moved:
                single = ss.drop(index=["crude", "full"], errors="ignore")
                key = (np.log(single.OR) - np.log(cr.OR)).abs().idxmax() if len(single) else None
                kname = names.get(key.lstrip("+"), key) if key else "covariates"
                sens_lines.append(
                    f"for {lc(e)} the crude ROR against SGLT2i was {fmt_ci(cr.OR, cr.lo, cr.hi)} and the fully "
                    f"adjusted ROR {fmt_ci(fu.OR, fu.lo, fu.hi)}"
                    + ("; the direction reversed" if flipped else "")
                    + f", and adjustment for {kname} alone produced the largest change "
                      f"({fmt_ci(single.loc[key].OR, single.loc[key].lo, single.loc[key].hi)})")
    sens_txt = ("Adjustment changed some estimates substantially: " + "; ".join(sens_lines) +
                " (Supplementary Table S1). Such changes show that the crude comparison was confounded by "
                "differences in who reported and when, and that the adjusted estimate depends on how well "
                "these factors are captured.") if sens_lines else ""
    s7_txt = ""
    if "S7" in scen:
        s7_hits = [e for e in interest if adjrow("S7", e) is not None and adjrow("S7", e).aOR_lo > 1]
        s7_txt = (f" Among healthcare-professional reports only (S7), the adjusted excess remained for "
                  f"{join([lc(e) for e in s7_hits])}.")
    lim_extra = (f" The data end in {y1}"
                 + (", and the last year is incomplete" if R.get("last_year_partial") else "")
                 + "; events that attracted attention later, and newer agents such as tirzepatide, are "
                   "therefore under-represented.")
    cap1 = "Deduplicated reports per year with a GLP-1 RA or SGLT2i as suspect drug."
    cap2 = ("Reporting odds ratios for pre-specified events. * positive control (below the line). "
            "Bars are 95\\% confidence intervals.")
    cap3 = ("(a) ROR for each pre-specified event under each scenario (* 95\\% CI excludes 1; n.d., "
            "fewer than 3 cases). (b) Number of signals per scenario (all three criteria; ROR only in "
            "active-comparator scenarios); percentages give the share of S0 signals retained. Blue: database reference; orange: SGLT2i reference.")
    cap4 = "Cumulative information component (IC) with 95\\% credibility interval for GLP-1 RA by year of FDA receipt (S0). Triangle: first year with a lower credibility bound above 0."
    cap5 = "Cumulative distribution of time to onset for GLP-1 RA and SGLT2i (n = reports with valid dates, GLP-1 RA vs SGLT2i)."
    F1 = fig_env("fig1_reports_per_year.png", cap1)
    F2 = fig_env("fig2_forest_prespecified.png", cap2)
    F3 = fig_env("fig3_robustness.png", cap3, wide=True)
    F4 = fig_env("fig4_cumulative_IC.png", cap4, wide=True)
    F5 = fig_env("fig5_time_to_onset.png", cap5, wide=True)
    s0_pts = fmt_n(rb.loc["S0", "pts_tested"])
    fy_show = fy_txt if fy_txt else "no event"
    tex = rf"""\documentclass[conference]{{IEEEtran}}
\usepackage{{graphicx}}
\usepackage{{booktabs}}
\usepackage{{amsmath}}
\usepackage{{url}}
\usepackage[hidelinks]{{hyperref}}

\begin{{document}}

\title{{How Robust Are FAERS Disproportionality Signals? A Reproducible Multi-Scenario Analysis of GLP-1 Receptor Agonists with an SGLT2-Inhibitor Active Comparator}}

\author{{\IEEEauthorblockN{{Author One, Author Two}}
\IEEEauthorblockA{{Department, Institution, City, Country\\
Email: author@institution.edu}}}}

\maketitle

\begin{{abstract}}
{abstract}
\end{{abstract}}

\begin{{IEEEkeywords}}
pharmacovigilance, FAERS, disproportionality analysis, GLP-1 receptor agonists, signal detection, reproducibility
\end{{IEEEkeywords}}

\section{{Introduction}}
Spontaneous reporting systems such as FAERS are a cornerstone of post-marketing drug safety. Disproportionality analysis compares how often an adverse event is reported for a drug with how often it is reported for all other drugs, and is used to generate hypotheses (``signals of disproportionate reporting'') rather than to estimate risk \cite{{evans2001,vanpuijenbroek2002,bate1998}}. Because FAERS is public and large, the number of FAERS disproportionality papers has increased sharply, prompting concern about low-quality and redundant studies \cite{{khouri2025,rw2025}}. The READUS-PV guideline was developed to improve the reporting of such analyses \cite{{fusaroli2024}}.

A less discussed problem is that a disproportionality result depends on many analytic choices: how duplicate reports are removed \cite{{hauben2007}}, which drug roles count as exposure, who reported the event, and, most importantly, the reference group. A signal that appears under one set of choices and disappears under another should be interpreted with caution. Yet most published studies report a single analysis.

This paper makes three contributions: (i) an open, CPU-only pipeline that runs end to end on the full FAERS database in a free cloud notebook; (ii) a systematic multi-scenario robustness analysis that quantifies how much the set of detected signals changes with each analytic choice; and (iii) a worked case study of GLP-1 RA, a drug class with intense recent public attention, using SGLT2i, another class of glucose-lowering drugs, as an active comparator and well-established adverse reactions as positive controls.

\section{{Methods}}
\subsection{{Data source and deduplication}}
We used FAERS reports, including legacy AERS reports, received between {y0} and {y1_txt} ({fmt_n(R['n_reports_all'])} reports, {fmt_n(R['n_drug_rows'])} drug records, {fmt_n(R['n_pairs'])} report--event pairs covering {fmt_n(R['n_pts'])} MedDRA Preferred Terms, PTs). Deduplication was done in two stages: (1) for each case identifier we kept the latest case version ({fmt_n(R['n_dedup1'])} reports; {d1_removed:.1f}\% removed); (2) among the remaining reports, those sharing event date, age, sex, reporter country, the full set of drug ingredients and the full set of PTs were treated as duplicates and only the most recently received was kept ({fmt_n(R['n_dedup2'])} reports; {dedup_removed:.1f}\% removed in total).{dedup_note}

\subsection{{Exposure, comparator and events}}
GLP-1 RA exposure was defined as a report listing semaglutide, liraglutide, dulaglutide, exenatide, lixisenatide, albiglutide or tirzepatide (ingredient or brand name) as a primary or secondary suspect drug. SGLT2i (empagliflozin, dapagliflozin, canagliflozin, ertugliflozin, bexagliflozin, sotagliflozin) served as the active comparator: both classes are used mainly in type 2 diabetes, which reduces confounding by indication. We pre-specified four events of interest (acute pancreatitis; gastrointestinal obstruction/gastroparesis; suicidality; ischaemic optic neuropathy) and four positive controls with a known expected direction (nausea/vomiting and gallbladder disease, expected higher with GLP-1 RA; diabetic ketoacidosis and genital mycotic infection, expected higher with SGLT2i). Each event was defined by a fixed list of PTs (supplementary code).

\subsection{{Analytic scenarios}}
Table~\ref{{tab:robust}} lists the scenarios. S0 (primary) used two-stage deduplication, primary or secondary suspect exposure and all other reports as reference. S1 and S2 varied deduplication; S3 restricted exposure to the primary-suspect role; S4 restricted to reports from healthcare professionals; S5 restricted the analysis to reports with GLP-1 RA or SGLT2i (but not both) as suspect, so that SGLT2i reports form the reference group; S6 further restricted S5 to reports with a diabetes indication; S7 restricted S5 to reports from healthcare professionals.

\subsection{{Statistics}}
For every PT with at least {MIN_CASES} exposed cases we computed the ROR with 95\% confidence interval, the PRR with Yates-corrected $\chi^2$ \cite{{evans2001}} and the shrunk information component (IC) with its 95\% credibility interval \cite{{bate1998,noren2013}}. A PT was considered a signal when all three criteria were met (ROR lower bound $>$1; PRR $\geq$2 and $\chi^2\geq$4; IC$_{{025}}>$0). In the active-comparator scenarios (S5--S7) only the ROR criterion was applied, because when the exposed group makes up most of the analysis population the IC cannot exceed $\log_2(N/n_{{\text{{exposed}}}})$; the ROR is the usual measure for such case--non-case comparisons. Agreement between the signal set of each scenario and S0 was summarised by the Jaccard index and the proportion of S0 signals retained. For the pre-specified events we also report a robustness score: the number of scenarios in which the ROR lower bound exceeded 1. In S5--S7 we fitted logistic regression models adjusting for age group, sex, reporter type, report year group and region to obtain adjusted RORs (aROR); in S5 we also added each covariate on its own to identify which one changed the estimate most. The cumulative IC was recomputed for each year of FDA receipt to show when each signal would first have been detected. Time to onset (therapy start to event date) was summarised with medians and the Weibull shape parameter $\beta$ with bootstrap 95\% intervals \cite{{sauzet2013}}. Reporting follows READUS-PV \cite{{fusaroli2024}}. The full analysis ran on a CPU in {R['runtime_min']:.1f} minutes.

\section{{Results}}
\subsection{{Study population}}
Table~\ref{{tab:desc}} describes the {fmt_n(g['n'])} GLP-1 RA and {fmt_n(s2['n'])} SGLT2i reports. The most frequently reported agents were {tex_escape(top_g)} (GLP-1 RA) and {tex_escape(top_s)} (SGLT2i). Fig.~\ref{{fig:fig1}} shows annual report counts. {profile_txt}

\begin{{table}}[t]
\caption{{Characteristics of deduplicated reports}}
\label{{tab:desc}}
\centering
\begin{{tabular}}{{lrr}}
\toprule
 & GLP-1 RA & SGLT2i \\
\midrule
{chr(10).join(t1)}
\bottomrule
\end{{tabular}}
\end{{table}}

{F1}

\subsection{{Pre-specified events}}
In the primary analysis (S0), disproportionate reporting for GLP-1 RA was observed for {join([e_txt(e) for e in s0_sig_int])}. Against SGLT2i after adjustment (S5), the excess remained for {join([a_txt(e) for e in comp_sig_int])}.{s6_txt}{s7_txt} {sens_txt} Events with a signal in at least {nscen-1} of {nscen} scenarios were {join([lc(e) for e in robust_int])} (Table~\ref{{tab:events}}, Fig.~\ref{{fig:fig2}}). {pc_sent}{dka_conf}

\begin{{table*}}[t]
\caption{{Pre-specified events: GLP-1 RA vs full database (S0) and vs SGLT2i (S5). $^\dagger$positive control. Score = scenarios with ROR lower bound $>$1.}}
\label{{tab:events}}
\centering
\begin{{tabular}}{{lrlllc}}
\toprule
Event & Cases (S0) & ROR vs database (S0) & ROR vs SGLT2i (S5) & aROR vs SGLT2i (S5) & Score \\
\midrule
{chr(10).join(t2)}
\bottomrule
\end{{tabular}}
\end{{table*}}

{F2}

\subsection{{Robustness of the full signal set}}
Of {s0_pts} PTs tested in S0, {s0_signals:,} met all three criteria. The other scenarios retained {ret_min:.0f}--{ret_max:.0f}\% of these signals (minimum Jaccard index {jac_min:.2f}; Table~\ref{{tab:robust}}, Fig.~\ref{{fig:fig3}}). Only {len(core):,} PTs were signals in every scenario that used the full database as reference.

\begin{{table*}}[t]
\caption{{Analytic scenarios and agreement of their signal sets with the primary analysis (S0)}}
\label{{tab:robust}}
\centering
\begin{{tabular}}{{lp{{6.2cm}}rrrr}}
\toprule
 & Scenario & Reports & GLP-1 RA & Signals & Jaccard vs S0 \\
\midrule
{chr(10).join(t3)}
\bottomrule
\end{{tabular}}
\end{{table*}}

{F3}

\subsection{{Temporal pattern and time to onset}}
The cumulative IC first had a lower credibility bound above zero in: {fy_show} (Fig.~\ref{{fig:fig4}}). {tto_sent}

{F4}
{F5}

\section{{Discussion}}
Using one public database and one drug class, we showed that the list of disproportionality signals is not a fixed property of the data: across {nscen} defensible analytic scenarios, between {ret_min:.0f}\% and {ret_max:.0f}\% of primary signals were retained. The choice of reference group had the largest effect. Comparing GLP-1 RA with all other drugs mixes the effect of the drug with the effect of the underlying disease; an active comparator used for the same disease narrows this gap, as illustrated by the positive controls. Deduplication had a smaller but measurable effect, consistent with earlier warnings about duplicate reports in FAERS \cite{{hauben2007}}.

For the events of interest, signals that persist against an active comparator, after adjustment and across most scenarios, are better candidates for follow-up in clinical or pharmacoepidemiological data than signals seen only against the full database. Signals that disappear with an active comparator should be reported as such rather than omitted.

\textit{{Limitations.}} FAERS reports are voluntary and subject to under-reporting, stimulated reporting after media attention or label changes, and missing data; disproportionality measures reporting, not incidence, and cannot establish causality. Fuzzy deduplication may merge distinct reports or miss duplicates with inconsistent fields. Adjusted models control only for recorded covariates. Indication data are incomplete, which limits S6. Results should be replicated in independent databases such as VigiBase or JADER.{lim_extra}

\section{{Conclusion}}
Multi-scenario reporting, an active comparator and positive controls are simple, cheap additions that make FAERS disproportionality analyses more informative and harder to over-interpret. Our open pipeline runs on a standard CPU and can be applied to any drug class.

\section*{{Data and code availability}}
FAERS data are publicly available from the U.S. Food and Drug Administration. Analysis code: [repository link].

\begin{{thebibliography}}{{9}}
\bibitem{{evans2001}} S.~J. Evans, P.~C. Waller, and S.~Davis, ``Use of proportional reporting ratios (PRRs) for signal generation from spontaneous adverse drug reaction reports,'' \emph{{Pharmacoepidemiol. Drug Saf.}}, vol.~10, no.~6, pp.~483--486, 2001.
\bibitem{{vanpuijenbroek2002}} E.~P. van Puijenbroek \emph{{et al.}}, ``A comparison of measures of disproportionality for signal detection in spontaneous reporting systems for adverse drug reactions,'' \emph{{Pharmacoepidemiol. Drug Saf.}}, vol.~11, no.~1, pp.~3--10, 2002.
\bibitem{{bate1998}} A.~Bate \emph{{et al.}}, ``A Bayesian neural network method for adverse drug reaction signal generation,'' \emph{{Eur. J. Clin. Pharmacol.}}, vol.~54, no.~4, pp.~315--321, 1998.
\bibitem{{noren2013}} G.~N. Nor\'en, J.~Hopstadius, and A.~Bate, ``Shrinkage observed-to-expected ratios for robust and transparent large-scale pattern discovery,'' \emph{{Stat. Methods Med. Res.}}, vol.~22, no.~1, pp.~57--69, 2013.
\bibitem{{hauben2007}} M.~Hauben, L.~Reich, J.~DeMicco, and K.~Kim, ```Extreme duplication' in the US FDA Adverse Events Reporting System database,'' \emph{{Drug Saf.}}, vol.~30, no.~6, pp.~551--554, 2007.
\bibitem{{fusaroli2024}} M.~Fusaroli \emph{{et al.}}, ``The REporting of A Disproportionality Analysis for DrUg Safety Signal Detection Using Individual Case Safety Reports in PharmacoVigilance (READUS-PV): development and statement,'' \emph{{Drug Saf.}}, vol.~47, no.~6, pp.~575--584, 2024.
\bibitem{{sauzet2013}} O.~Sauzet \emph{{et al.}}, ``Illustration of the Weibull shape parameter signal detection tool using electronic healthcare record data,'' \emph{{Drug Saf.}}, vol.~36, no.~10, pp.~995--1006, 2013.
\bibitem{{khouri2025}} C.~Khouri \emph{{et al.}}, ``The rising misuse of pharmacovigilance reporting systems: a threat to evidence-based medicine,'' preprint, Zenodo, Sep. 2025, doi:10.5281/zenodo.17116885.
\bibitem{{rw2025}} Retraction Watch, ``Exclusive: Journal bans drug safety database papers as they flood the literature,'' Sep. 16, 2025. [Online]. Available: \url{{https://retractionwatch.com/2025/09/16/exclusive-journal-bans-drug-safety-database-papers-as-they-flood-the-literature}}
\end{{thebibliography}}

\end{{document}}
"""
    with open(os.path.join(OUT, "paper", "paper.tex"), "w", encoding="utf-8") as fh:
        fh.write(tex)

    # plain-text summary of key numbers
    md = ["# Key results (auto-generated)", "",
          f"- Reports: {fmt_n(R['n_reports_all'])} -> {fmt_n(R['n_dedup1'])} (caseid) -> {fmt_n(R['n_dedup2'])} (fuzzy)",
          f"- GLP-1 RA reports: {fmt_n(g['n'])}; SGLT2i reports: {fmt_n(s2['n'])}",
          f"- S0 signals (all 3 criteria): {s0_signals:,}; retained in other scenarios: {ret_min:.0f}-{ret_max:.0f}%; core signals: {len(core):,}",
          f"- Events of interest with S0 signal: {', '.join(s0_sig_int) or 'none'}",
          f"- Events of interest elevated vs SGLT2i after adjustment: {', '.join(comp_sig_int) or 'none'}",
          f"- Positive controls in expected direction: {pc_ok}/{len(pc_check)}",
          f"- First signal year (cumulative IC025>0): {fy_txt or 'none'}",
          f"- Runtime: {R['runtime_min']:.1f} min; peak RAM ~{R['peak_ram_gb']:.1f} GB", "",
          "PT names not found in your data (check MedDRA spelling/version):"]
    for e, miss in R["events_not_found"].items():
        if miss:
            md.append(f"- {e}: {', '.join(miss)}")
    with open(os.path.join(OUT, "results_summary.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(md) + "\n")


def write_readus(OUT):
    items = [
        ("Title/abstract identify a disproportionality analysis and the database", "Title, Abstract"),
        ("Background and rationale for using ICSRs", "Introduction"),
        ("Objectives / pre-specified hypotheses", "Introduction; Methods B"),
        ("Study design, primary and sensitivity analyses", "Methods C; Table III"),
        ("Data source, period, version", "Methods A"),
        ("Deduplication and data cleaning", "Methods A"),
        ("Drug and event definitions (with term lists)", "Methods B; code CONFIG"),
        ("Reference group and comparator", "Methods C (S0 vs S5/S6)"),
        ("Disproportionality measures and thresholds", "Methods D"),
        ("Descriptive analysis", "Table I"),
        ("Results for each measure with uncertainty", "Table II; Fig. 2"),
        ("Sensitivity analyses results", "Table III; Fig. 3"),
        ("Interpretation as hypothesis-generating; limitations", "Discussion"),
        ("Data and code availability", "Data and code availability"),
    ]
    lines = ["# READUS-PV mapping (check against the official checklist before submission)", "",
             "| Topic | Where in paper |", "|---|---|"]
    lines += [f"| {a} | {b} |" for a, b in items]
    with open(os.path.join(OUT, "readus_pv_checklist.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
