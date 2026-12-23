#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
SURGE-DETECT: database-wide detection of litigation-driven reporting surges in FAERS,
their effect on disproportionality signals, and temporal validation (CPU only)
=====================================================================================

Research question (informatics methods paper):
  Can reporting surges driven by litigation be detected automatically across every
  drug-event pair in FAERS, can they be told apart from other surges WITHOUT the
  reporter-occupation field (which most databases lack), and how much do they distort
  disproportionality signals?

Method:
  1. TIME SERIES. Two-stage deduplicated reports are counted per suspect ingredient x
     MedDRA Preferred Term x quarter of first receipt. Pairs with >= 20 reports get a
     quarterly series Y_t and an exposure series M_t (the ingredient's other reports).
  2. SURGES. Expected counts E_t = b * M_t, with b a trimmed pooled rate (the 25% of
     quarters with the highest rate excluded). A quarter is a surge quarter when
     Y_t >= 10, Y_t >= 3 E_t, z >= 4 and the overdispersed Poisson upper-tail p < 1e-6. Adjacent surge
     quarters (gaps of one quarter allowed) form an episode. A Poisson PELT change-point
     search on each surging pair adds segment features.
  3. LABELS. An episode is litigation-driven when >= 50% of its reports were sent by
     lawyers (FAERS occupation code LW). The occupation field is used ONLY for labels.
  4. CLASSIFIER. Gradient boosting on features that do not use the occupation field
     (burst shape, country mix, report type, missing data, near-identical report
     templates, report complexity, reporting lag, concurrent surges in the same drug or
     event). Cross-validation grouped by ingredient; then a temporal test: train on
     episodes starting up to 2022 Q4, test on episodes starting from 2023 Q1 (including
     the newer FAERS quarters if supplied).
  5. DISTORTION. Every pair with >= 3 reports gets a reporting odds ratio with all
     reports, without lawyer reports, and without its surge-episode reports; signals
     (lower 95% limit > 1) gained or lost are counted.
  6. REFERENCE SET. 28 drug-event pairs that went to US federal multidistrict litigation
     (MDL) are checked: were surges detected, how lawyer-dominated were they, and when.

Usage on Kaggle (attach the FAERS dataset; optionally attach newer FDA quarterly ASCII
files, e.g. DEMO24Q1.txt, DRUG24Q1.txt, REAC24Q1.txt, as a second dataset):
    !python faers_surge.py
    !python faers_surge.py --new-quarters /kaggle/input/faers-2024-2025
The cache (/kaggle/working/surge_cache) is reused on later runs.
"""

import argparse
import glob
import io
import json
import os
import re
import sqlite3
import sys
import time
import warnings
import zipfile

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
pd.options.mode.chained_assignment = None

# =============================================================================
# CONFIGURATION
# =============================================================================
DEFAULT_BASE = "/kaggle/input/datasets/rangan25102/faers-parsed"
DEFAULT_OUT = "/kaggle/working/surge_results"
DEFAULT_CACHE = "/kaggle/working/surge_cache"
CHUNK = 2_000_000
SEED = 2026
Q0_YEAR = 2004                 # quarter index 0 = 2004 Q1
TRAIN_END_Q = (2022 - Q0_YEAR) * 4 + 3   # 2022 Q4
MIN_TS = 20                    # reports needed for a pair's time series
MIN_SIG = 3                    # reports needed for a signal
SURGE_MIN_N = 10               # surge quarter: at least this many reports ...
SURGE_RATIO = 3.0              # ... at least this multiple of the expected count ...
SURGE_Z = 4.0                  # ... an overdispersion-scaled z of at least this ...
SURGE_P = 1e-6                 # ... and an overdispersed Poisson tail probability below this
LW_LABEL = 0.5                 # lawyer share that labels an episode litigation-driven
BATCH_ROWS = 4_000_000         # (ingredient, report) rows per batch
HCP_CODES = {"MD", "PH", "OT", "HP", "RN"}
ROLE_CODE = {"PS": 1, "SS": 2, "C": 3, "I": 4}
OCC_HCP, OCC_CN, OCC_LW, OCC_OTHER = 0, 1, 2, 3

# Drug-event pairs that went to US federal multidistrict litigation (MDL).
# Each entry: id, MDL number, year the MDL was created, ingredient/brand names, PTs, source.
# PT lists are MedDRA Preferred Terms; terms absent from the data are ignored and reported.
CANCER_PTS = ["GASTRIC CANCER", "BLADDER CANCER", "HEPATIC CANCER", "HEPATOCELLULAR CARCINOMA",
              "PANCREATIC CARCINOMA", "OESOPHAGEAL CARCINOMA", "COLORECTAL CANCER", "COLON CANCER",
              "PROSTATE CANCER", "BREAST CANCER", "LUNG NEOPLASM MALIGNANT", "KIDNEY CANCER",
              "RENAL CANCER", "NEOPLASM MALIGNANT", "LYMPHOMA", "LEUKAEMIA"]
BLEED_PTS = ["HAEMORRHAGE", "GASTROINTESTINAL HAEMORRHAGE", "RECTAL HAEMORRHAGE",
             "CEREBRAL HAEMORRHAGE", "HAEMORRHAGE INTRACRANIAL", "UPPER GASTROINTESTINAL HAEMORRHAGE",
             "LOWER GASTROINTESTINAL HAEMORRHAGE", "HAEMATOCHEZIA", "MELAENA", "EPISTAXIS", "HAEMATURIA"]
DKA_PTS = ["DIABETIC KETOACIDOSIS", "KETOACIDOSIS", "EUGLYCAEMIC DIABETIC KETOACIDOSIS"]
LITIGATED = [
    # id, mdl, mdl_year, names, pts, source
    ("rivaroxaban_bleeding", 2592, 2014, ["RIVAROXABAN", "XARELTO"], BLEED_PTS,
     "https://www.laed.uscourts.gov/sites/default/files/xarelto/MDL%202592%20Xarelto%20transfer%20order.pdf"),
    ("dabigatran_bleeding", 2385, 2012, ["DABIGATRAN", "PRADAXA"], BLEED_PTS,
     "https://www.avvo.com/attorneys/721623/legal_cases"),
    ("pioglitazone_bladder_cancer", 2299, 2011, ["PIOGLITAZONE", "ACTOS"],
     ["BLADDER CANCER", "BLADDER TRANSITIONAL CELL CARCINOMA", "TRANSITIONAL CELL CARCINOMA",
      "BLADDER NEOPLASM"],
     "https://www.jpml.uscourts.gov/sites/jpml/files/MDL-2299-Remand_Order-05-13.pdf"),
    ("rosiglitazone_mi", 1871, 2007, ["ROSIGLITAZONE", "AVANDIA"],
     ["MYOCARDIAL INFARCTION", "ACUTE MYOCARDIAL INFARCTION"],
     "https://www.paed.uscourts.gov/node/1142"),
    ("canagliflozin_dka", 2750, 2016, ["CANAGLIFLOZIN", "INVOKANA", "INVOKAMET"], DKA_PTS,
     "https://topclassactions.com/lawsuit-settlements/lawsuit-news/bellwether-invokana-lawsuits-allege-diabetic-ketoacidosis-complications/"),
    ("canagliflozin_amputation", 2750, 2016, ["CANAGLIFLOZIN", "INVOKANA", "INVOKAMET"],
     ["LEG AMPUTATION", "TOE AMPUTATION", "FOOT AMPUTATION", "AMPUTATION", "LIMB AMPUTATION"],
     "https://topclassactions.com/lawsuit-settlements/lawsuit-news/bellwether-invokana-lawsuits-allege-diabetic-ketoacidosis-complications/"),
    ("dapagliflozin_dka", 2776, 2017, ["DAPAGLIFLOZIN", "FARXIGA", "XIGDUO"], DKA_PTS,
     "https://www.drugwatch.com/2016/07/26/invokana-lawsuits-mount-amid-safety-concerns/"),
    ("aripiprazole_compulsive", 2734, 2016, ["ARIPIPRAZOLE", "ABILIFY"],
     ["GAMBLING", "GAMBLING DISORDER", "IMPULSE-CONTROL DISORDER", "COMPULSIVE SHOPPING",
      "HYPERSEXUALITY", "COMPULSIONS"],
     "https://www.flnd.uscourts.gov/abilify-products-liability-litigation-mdl-no-2734"),
    ("testosterone_cardiovascular", 2545, 2014, ["TESTOSTERONE", "ANDROGEL", "TESTIM", "AXIRON",
                                                 "ANDRODERM", "FORTESTA"],
     ["MYOCARDIAL INFARCTION", "ACUTE MYOCARDIAL INFARCTION", "CEREBROVASCULAR ACCIDENT",
      "DEEP VEIN THROMBOSIS", "PULMONARY EMBOLISM"],
     "https://www.gpo.gov/fdsys/pkg/USCOURTS-ilnd-1_14-cv-05180/pdf/USCOURTS-ilnd-1_14-cv-05180-0.pdf"),
    ("ppi_kidney", 2789, 2017, ["OMEPRAZOLE", "ESOMEPRAZOLE", "LANSOPRAZOLE", "PANTOPRAZOLE",
                                "RABEPRAZOLE", "DEXLANSOPRAZOLE", "NEXIUM", "PRILOSEC", "PREVACID",
                                "PROTONIX", "DEXILANT", "ACIPHEX"],
     ["CHRONIC KIDNEY DISEASE", "RENAL FAILURE", "ACUTE KIDNEY INJURY", "TUBULOINTERSTITIAL NEPHRITIS",
      "END STAGE RENAL DISEASE", "RENAL INJURY", "RENAL IMPAIRMENT", "RENAL FAILURE CHRONIC"],
     "https://cases.justia.com/federal/district-courts/none/jpml/2:2016cv04485/1023947/11/0.pdf"),
    ("docetaxel_alopecia", 2740, 2016, ["DOCETAXEL", "TAXOTERE"],
     ["ALOPECIA", "ALOPECIA TOTALIS", "ALOPECIA UNIVERSALIS", "MADAROSIS"],
     "https://www.judiciary.state.nj.us/sites/default/files/mcl/taxotere-docetaxel/robinkaplanllp2ndamendedmasterlongformcomplaintjurydemand.pdf"),
    ("docetaxel_eye", 3023, 2021, ["DOCETAXEL", "TAXOTERE"],
     ["LACRIMATION INCREASED", "DACRYOSTENOSIS ACQUIRED", "LACRIMAL DISORDER", "DACRYOSTENOSIS CONGENITAL"],
     "https://www.drugwatch.com/taxotere/lawsuit"),
    ("teprotumumab_hearing", 3079, 2023, ["TEPROTUMUMAB", "TEPEZZA"],
     ["DEAFNESS", "HYPOACUSIS", "TINNITUS", "DEAFNESS NEUROSENSORY", "DEAFNESS PERMANENT"],
     "https://caselaw.findlaw.com/court/us-jud-pan-mul-lit/2214440.html"),
    ("buprenorphine_naloxone_dental", 3092, 2024, ["BUPRENORPHINE", "SUBOXONE"],
     ["DENTAL CARIES", "TOOTH LOSS", "TOOTH DISORDER", "TOOTH EROSION", "TOOTH DEMINERALISATION"],
     "https://www.ohnd.uscourts.gov/mdl-3092"),
    ("medroxyprogesterone_meningioma", 3140, 2025, ["MEDROXYPROGESTERONE", "DEPO-PROVERA",
                                                    "DEPO PROVERA", "DEPO-SUBQ PROVERA"],
     ["MENINGIOMA", "MENINGIOMA BENIGN", "MENINGIOMA MALIGNANT"],
     "https://www.statnews.com/wp-content/uploads/2025/12/pfizer-depo-provera-preemption-argument.pdf"),
    ("ranitidine_cancer", 2924, 2020, ["RANITIDINE", "ZANTAC"], CANCER_PTS,
     "https://www.flsd.uscourts.gov/zantac"),
    ("sartan_nitrosamine_cancer", 2875, 2019, ["VALSARTAN", "LOSARTAN", "IRBESARTAN"], CANCER_PTS,
     "https://www.jpml.uscourts.gov/sites/jpml/files/MDL-2875-Initial_Transfer-01-19.pdf"),
    ("glp1_gi_injury", 3094, 2024, ["SEMAGLUTIDE", "LIRAGLUTIDE", "DULAGLUTIDE", "EXENATIDE",
                                    "TIRZEPATIDE", "OZEMPIC", "WEGOVY", "RYBELSUS", "VICTOZA",
                                    "SAXENDA", "TRULICITY", "MOUNJARO", "ZEPBOUND"],
     ["GASTROPARESIS", "ILEUS", "INTESTINAL OBSTRUCTION", "IMPAIRED GASTRIC EMPTYING",
      "SMALL INTESTINAL OBSTRUCTION", "ILEUS PARALYTIC"],
     "https://www.paed.uscourts.gov/node/2669"),
    ("glp1_naion", 3163, 2025, ["SEMAGLUTIDE", "OZEMPIC", "WEGOVY", "RYBELSUS", "TIRZEPATIDE",
                                "MOUNJARO", "ZEPBOUND", "DULAGLUTIDE", "TRULICITY"],
     ["OPTIC ISCHAEMIC NEUROPATHY", "NON-ARTERITIC ANTERIOR ISCHAEMIC OPTIC NEUROPATHY",
      "ISCHAEMIC OPTIC NEUROPATHY"],
     "https://natlawreview.com/article/ozempic-wegovy-similar-drugs-what-lawsuits-are-about"),
    ("alendronate_femur_fracture", 2243, 2011, ["ALENDRONATE", "FOSAMAX"],
     ["FEMUR FRACTURE", "ATYPICAL FEMUR FRACTURE", "STRESS FRACTURE", "ATYPICAL FRACTURE"],
     "https://www.merck.com/news/federal-mdl-court-rules-plaintiffs-failure-to-warn-claim-pre-empted-in-fosamax-alendronate-sodium-bellwether-case"),
    ("ondansetron_birth_defects", 2657, 2015, ["ONDANSETRON", "ZOFRAN"],
     ["CLEFT PALATE", "CLEFT LIP", "CLEFT LIP AND PALATE", "ATRIAL SEPTAL DEFECT",
      "VENTRICULAR SEPTAL DEFECT", "CONGENITAL HEART DISEASE", "CARDIAC SEPTAL DEFECT"],
     "https://www.drugwatch.com/2016/11/15/gsk-zofran-birth-defect-knowledge/"),
    ("olmesartan_enteropathy", 2606, 2015, ["OLMESARTAN", "BENICAR", "AZOR", "TRIBENZOR"],
     ["COELIAC DISEASE", "MALABSORPTION", "ENTEROPATHY", "SPRUE-LIKE ENTEROPATHY", "VILLOUS ATROPHY"],
     "https://www.drugwatch.com/benicar/litigation"),
    ("drospirenone_vte", 2100, 2009, ["DROSPIRENONE", "YAZ", "YASMIN", "BEYAZ", "SAFYRAL", "OCELLA"],
     ["DEEP VEIN THROMBOSIS", "PULMONARY EMBOLISM", "THROMBOSIS", "CEREBROVASCULAR ACCIDENT"],
     "https://www.govinfo.gov/content/pkg/USCOURTS-ilsd-3_10-cv-20046/pdf/USCOURTS-ilsd-3_10-cv-20046-6.pdf"),
    ("pentosan_maculopathy", 2973, 2020, ["PENTOSAN POLYSULFATE", "ELMIRON"],
     ["MACULOPATHY", "RETINAL PIGMENTATION", "RETINAL DEGENERATION", "MACULAR DEGENERATION",
      "PIGMENTARY MACULOPATHY", "RETINOPATHY"],
     "https://www.jpml.uscourts.gov/sites/jpml/files/MDL-2973-Transfer%20Order-12-20.pdf"),
    ("nilotinib_atherosclerosis", 3006, 2021, ["NILOTINIB", "TASIGNA"],
     ["ARTERIOSCLEROSIS", "PERIPHERAL ARTERIAL OCCLUSIVE DISEASE", "PERIPHERAL ARTERY DISEASE",
      "CORONARY ARTERY DISEASE", "ARTERIOSCLEROSIS CORONARY ARTERY"],
     "https://openclassactions.com/investigations/tasigna-atherosclerosis-mdl-lawsuit.php"),
    ("fluoroquinolone_neuropathy", 2642, 2015, ["LEVOFLOXACIN", "CIPROFLOXACIN", "MOXIFLOXACIN",
                                                "LEVAQUIN", "CIPRO", "AVELOX"],
     ["NEUROPATHY PERIPHERAL", "PERIPHERAL SENSORY NEUROPATHY", "POLYNEUROPATHY",
      "PERIPHERAL MOTOR NEUROPATHY"],
     "https://cases.justia.com/federal/district-courts/california/candce/3:2014cv05670/283417/52/0.pdf"),
    ("levofloxacin_tendon", 1943, 2008, ["LEVOFLOXACIN", "LEVAQUIN"],
     ["TENDON RUPTURE", "TENDONITIS", "TENDON DISORDER", "TENDON PAIN"],
     "https://www.njcourts.gov/node/241731"),
    ("acetaminophen_prenatal_asd_adhd", 3043, 2022, ["ACETAMINOPHEN", "PARACETAMOL", "TYLENOL"],
     ["AUTISM SPECTRUM DISORDER", "AUTISM", "ATTENTION DEFICIT HYPERACTIVITY DISORDER"],
     "https://www.jpml.uscourts.gov/sites/jpml/files/Pending_MDL_Dockets_By_Actions_Pending-February-1-2024.pdf"),
]

LOG_LINES = []


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    LOG_LINES.append(line)


# =============================================================================
# DATA SOURCES: the parsed dataset (CSV/SQLite) and FDA quarterly ASCII files
# =============================================================================
ALIASES = {
    "pid": ["primaryid", "primary_id", "safetyreportid", "report_id", "isr"],
    "caseid": ["caseid", "case_id", "case_num", "case"],
    "cver": ["caseversion", "case_version"],
    "init_dt": ["init_fda_dt", "init_fda_date"],
    "fda_dt": ["fda_dt", "receivedate", "rept_dt", "fda_date"],
    "event_dt": ["event_dt", "event_date"],
    "age": ["age", "patientonsetage"],
    "age_cod": ["age_cod", "patientonsetageunit", "age_unit"],
    "sex": ["sex", "gndr_cod", "patientsex"],
    "occp": ["occp_cod", "qualification", "reporter_qualification"],
    "country": ["reporter_country", "occr_country", "occurcountry", "primarysourcecountry"],
    "rept": ["rept_cod", "report_type"],
    "role": ["role_cod", "drugcharacterization", "role"],
    "drugname": ["drugname", "medicinalproduct", "drug_name"],
    "prod_ai": ["prod_ai", "activesubstancename", "active_ingredient"],
    "pt": ["pt", "reactionmeddrapt", "reaction", "pt_name"],
}
TABLE_NAMES = {"demo": ["DEMOGRAPHIC", "DEMO"], "drug": ["DRUG"], "reac": ["REACTION", "REAC"]}
QFILE = re.compile(r"^(DEMO|DRUG|REAC)(\d\d)Q([1-4])(_NEW)?\.TXT$", re.I)
LEGACY_OFFSET = 10 ** 12


def _map_columns(cols, wanted):
    low = {c.lower().strip(): c for c in cols}
    out = {}
    for k in wanted:
        hits = [low[a] for a in ALIASES[k] if a in low]
        if hits:
            out[k] = hits
    return out


def _coalesce(ch, cmap):
    res = pd.DataFrame(index=ch.index)
    for k, cols in cmap.items():
        v = None
        for c in cols:
            col = ch[c]
            col = col.where(col.astype(str).str.strip().ne("") & col.notna(), None)
            if k == "pid" and c.lower() == "isr":
                num = pd.to_numeric(col, errors="coerce") + LEGACY_OFFSET
                col = num.map(lambda x: None if pd.isna(x) else str(int(x)))
            v = col if v is None else v.where(v.notna(), col)
        res[k] = v
    return res


def _sniff(fh_first_line):
    counts = {s: fh_first_line.count(s) for s in [",", "$", "|", "\t", ";"]}
    return max(counts, key=counts.get)


class Source:
    """The parsed FAERS dataset: CSV files (DEMOGRAPHIC.csv, DRUG.csv, REACTION.csv) or SQLite."""
    name = "main"

    def __init__(self, base, sqlite_path=None):
        self.files = {}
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
        self.sqlite = None
        cand = sqlite_path or next((p for k, p in self.files.items()
                                    if k.endswith((".SQLITE", ".DB", ".SQLITE3"))), None)
        if cand and os.path.exists(cand):
            self.sqlite = cand
            con = sqlite3.connect(cand)
            self.sql_tables = pd.read_sql("SELECT name FROM sqlite_master WHERE type='table'", con)["name"].tolist()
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

    def has(self, key):
        return self._csv_path(key) is not None or self._sql_table(key) is not None

    def describe(self):
        for key in TABLE_NAMES:
            src = self._csv_path(key) or (f"sqlite:{self._sql_table(key)}" if self._sql_table(key) else None)
            log(f"  [{self.name}] {key:5s} <- {src or 'NOT FOUND'}")

    def iter(self, key, wanted, required):
        p = self._csv_path(key)
        if p:
            import gzip
            op = gzip.open if p.lower().endswith(".gz") else open
            with op(p, "rt", encoding="utf-8", errors="replace") as fh:
                sep = _sniff(fh.readline())
            q = 3 if sep == "$" else 0
            cols = list(pd.read_csv(p, sep=sep, nrows=0, quoting=q, encoding_errors="replace").columns)
            cmap = _map_columns(cols, wanted)
            missing = [k for k in required if k not in cmap]
            if missing:
                raise SystemExit(f"[SCHEMA] {key} missing {missing}; columns: {cols}. Add aliases to ALIASES.")
            usecols = sorted({c for cs in cmap.values() for c in cs})
            for ch in pd.read_csv(p, sep=sep, usecols=usecols, dtype=str, chunksize=CHUNK, quoting=q,
                                  on_bad_lines="skip", encoding_errors="replace", low_memory=False):
                yield _coalesce(ch, cmap)
        else:
            t = self._sql_table(key)
            con = sqlite3.connect(self.sqlite)
            cols = pd.read_sql(f"PRAGMA table_info('{t}')", con)["name"].tolist()
            cmap = _map_columns(cols, wanted)
            missing = [k for k in required if k not in cmap]
            if missing:
                raise SystemExit(f"[SCHEMA] {key} missing {missing}; columns: {cols}")
            usecols = sorted({c for cs in cmap.values() for c in cs})
            sel = ", ".join(f'"{c}"' for c in usecols)
            for ch in pd.read_sql_query(f'SELECT {sel} FROM "{t}"', con, chunksize=CHUNK):
                for c in ch.columns:
                    ch[c] = ch[c].astype("string").astype(object)
                yield _coalesce(ch, cmap)
            con.close()


class QuarterSource:
    """FDA FAERS quarterly ASCII files (DEMO24Q1.txt, DRUG24Q1.txt, REAC24Q1.txt, '$'-separated),
    loose or inside the FDA zip files, anywhere under the given folder."""
    name = "new-quarters"

    def __init__(self, folder):
        self.items = {"demo": [], "drug": [], "reac": []}
        for dirpath, _, fnames in os.walk(folder):
            for f in sorted(fnames):
                full = os.path.join(dirpath, f)
                m = QFILE.match(f)
                if m:
                    self.items[{"DEMO": "demo", "DRUG": "drug", "REAC": "reac"}[m.group(1).upper()]].append(
                        (full, None, f"{m.group(2)}Q{m.group(3)}"))
                elif f.lower().endswith(".zip"):
                    try:
                        with zipfile.ZipFile(full) as z:
                            for member in z.namelist():
                                mm = QFILE.match(os.path.basename(member))
                                if mm:
                                    self.items[{"DEMO": "demo", "DRUG": "drug", "REAC": "reac"}[mm.group(1).upper()]].append(
                                        (full, member, f"{mm.group(2)}Q{mm.group(3)}"))
                    except zipfile.BadZipFile:
                        log(f"  skipped unreadable zip {full}")
        # if both a zip and its extracted copy exist, keep one per quarter
        for k in self.items:
            seen, keep = set(), []
            for it in self.items[k]:
                if it[2] not in seen:
                    seen.add(it[2]); keep.append(it)
            self.items[k] = keep

    def has(self, key):
        return len(self.items[key]) > 0

    def quarters(self):
        return sorted({q for it in self.items["demo"] for q in [it[2]]})

    def describe(self):
        for k, v in self.items.items():
            log(f"  [{self.name}] {k:5s} <- {len(v)} quarterly files {[q for _, _, q in v][:12]}")

    def iter(self, key, wanted, required):
        for path, member, qlabel in self.items[key]:
            if member is None:
                fh = open(path, "rb")
            else:
                fh = zipfile.ZipFile(path).open(member)
            raw = io.TextIOWrapper(fh, encoding="latin-1", errors="replace")
            first = raw.readline()
            cols = [c.strip() for c in first.rstrip("\r\n").split("$")]
            cmap = _map_columns(cols, wanted)
            missing = [k for k in required if k not in cmap]
            if missing:
                raise SystemExit(f"[SCHEMA] {qlabel} {key} missing {missing}; columns: {cols}")
            usecols = sorted({c for cs in cmap.values() for c in cs})
            reader = pd.read_csv(raw, sep="$", header=None, names=cols, usecols=usecols, dtype=str,
                                 chunksize=CHUNK, quoting=3, on_bad_lines="skip", index_col=False)
            for ch in reader:
                yield _coalesce(ch, cmap)
            raw.close()


# =============================================================================
# HELPERS
# =============================================================================
MASK40 = (1 << 40) - 1


def norm_date(s):
    s = s.fillna("").astype(str).str.replace(r"\.0$", "", regex=True)
    return s.str.replace(r"[^0-9]", "", regex=True).str[:8]


def str_hash40(s):
    h = pd.util.hash_pandas_object(s.fillna(""), index=False).values
    return (h & np.uint64(MASK40)).astype(np.int64)


def age_years(age, unit):
    a = pd.to_numeric(age, errors="coerce")
    u = unit.fillna("YR").astype(str).str.upper().str.strip()
    f = pd.Series(1.0, index=a.index)
    f[u.isin(["MON", "802", "M"])] = 1 / 12
    f[u.isin(["WK", "803", "W"])] = 1 / 52
    f[u.isin(["DY", "804", "D"])] = 1 / 365.25
    f[u.isin(["HR", "805", "H"])] = 1 / 8766
    f[u.isin(["DEC", "800"])] = 10.0
    y = a * f
    y[(y < 0) | (y > 120)] = np.nan
    return y


def norm_name(n):
    n = re.sub(r"\([^)]*\)", " ", str(n).upper())
    n = re.sub(r"[^A-Z0-9 ]", " ", n)
    return re.sub(r"\s+", " ", n).strip()


def quarter_label(q):
    return f"{Q0_YEAR + q // 4}Q{q % 4 + 1}"


def ymd_to_days(x):
    """yyyymmdd (float/int array, nan allowed) -> days since 1970 (float, nan if invalid)."""
    x = np.asarray(x, float)
    out = np.full(x.shape, np.nan)
    ok = np.isfinite(x) & (x > 19000101) & (x < 21000101)
    v = x[ok].astype(np.int64)
    y, m, d = v // 10000, (v // 100) % 100, v % 100
    good = (m >= 1) & (m <= 12) & (d >= 1) & (d <= 31)
    dt = pd.to_datetime(pd.DataFrame({"year": y[good], "month": m[good], "day": np.minimum(d[good], 28)}),
                        errors="coerce")
    days = (dt - pd.Timestamp("1970-01-01")).dt.days.values.astype(float)
    tmp = np.full(v.shape, np.nan); tmp[good] = days
    out[ok] = tmp
    return out


# =============================================================================
# 1. CACHE
# =============================================================================
def build_cache(sources, cache_dir):
    os.makedirs(cache_dir, exist_ok=True)
    for s in sources:
        s.describe()
        for k in ("demo", "drug", "reac"):
            if not s.has(k):
                raise SystemExit(f"[{s.name}] required table '{k}' not found")

    log("Cache 1/4: DEMOGRAPHIC")
    parts = []
    for si, s in enumerate(sources):
        for ch in s.iter("demo", ["pid", "caseid", "cver", "init_dt", "fda_dt", "event_dt", "age", "age_cod",
                                  "sex", "occp", "country", "rept"], required=["pid"]):
            out = pd.DataFrame({"pid": pd.to_numeric(ch["pid"], errors="coerce")})
            if "caseid" in ch:
                cid = ch["caseid"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.lstrip("0")
                out["caseh"] = str_hash40(cid)
                out.loc[ch["caseid"].isna().values, "caseh"] = -1
            else:
                out["caseh"] = -1
            out["cver"] = pd.to_numeric(ch["cver"], errors="coerce") if "cver" in ch else np.nan
            fd = norm_date(ch["fda_dt"]) if "fda_dt" in ch else pd.Series("", index=ch.index)
            idt = norm_date(ch["init_dt"]) if "init_dt" in ch else pd.Series("", index=ch.index)
            idt = idt.where(idt.str.len() >= 6, fd)
            out["fda"] = pd.to_numeric(fd, errors="coerce")
            yr = pd.to_numeric(idt.str[:4], errors="coerce")
            mo = pd.to_numeric(idt.str[4:6], errors="coerce").fillna(1).clip(1, 12)
            out["q"] = np.where(yr.between(Q0_YEAR, 2035), (yr - Q0_YEAR) * 4 + (mo - 1) // 3, -1)
            out["init"] = pd.to_numeric(idt.where(idt.str.len() == 8, None), errors="coerce")
            ev = norm_date(ch["event_dt"]) if "event_dt" in ch else pd.Series("", index=ch.index)
            out["event_dt"] = pd.to_numeric(ev.where(ev.str.len() == 8, None), errors="coerce")
            out["age_y"] = (age_years(ch["age"], ch["age_cod"] if "age_cod" in ch else pd.Series("YR", index=ch.index))
                            if "age" in ch else np.nan)
            sx = ch["sex"].astype(str).str.upper().str.strip() if "sex" in ch else pd.Series("", index=ch.index)
            sx = sx.replace({"1": "M", "2": "F", "MALE": "M", "FEMALE": "F"})
            out["sex"] = np.select([sx == "F", sx == "M"], [0, 1], 2).astype(np.int8)
            oc = ch["occp"].astype(str).str.upper().str.strip() if "occp" in ch else pd.Series("", index=ch.index)
            out["occ"] = np.select([oc.isin(HCP_CODES), oc == "CN", oc == "LW"], [OCC_HCP, OCC_CN, OCC_LW],
                                   OCC_OTHER).astype(np.int8)
            ct = ch["country"].astype(str).str.upper().str.strip() if "country" in ch else pd.Series("", index=ch.index)
            ct = ct.replace({"UNITED STATES": "US", "USA": "US", "NAN": "", "NONE": ""})
            out["ctry"] = str_hash40(ct)
            out["us"] = (ct == "US").values.astype(np.int8)
            out["ctrymiss"] = (ct == "").values.astype(np.int8)
            rp = ch["rept"].astype(str).str.upper().str.strip() if "rept" in ch else pd.Series("", index=ch.index)
            out["exp"] = (rp.str.startswith("EXP") | (rp == "30DAY") | (rp == "5DAY")).values.astype(np.int8)
            out["src"] = si
            parts.append(out.dropna(subset=["pid"]))
    demo = pd.concat(parts, ignore_index=True); del parts
    demo["pid"] = demo["pid"].astype(np.int64)
    demo["cver"] = demo["cver"].fillna(-1); demo["fda"] = demo["fda"].fillna(0)
    demo = demo.sort_values(["pid", "fda"]).drop_duplicates("pid", keep="last").reset_index(drop=True)
    nocase = demo["caseh"] < 0
    demo.loc[nocase, "caseh"] = -demo.loc[nocase, "pid"] - 1
    NREP = len(demo)
    pid_index = pd.Index(demo["pid"].values)
    log(f"  {NREP:,} reports; by source: " + ", ".join(f"{sources[i].name} {n:,}" for i, n in
                                                       demo["src"].value_counts().sort_index().items()))

    log("Cache 2/4: DRUG")
    ing_codes, rid_p, ing_p, role_p, sig_p = {}, [], [], [], []
    for s in sources:
        for ch in s.iter("drug", ["pid", "role", "drugname", "prod_ai"], required=["pid", "drugname"]):
            pid = pd.to_numeric(ch["pid"], errors="coerce")
            dn = ch["drugname"].fillna("").astype(str).str.upper()
            ai = ch["prod_ai"].fillna("").astype(str).str.upper() if "prod_ai" in ch else pd.Series("", index=ch.index)
            ing = ai.where(ai.str.strip() != "", dn)
            ing = ing.str.replace(r"[^A-Z0-9 ]", " ", regex=True).str.replace(r"\s+", " ", regex=True).str.strip()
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
    log(f"  {len(drug_rid):,} drug rows, {len(ing_names):,} ingredient/name keys")

    log("Cache 3/4: REACTION")
    pt_codes, rp_, cp_, rsig = {}, [], [], []
    for s in sources:
        for ch in s.iter("reac", ["pid", "pt"], required=["pid", "pt"]):
            pid = pd.to_numeric(ch["pid"], errors="coerce")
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
            rp_.append(rid[keep].astype(np.int32)); cp_.append(code[keep])
    NPT = len(pt_codes)
    key = np.unique(np.concatenate(rp_).astype(np.int64) * NPT + np.concatenate(cp_)); del rp_, cp_
    reac_rid = (key // NPT).astype(np.int32); reac_pt = (key % NPT).astype(np.int32); del key
    pt_names = np.empty(NPT, dtype=object)
    for k, v in pt_codes.items():
        pt_names[v] = k
    reac_sig = pd.concat(rsig).groupby(level=0).sum(); del rsig
    log(f"  {len(reac_rid):,} report-PT pairs, {NPT:,} PTs")

    log("Cache 4/4: deduplication and report attributes")
    d1 = demo.sort_values(["caseh", "cver", "fda", "pid"]).drop_duplicates("caseh", keep="last")
    f_d1 = np.zeros(NREP, bool); f_d1[d1.index.values] = True
    dsig = demo["pid"].map(drug_sig).fillna(0).astype(np.int64).values
    rsg = demo["pid"].map(reac_sig).fillna(0).astype(np.int64).values
    dd = demo.loc[f_d1, ["pid", "event_dt", "age_y", "sex", "ctry", "fda"]].copy()
    dd["dsig"] = dsig[f_d1]; dd["rsig"] = rsg[f_d1]
    dd["age_r"] = dd["age_y"].round(0).fillna(-1)
    valid = dd["event_dt"].notna() & (dd["dsig"] != 0) & (dd["rsig"] != 0) & ((dd["age_r"] >= 0) | (dd["sex"] != 2))
    v = dd[valid].sort_values(["fda", "pid"])
    dup = v.duplicated(subset=["event_dt", "age_r", "sex", "ctry", "dsig", "rsig"], keep="last")
    f_d2 = f_d1.copy(); f_d2[v.index[dup.values]] = False
    log(f"  reports: all {NREP:,}; caseid {int(f_d1.sum()):,}; two-stage {int(f_d2.sum()):,}")
    # report signature for near-identical "template" reports: same drug set and same PT set
    sig = ((dsig * 1000003) ^ rsg) & MASK40
    npt = np.bincount(reac_rid, minlength=NREP).astype(np.int16)
    ndrug = np.bincount(drug_rid, minlength=NREP).astype(np.int16)
    lag = ymd_to_days(demo["init"].values) - ymd_to_days(demo["event_dt"].values)
    loglag = np.where((lag >= 0) & (lag < 365 * 30), np.log1p(lag), np.nan).astype(np.float32)
    np.savez(os.path.join(cache_dir, "arrays.npz"),
             f_d2=f_d2, q=demo["q"].values.astype(np.int16), occ=demo["occ"].values,
             us=demo["us"].values, ctrymiss=demo["ctrymiss"].values, ctry=demo["ctry"].values,
             exp=demo["exp"].values, agemiss=demo["age_y"].isna().values.astype(np.int8),
             sexmiss=(demo["sex"].values == 2).astype(np.int8),
             evmiss=demo["event_dt"].isna().values.astype(np.int8), src=demo["src"].values.astype(np.int8),
             sig=sig, npt=npt, ndrug=ndrug, loglag=loglag,
             drug_rid=drug_rid, drug_ing=drug_ing, drug_role=drug_role,
             reac_rid=reac_rid, reac_pt=reac_pt)
    np.save(os.path.join(cache_dir, "ing_names.npy"), ing_names, allow_pickle=True)
    np.save(os.path.join(cache_dir, "pt_names.npy"), pt_names, allow_pickle=True)
    with open(os.path.join(cache_dir, "sources.json"), "w") as fh:
        json.dump([s.name for s in sources], fh)
    log(f"Cache written to {cache_dir}")


class Data:
    def __init__(self, cache_dir):
        z = np.load(os.path.join(cache_dir, "arrays.npz"))
        for k in z.files:
            setattr(self, k, z[k])
        self.ing_names = np.load(os.path.join(cache_dir, "ing_names.npy"), allow_pickle=True)
        self.pt_names = np.load(os.path.join(cache_dir, "pt_names.npy"), allow_pickle=True)
        self.NREP = len(self.f_d2)
        self.pt_index = {p: i for i, p in enumerate(self.pt_names)}
        roots = np.array([n.split(" | ")[0] for n in self.ing_names.astype(str)], dtype=object)
        self.root_of_code, self.root_names = pd.factorize(roots)
        self.root_names = np.asarray(self.root_names, dtype=object)
        self.NROOT = len(self.root_names)
        self.reac_start = np.searchsorted(self.reac_rid, np.arange(self.NREP + 1))


# =============================================================================
# 2. AGGREGATION: ingredient x PT pairs, quarterly series and attributes
# =============================================================================
def aggregate(D, T):
    has_reac = np.zeros(D.NREP, bool); has_reac[D.reac_rid] = True
    U = D.f_d2 & has_reac & (D.q >= 0) & (D.q < T)
    lw = (D.occ == OCC_LW)
    N, N_lw = int(U.sum()), int((U & lw).sum())
    log(f"Analysis universe: {N:,} deduplicated reports with a reaction, {quarter_label(0)}-{quarter_label(T - 1)}; "
        f"lawyer reports {N_lw:,} ({100 * N_lw / max(N, 1):.2f}%)")
    # event totals
    rm = U[D.reac_rid]
    pt_tot = np.bincount(D.reac_pt[rm], minlength=len(D.pt_names)).astype(np.int64)
    pt_lw = np.bincount(D.reac_pt[rm & lw[D.reac_rid]], minlength=len(D.pt_names)).astype(np.int64)
    # suspect (PS/SS) ingredient-report pairs
    sm = np.isin(D.drug_role, (1, 2)) & U[D.drug_rid]
    k = np.unique(D.root_of_code[D.drug_ing[sm]].astype(np.int64) * D.NREP + D.drug_rid[sm])
    pr_root = (k // D.NREP).astype(np.int32); pr_rid = (k % D.NREP).astype(np.int32); del k
    root_tot = np.bincount(pr_root, minlength=D.NROOT).astype(np.int64)
    root_lw = np.bincount(pr_root[lw[pr_rid]], minlength=D.NROOT).astype(np.int64)
    root_q = np.bincount(pr_root.astype(np.int64) * T + D.q[pr_rid], minlength=D.NROOT * T).reshape(D.NROOT, T)
    log(f"  {len(pr_root):,} suspect ingredient-report pairs over {int((root_tot > 0).sum()):,} ingredients")

    NPT = len(D.pt_names)
    sig_rows, ts_rows = [], []
    pair_tab = []
    n_ts = 0
    bounds = np.searchsorted(pr_root, np.arange(0, D.NROOT + 1))
    start = 0
    t0 = time.time()
    while start < len(pr_root):
        # batch of whole ingredients holding about BATCH_ROWS ingredient-report rows
        stop_root = pr_root[min(start + BATCH_ROWS, len(pr_root)) - 1] + 1
        stop = bounds[stop_root]
        rr, rt = pr_rid[start:stop], pr_root[start:stop]
        lens = (D.reac_start[rr + 1] - D.reac_start[rr]).astype(np.int64)
        rep = np.repeat(np.arange(len(rr)), lens)
        idx = np.repeat(D.reac_start[rr], lens) + (np.arange(lens.sum()) - np.repeat(np.cumsum(lens) - lens, lens))
        prt, ptc = rt[rep], D.reac_pt[idx]
        rid = rr[rep]
        key = prt.astype(np.int64) * NPT + ptc
        ukey, inv, a = np.unique(key, return_inverse=True, return_counts=True)
        a_lw = np.bincount(inv, weights=lw[rid], minlength=len(ukey)).astype(np.int64)
        keep = a >= MIN_SIG
        sig_rows.append(np.c_[ukey[keep] // NPT, ukey[keep] % NPT, a[keep], a_lw[keep]])
        ts = a >= MIN_TS
        if ts.any():
            gid = np.full(len(ukey), -1, np.int64)
            gid[ts] = np.arange(n_ts, n_ts + ts.sum())
            pair_tab.append(np.c_[ukey[ts] // NPT, ukey[ts] % NPT, a[ts], a_lw[ts]])
            n_ts += int(ts.sum())
            rows = gid[inv] >= 0
            g = gid[inv][rows]; r = rid[rows]
            cell = g * T + D.q[r]
            uc, cinv = np.unique(cell, return_inverse=True)
            W = lambda w: np.bincount(cinv, weights=w, minlength=len(uc))
            ll = D.loglag[r].astype(float)
            # distinct report templates (drug set + PT set) per cell
            ud = pd.DataFrame({"c": cinv, "s": D.sig[r]}).drop_duplicates()
            nuniq = np.bincount(ud["c"].values, minlength=len(uc))
            ts_rows.append(np.c_[uc // T, uc % T,
                                 W(np.ones(len(r))), W(D.occ[r] == OCC_LW), W(D.us[r]), W(D.ctrymiss[r]),
                                 W(D.exp[r]), W(D.agemiss[r]), W(D.sexmiss[r]), W(D.evmiss[r]),
                                 W(np.nan_to_num(ll)), W(np.isfinite(ll)), W(D.npt[r]), W(D.ndrug[r]), nuniq])
        start = stop
    log(f"  aggregation done in {time.time() - t0:.0f} s")
    sigt = pd.DataFrame(np.vstack(sig_rows), columns=["root", "pt", "a", "a_lw"])
    pairs = pd.DataFrame(np.vstack(pair_tab), columns=["root", "pt", "a", "a_lw"])
    cols = ["pair", "q", "n", "lw", "us", "ctrymiss", "exp", "agemiss", "sexmiss", "evmiss",
            "lag_sum", "lag_n", "npt_sum", "ndrug_sum", "nuniq"]
    tsl = pd.DataFrame(np.vstack(ts_rows), columns=cols)
    for c in ["pair", "q"]:
        tsl[c] = tsl[c].astype(np.int64)
    log(f"  {len(sigt):,} pairs with >= {MIN_SIG} reports; {len(pairs):,} pairs with >= {MIN_TS} "
        f"(time series); {len(tsl):,} pair-quarter cells")
    tot = dict(N=N, N_lw=N_lw, pt_tot=pt_tot, pt_lw=pt_lw, root_tot=root_tot, root_lw=root_lw, root_q=root_q, U=U)
    return sigt, pairs, tsl, tot


# =============================================================================
# 3. SURGE DETECTION
# =============================================================================
def expected_counts(Y, M, chunk=100_000):
    if len(Y) > chunk:
        parts = [expected_counts(Y[i:i + chunk], M[i:i + chunk], chunk) for i in range(0, len(Y), chunk)]
        return (np.vstack([p[0] for p in parts]), np.vstack([p[1] for p in parts]),
                np.concatenate([p[2] for p in parts]), np.concatenate([p[3] for p in parts]))
    return _expected_counts(Y, M)


def _expected_counts(Y, M):
    """Trimmed pooled rate per row: the 25% of eligible quarters with the highest rate excluded."""
    Y = Y.astype(float); M = M.astype(float)
    elig = M >= 1
    rate = np.where(elig, Y / np.maximum(M, 1), -np.inf)
    ne = elig.sum(1)
    order = np.argsort(-rate, axis=1)
    rank = np.empty_like(order); np.put_along_axis(rank, order, np.arange(Y.shape[1])[None, :].repeat(len(Y), 0), 1)
    ndrop = np.floor(0.25 * ne).astype(int)
    kept = elig & (rank >= ndrop[:, None])
    ys = (Y * kept).sum(1); ms = (M * kept).sum(1)
    b = np.where(ms > 0, ys / np.maximum(ms, 1), 0)
    floor = 0.5 / np.maximum(np.where(ms > 0, ms, M.sum(1)), 1)
    b = np.maximum(b, floor)
    E = b[:, None] * M
    Ec = np.maximum(E, 0.5)
    resid2 = np.where(elig, (Y - E) ** 2 / Ec, np.nan)
    phi = np.clip(np.nanmedian(resid2, axis=1) / 0.455, 1, 50)
    phi = np.where(np.isfinite(phi), phi, 1)
    z = (Y - E) / np.sqrt(phi[:, None] * Ec)
    return E, z, phi, b


def surge_flags(Y, E, z, phi):
    """Surge quarter: enough reports, a large excess over expectation, and an overdispersed
    Poisson upper-tail probability below SURGE_P (counts and mean scaled by the dispersion)."""
    from scipy.stats import poisson
    Ec = np.maximum(E, 0.5)
    ph = np.asarray(phi, float)[:, None]
    cand = (Y >= SURGE_MIN_N) & (Y >= SURGE_RATIO * Ec) & (z >= SURGE_Z)
    pval = np.ones_like(Ec, dtype=float)
    if cand.any():
        yy = (Y / ph)[cand]; mu = (Ec / ph)[cand]
        pval[cand] = poisson.sf(np.ceil(yy) - 1, mu)
    S = cand & (pval < SURGE_P)
    # close single-quarter gaps
    left = np.zeros_like(S); left[:, 1:] = S[:, :-1]
    right = np.zeros_like(S); right[:, :-1] = S[:, 1:]
    return S | (left & right & ~S & (Y > 0))


def _close_gaps(S):
    l = np.zeros_like(S); l[:, 1:] = S[:, :-1]
    r = np.zeros_like(S); r[:, :-1] = S[:, 1:]
    return S | (l & r & ~S)


def detection_benchmark(Y, M, E, z, phi, L, S_full, T, out_tables, n_pelt=50_000, seed=SEED):
    """Compare surge detectors on the real series against lawyer bursts, defined independently of
    any expected-count model: pair-quarters with >= 10 lawyer reports making up >= 50% of the
    quarter's reports. Reports recall of lawyer-burst quarters, number of flagged quarters and
    the share of flagged quarters that are lawyer bursts."""
    from scipy.stats import poisson
    t0 = time.time()
    Y = Y.astype(np.float64); M = M.astype(np.float64)
    truth = (L >= 10) & (L >= 0.5 * Y)
    Ec = np.maximum(E, 0.5); ph = np.asarray(phi, float)[:, None]

    def tail(Ec_, ph_):
        pv = np.ones_like(Ec_); c = Y >= SURGE_MIN_N
        pv[c] = poisson.sf(np.ceil((Y / ph_)[c]) - 1, (Ec_ / ph_)[c]); return pv
    z1 = (Y - Ec) / np.sqrt(Ec)
    bu = Y.sum(1) / np.maximum(M.sum(1), 1); Eu = np.maximum(bu[:, None] * M, 0.5)
    phu = np.clip(np.nanmedian((Y - Eu) ** 2 / Eu, 1) / 0.455, 1, 50)[:, None]
    zu = (Y - Eu) / np.sqrt(phu * Eu)
    prev = np.full_like(Y, 1e9)
    cs = np.cumsum(np.c_[np.zeros(len(Y)), Y], 1)
    prev[:, 4:] = (cs[:, 4:T] - cs[:, 0:T - 4]) / 4.0
    dets = {
        "Full rule (this study)": S_full.astype(bool),
        "No overdispersion (Poisson, phi = 1)": _close_gaps((Y >= 10) & (Y >= 3 * Ec) & (z1 >= 4) & (tail(Ec, np.ones_like(ph)) < SURGE_P)),
        "Untrimmed baseline rate": _close_gaps((Y >= 10) & (Y >= 3 * Eu) & (zu >= 4) & (tail(Eu, phu) < SURGE_P)),
        "z >= 4 only": _close_gaps((Y >= 10) & (z >= 4)),
        "Ratio only (Y >= 3E)": _close_gaps((Y >= 10) & (Y >= 3 * Ec)),
        "Raw count jump (no exposure)": _close_gaps((Y >= 10) & (Y >= 3 * prev)),
    }
    rows = []
    def score(name, Sx, tr, sample):
        fl = int(Sx.sum()); hit = int((Sx & tr).sum())
        eps = episodes_from_flags(Sx)
        rows.append(dict(detector=name, sample=sample, series=int(len(Sx)), flagged_quarters=fl,
                         episodes=len(eps), lawyer_burst_quarters=int(tr.sum()),
                         recall_lawyer_bursts=hit / max(int(tr.sum()), 1),
                         share_flagged_that_are_lawyer_bursts=hit / max(fl, 1)))
    for nm, Sx in dets.items():
        score(nm, Sx, truth, "all series")
    # PELT-only on a random sample (Python loop), with the full rule on the same sample for comparison
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(Y), min(n_pelt, len(Y)), replace=False)
    Sp = np.zeros((len(idx), T), bool); pen = 2 * np.log(T) + 2
    for j, i in enumerate(idx):
        cps, rates = pelt_poisson(Y[i], M[i], pen, phi=float(phi[i]))
        bnd = [0] + cps + [T]; base = np.median(rates) if len(rates) else 0
        for (a, c_), r in zip(zip(bnd[:-1], bnd[1:]), rates):
            if base > 0 and r >= 3 * base:
                Sp[j, a:c_] = True
    Sp &= Y[idx] >= 10
    score("PELT change points only", Sp, truth[idx], f"random {len(idx):,} series")
    score("Full rule (this study)", S_full[idx].astype(bool), truth[idx], f"random {len(idx):,} series")
    bench = pd.DataFrame(rows)
    bench.to_csv(os.path.join(out_tables, "detection_benchmark_real.csv"), index=False)
    log(f"  detection benchmark ({time.time() - t0:.0f} s):\n" + bench.round(3).to_string(index=False))
    return bench.to_dict("records")


def export_series(Y, L, root_q, pairs, D, out):
    """Compact export of the pair series so later analyses need no new Kaggle run."""
    from scipy import sparse
    d = os.path.join(out, "series"); os.makedirs(d, exist_ok=True)
    sparse.save_npz(os.path.join(d, "Y_pair_quarter.npz"), sparse.csr_matrix(Y.astype(np.float32)))
    sparse.save_npz(os.path.join(d, "L_lawyer_pair_quarter.npz"), sparse.csr_matrix(L.astype(np.float32)))
    np.savez_compressed(os.path.join(d, "root_quarter_totals.npz"), root_q=root_q.astype(np.int32))
    pt = pairs[["root", "pt", "a", "a_lw"]].copy()
    pt["drug"] = D.root_names[pt.root.values]; pt["event"] = D.pt_names[pt.pt.values]
    pt.to_csv(os.path.join(d, "pairs.csv.gz"), index=False, compression="gzip")
    log(f"  series exported to {d}")


def episodes_from_flags(S):
    P, T = S.shape
    pad = np.zeros((P, T + 2), np.int8); pad[:, 1:-1] = S
    d = np.diff(pad, axis=1)
    sp, st = np.nonzero(d == 1)
    ep, en = np.nonzero(d == -1)
    o1 = np.lexsort((st, sp)); o2 = np.lexsort((en, ep))
    return pd.DataFrame({"pair": sp[o1], "start": st[o1], "end": en[o2] - 1})


def pelt_poisson(y, m, pen, phi=1.0, min_seg=2):
    """Optimal partition (PELT) of a Poisson series with exposure m; returns change points and
    segment rates. Cost = -max log-likelihood / phi."""
    y = np.asarray(y, float); m = np.maximum(np.asarray(m, float), 1e-9)
    T = len(y)
    cy = np.r_[0, np.cumsum(y)]; cm = np.r_[0, np.cumsum(m)]
    F = np.full(T + 1, np.inf); F[0] = -pen
    last = np.zeros(T + 1, int)
    cands = np.array([0])
    for t in range(min_seg, T + 1):
        c = cands[t - cands >= min_seg]
        if len(c) == 0:
            cands = np.r_[cands, t - min_seg + 1]; continue
        Ys, Ms = cy[t] - cy[c], cm[t] - cm[c]
        cost = np.where(Ys > 0, -(Ys * np.log(np.maximum(Ys, 1e-300) / Ms) - Ys) / phi, 0.0)
        tot = F[c] + cost + pen
        j = int(np.argmin(tot)); F[t], last[t] = tot[j], c[j]
        # prune candidates that can never be optimal again
        keep_all = np.ones(len(cands), bool)
        sel = t - cands >= min_seg
        keep_all[np.where(sel)[0]] = (F[c] + cost) <= F[t]
        cands = np.r_[cands[keep_all], t - min_seg + 1]
    cps, t = [], T
    while t > 0:
        s_ = last[t]
        if s_ > 0:
            cps.append(s_)
        t = s_
    cps = sorted(cps)
    bounds = [0] + cps + [T]
    rates = [(cy[b] - cy[a]) / max(cm[b] - cm[a], 1e-9) for a, b in zip(bounds[:-1], bounds[1:])]
    return cps, rates


# =============================================================================
# 4. EPISODE FEATURES (no reporter-occupation field)
# =============================================================================
FEATURES = ["len_q", "log_peak_n", "log_peak_ratio", "peak_z", "log_excess", "rise", "fall",
            "us_share", "ctrymiss_share", "exp_share", "agemiss_share", "sexmiss_share", "evmiss_share",
            "template_share", "mean_npt", "mean_ndrug", "mean_loglag", "lag_missing",
            "d_us", "d_exp", "d_agemiss", "d_template", "d_npt", "d_loglag",
            "drug_concurrency", "event_concurrency", "pelt_ncp", "pelt_log_ratio", "log_pair_n"]


def episode_features(eps, pairs, tsl, Y, E, z, S, phi, T):
    P = len(pairs)
    # episode id per (pair, quarter) cell
    E_id = np.full((P, T), -1, np.int32)
    for i, (p, s, e) in enumerate(eps[["pair", "start", "end"]].itertuples(index=False)):
        E_id[p, s:e + 1] = i
    tsl["ep"] = E_id[tsl["pair"].values, tsl["q"].values]
    agg_cols = ["n", "lw", "us", "ctrymiss", "exp", "agemiss", "sexmiss", "evmiss", "lag_sum", "lag_n",
                "npt_sum", "ndrug_sum", "nuniq"]
    ep_sum = tsl[tsl.ep >= 0].groupby("ep")[agg_cols].sum().reindex(range(len(eps))).fillna(0)
    base = tsl[tsl.ep < 0].groupby("pair")[agg_cols].sum().reindex(range(P)).fillna(0)
    f = eps.copy()
    n = ep_sum["n"].values
    f["n_ep"] = n
    f["lw_share"] = ep_sum["lw"].values / np.maximum(n, 1)
    for c, nm in [("us", "us_share"), ("ctrymiss", "ctrymiss_share"), ("exp", "exp_share"),
                  ("agemiss", "agemiss_share"), ("sexmiss", "sexmiss_share"), ("evmiss", "evmiss_share")]:
        f[nm] = ep_sum[c].values / np.maximum(n, 1)
    f["template_share"] = 1 - ep_sum["nuniq"].values / np.maximum(n, 1)
    f["mean_npt"] = ep_sum["npt_sum"].values / np.maximum(n, 1)
    f["mean_ndrug"] = ep_sum["ndrug_sum"].values / np.maximum(n, 1)
    f["mean_loglag"] = np.where(ep_sum["lag_n"] > 0, ep_sum["lag_sum"] / np.maximum(ep_sum["lag_n"], 1), np.nan)
    f["lag_missing"] = 1 - ep_sum["lag_n"].values / np.maximum(n, 1)
    bp = base.loc[f["pair"].values]
    bn = np.maximum(bp["n"].values, 1)
    f["d_us"] = f["us_share"] - bp["us"].values / bn
    f["d_exp"] = f["exp_share"] - bp["exp"].values / bn
    f["d_agemiss"] = f["agemiss_share"] - bp["agemiss"].values / bn
    f["d_template"] = f["template_share"] - (1 - bp["nuniq"].values / bn)
    f["d_npt"] = f["mean_npt"] - bp["npt_sum"].values / bn
    bl = np.where(bp["lag_n"] > 0, bp["lag_sum"] / np.maximum(bp["lag_n"], 1), np.nan)
    f["d_loglag"] = f["mean_loglag"] - bl
    # burst shape
    pk, ln, pr, pz, ex, rise, fall = [], [], [], [], [], [], []
    for p, s, e in eps[["pair", "start", "end"]].itertuples(index=False):
        yy, ee, zz = Y[p, s:e + 1], E[p, s:e + 1], z[p, s:e + 1]
        j = int(np.argmax(yy))
        pk.append(yy[j]); pr.append(yy[j] / max(ee[j], 0.5)); pz.append(zz[j])
        ex.append(max((yy - ee).sum(), 0))
        prev = Y[p, max(0, s - 4):s]
        rise.append(np.log((yy[0] + 1) / (prev.mean() + 1)) if len(prev) else np.nan)
        nxt = Y[p, e + 1:e + 5]
        fall.append(np.log((yy[-1] + 1) / (nxt.mean() + 1)) if len(nxt) else np.nan)
    f["len_q"] = f["end"] - f["start"] + 1
    f["log_peak_n"] = np.log(np.array(pk, float))
    f["log_peak_ratio"] = np.log(np.array(pr, float))
    f["peak_z"] = np.array(pz, float)
    f["log_excess"] = np.log1p(np.array(ex, float))
    f["rise"] = rise; f["fall"] = fall
    # concurrency: share of the drug's (event's) time-series pairs surging in the same quarters
    roots, pts = pairs["root"].values, pairs["pt"].values
    rid_u, rinv = np.unique(roots, return_inverse=True)
    pid_u, pinv = np.unique(pts, return_inverse=True)
    Sdf = pd.DataFrame(S.astype(np.float32))
    S_root = Sdf.groupby(rinv).sum().reindex(range(len(rid_u))).fillna(0).values
    S_pt = Sdf.groupby(pinv).sum().reindex(range(len(pid_u))).fillna(0).values
    n_root = np.bincount(rinv); n_pt = np.bincount(pinv)
    dc, ecn = [], []
    for p, s, e in eps[["pair", "start", "end"]].itertuples(index=False):
        r_, t_ = rinv[p], pinv[p]
        dc.append(((S_root[r_, s:e + 1] - S[p, s:e + 1]) / max(n_root[r_] - 1, 1)).mean())
        ecn.append(((S_pt[t_, s:e + 1] - S[p, s:e + 1]) / max(n_pt[t_] - 1, 1)).mean())
    f["drug_concurrency"] = dc; f["event_concurrency"] = ecn
    f["log_pair_n"] = np.log(pairs["a"].values[f["pair"].values].astype(float))
    f["start_year"] = Q0_YEAR + f["start"] // 4
    # PELT on each surging pair
    pen = 2 * np.log(T) + 2
    ncp, lratio = {}, {}
    for p in np.unique(eps["pair"].values):
        cps, rates = pelt_poisson(Y[p], np.maximum(E[p], 1e-3) / max(E[p].mean(), 1e-3), pen, phi=phi[p])
        r = np.array(rates); pos = r[r > 0]
        ncp[p] = len(cps)
        lratio[p] = np.log(pos.max() / pos.min()) if len(pos) > 1 else 0.0
    f["pelt_ncp"] = f["pair"].map(ncp); f["pelt_log_ratio"] = f["pair"].map(lratio)
    f["label"] = (f["lw_share"] >= LW_LABEL).astype(int)
    return f


# =============================================================================
# 5. CLASSIFIER
# =============================================================================
def classifier_eval(f, out_tables, rng_seed=SEED):
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.impute import SimpleImputer
    from sklearn.model_selection import GroupKFold
    from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
    from sklearn.inspection import permutation_importance

    X = f[FEATURES].astype(float).values
    yv = f["label"].values
    groups = f["root"].values
    res = {}
    train = (f["start"] <= TRAIN_END_Q).values
    test = ~train

    def models():
        return {
            "gradient_boosting": HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05,
                                                                max_leaf_nodes=31, l2_regularization=1.0,
                                                                class_weight="balanced", random_state=rng_seed),
            "logistic": make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                                      LogisticRegression(max_iter=2000, class_weight="balanced")),
        }

    def metrics(y_true, p):
        if len(np.unique(y_true)) < 2:
            return dict(auroc=np.nan, auprc=np.nan, brier=np.nan, prevalence=float(np.mean(y_true)))
        prob = np.nanmin(p) >= 0 and np.nanmax(p) <= 1
        return dict(auroc=roc_auc_score(y_true, p), auprc=average_precision_score(y_true, p),
                    brier=brier_score_loss(y_true, p) if prob else np.nan, prevalence=float(np.mean(y_true)))

    def boot_ci(y_true, p, B=500):
        rng = np.random.default_rng(rng_seed)
        a, b = [], []
        for _ in range(B):
            i = rng.integers(0, len(y_true), len(y_true))
            if len(np.unique(y_true[i])) < 2:
                continue
            a.append(roc_auc_score(y_true[i], p[i])); b.append(average_precision_score(y_true[i], p[i]))
        return np.percentile(a, [2.5, 97.5]).tolist(), np.percentile(b, [2.5, 97.5]).tolist()

    oof = {k: np.full(len(f), np.nan) for k in models()}
    Xtr, ytr, gtr = X[train], yv[train], groups[train]
    rows = []
    if ytr.sum() >= 10 and (len(ytr) - ytr.sum()) >= 10:
        gkf = GroupKFold(n_splits=5)
        for k in models():
            pp = np.full(len(ytr), np.nan)
            for tr, te in gkf.split(Xtr, ytr, gtr):
                m = models()[k]
                m.fit(Xtr[tr], ytr[tr])
                pp[te] = m.predict_proba(Xtr[te])[:, 1]
            oof[k][np.where(train)[0]] = pp
            mt = metrics(ytr, pp); ci = boot_ci(ytr, pp)
            rows.append(dict(model=k, evaluation="grouped 5-fold CV (episodes starting <= 2022Q4)",
                             n=len(ytr), n_pos=int(ytr.sum()), **mt, auroc_ci=ci[0], auprc_ci=ci[1]))
        # single-feature baselines
        for feat in ["template_share", "log_peak_ratio", "exp_share", "agemiss_share"]:
            v = f.loc[train, feat].fillna(f[feat].median()).values
            mt = metrics(ytr, v)
            rows.append(dict(model=f"single feature: {feat}", evaluation="training-era episodes", n=len(ytr),
                             n_pos=int(ytr.sum()), **mt))
        # temporal test
        final = {}
        for k in models():
            m = models()[k]; m.fit(Xtr, ytr); final[k] = m
            if test.sum() > 0:
                pt_ = m.predict_proba(X[test])[:, 1]
                oof[k][np.where(test)[0]] = pt_
                mt = metrics(yv[test], pt_)
                ci = boot_ci(yv[test], pt_) if len(np.unique(yv[test])) == 2 else ([np.nan] * 2, [np.nan] * 2)
                rows.append(dict(model=k, evaluation="temporal test (episodes starting >= 2023Q1)",
                                 n=int(test.sum()), n_pos=int(yv[test].sum()), **mt,
                                 auroc_ci=ci[0], auprc_ci=ci[1]))
        # permutation importance on training-era OOF folds is costly; use the temporal test if possible
        gb = final["gradient_boosting"]
        Xi, yi = (X[test], yv[test]) if (test.sum() > 50 and len(np.unique(yv[test])) == 2) else (Xtr, ytr)
        pi = permutation_importance(gb, Xi, yi, scoring="roc_auc", n_repeats=10, random_state=rng_seed)
        imp = pd.DataFrame({"feature": FEATURES, "importance_mean": pi.importances_mean,
                            "importance_sd": pi.importances_std}).sort_values("importance_mean", ascending=False)
        imp.to_csv(os.path.join(out_tables, "feature_importance.csv"), index=False)
        res["importance"] = imp.head(10).to_dict("records")
    else:
        log("  too few litigation-labelled episodes for a classifier; skipped")
    perf = pd.DataFrame(rows)
    perf.to_csv(os.path.join(out_tables, "classifier_performance.csv"), index=False)
    f["p_gb"] = oof["gradient_boosting"]; f["p_logit"] = oof["logistic"]
    res["performance"] = perf.to_dict("records")
    return f, res


# =============================================================================
# 6. DISPROPORTIONALITY AND DISTORTION
# =============================================================================
def ror_ci(a, b, c, d):
    a, b, c, d = [np.asarray(x, float) for x in (a, b, c, d)]
    z = (a == 0) | (b == 0) | (c == 0) | (d == 0)
    a, b, c, d = a + 0.5 * z, b + 0.5 * z, c + 0.5 * z, d + 0.5 * z
    lr = np.log(a * d / (b * c)); se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return lr, lr - 1.96 * se, lr + 1.96 * se


def signal_table(sigt, tot, remove=None):
    """remove: array (len sigt) of reports removed from the pair and from all margins."""
    a = sigt["a"].values.astype(float)
    n1 = tot["root_tot"][sigt["root"].values].astype(float)
    e = tot["pt_tot"][sigt["pt"].values].astype(float)
    N = float(tot["N"])
    if remove is not None:
        a, n1, e, N = a - remove, n1 - remove, e - remove, N - remove
    lr, lo, hi = ror_ci(a, n1 - a, e - a, N - n1 - e + a)
    return lr, lo, (a >= MIN_SIG) & (lo > 0)


def signal_table_nolw(sigt, tot):
    a = (sigt["a"] - sigt["a_lw"]).values.astype(float)
    n1 = (tot["root_tot"] - tot["root_lw"])[sigt["root"].values].astype(float)
    e = (tot["pt_tot"] - tot["pt_lw"])[sigt["pt"].values].astype(float)
    N = float(tot["N"] - tot["N_lw"])
    lr, lo, hi = ror_ci(a, n1 - a, e - a, N - n1 - e + a)
    return lr, lo, (a >= MIN_SIG) & (lo > 0)


# =============================================================================
# 7. REFERENCE SET OF LITIGATED PAIRS
# =============================================================================
def match_roots(D, names):
    rx = r"\b(?:" + "|".join(re.escape(norm_name(n)) for n in names) + r")\b"
    s = pd.Series(D.root_names.astype(str))
    return np.where(s.str.contains(rx, regex=True).values)[0]


def reference_eval(D, tot, pairs, eps_f, T, out_tables):
    rows, series = [], []
    pair_key = {(int(r), int(p)): i for i, (r, p) in enumerate(zip(pairs["root"].values, pairs["pt"].values))}
    U = tot["U"]
    lw = (D.occ == OCC_LW)
    for rid_, mdl, year, names, pts, src in LITIGATED:
        roots = match_roots(D, names)
        ptc = [D.pt_index[p] for p in pts if p in D.pt_index]
        missing = [p for p in pts if p not in D.pt_index]
        row = dict(id=rid_, mdl=mdl, mdl_year=year, n_roots=len(roots), pts_found=len(ptc),
                   pts_missing="; ".join(missing), source=src)
        if len(roots) == 0 or len(ptc) == 0:
            row["status"] = "drug or event not found"; rows.append(row); continue
        # composite series
        sm = np.isin(D.drug_role, (1, 2)) & U[D.drug_rid] & np.isin(D.root_of_code[D.drug_ing], roots)
        exp_r = np.unique(D.drug_rid[sm])
        evf = np.zeros(D.NREP, bool); evf[D.reac_rid[np.isin(D.reac_pt, ptc)]] = True
        evf &= U
        case = exp_r[evf[exp_r]]
        Yq = np.bincount(D.q[case], minlength=T); Mq = np.bincount(D.q[exp_r], minlength=T) - Yq
        Lq = np.bincount(D.q[case[lw[case]]], minlength=T)
        E, z, phi, b = expected_counts(Yq[None, :], Mq[None, :])
        S = surge_flags(Yq[None, :], E, z, phi)[0]
        a = len(case); n1 = len(exp_r); e = int(evf.sum()); N = tot["N"]
        a_lw = int(lw[case].sum()); n1_lw = int(lw[exp_r].sum()); e_lw = int((evf & lw).sum()); N_lw = tot["N_lw"]
        lr, lo, _ = ror_ci(a, n1 - a, e - a, N - n1 - e + a)
        lr2, lo2, _ = ror_ci(a - a_lw, (n1 - n1_lw) - (a - a_lw), (e - e_lw) - (a - a_lw),
                             (N - N_lw) - (n1 - n1_lw) - (e - e_lw) + (a - a_lw))
        sq = np.where(S)[0]
        row.update(status="ok", reports=a, lawyer_reports=a_lw, lawyer_share=a_lw / max(a, 1),
                   ror=float(np.exp(lr)), ror_lo=float(np.exp(lo)), ror_nolawyer=float(np.exp(lr2)),
                   ror_nolawyer_lo=float(np.exp(lo2)),
                   signal=bool(a >= 3 and lo > 0), signal_nolawyer=bool(a - a_lw >= 3 and lo2 > 0),
                   surge_quarters=len(sq), first_surge=quarter_label(sq[0]) if len(sq) else "",
                   peak_quarter=quarter_label(int(np.argmax(Yq))) if a else "",
                   lawyer_share_surge=float(Lq[sq].sum() / max(Yq[sq].sum(), 1)) if len(sq) else np.nan)
        # database-wide episodes for this drug-event (single ingredient x single PT pairs)
        ep_hits = []
        for r_ in roots:
            for p_ in ptc:
                i = pair_key.get((int(r_), int(p_)))
                if i is not None:
                    ep_hits.append(eps_f[eps_f.pair == i])
        eh = pd.concat(ep_hits) if ep_hits else pd.DataFrame()
        row["db_episodes"] = len(eh)
        row["db_litigation_episodes"] = int(eh["label"].sum()) if len(eh) else 0
        row["db_max_lawyer_share"] = float(eh["lw_share"].max()) if len(eh) else np.nan
        row["db_max_p_gb"] = float(eh["p_gb"].max()) if len(eh) and "p_gb" in eh else np.nan
        row["db_first_episode"] = quarter_label(int(eh["start"].min())) if len(eh) else ""
        rows.append(row)
        for t in range(T):
            series.append((rid_, quarter_label(t), t, int(Yq[t]), int(Lq[t]), int(Mq[t]), float(E[0, t]), bool(S[t])))
    ref = pd.DataFrame(rows)
    ref.to_csv(os.path.join(out_tables, "reference_litigated_pairs.csv"), index=False)
    ser = pd.DataFrame(series, columns=["id", "quarter", "q", "reports", "lawyer_reports", "other_drug_reports",
                                        "expected", "surge"])
    ser.to_csv(os.path.join(out_tables, "reference_quarterly_series.csv"), index=False)
    return ref, ser


# =============================================================================
# 8. FIGURES (quick look; publication figures are redrawn from the tables)
# =============================================================================
def quick_figures(out_fig, mix, ref_ser, f, perf):
    fig, ax = plt.subplots(figsize=(6, 3))
    yr = mix.groupby("year")[["reports", "lawyer"]].sum()
    ax.plot(yr.index, 100 * yr["lawyer"] / yr["reports"], marker="o", color="#D55E00")
    ax.set_xlabel("Year of receipt"); ax.set_ylabel("Lawyer-submitted reports (%)")
    fig.tight_layout(); fig.savefig(os.path.join(out_fig, "lawyer_share_by_year.png"), dpi=200); plt.close(fig)
    ids = ref_ser.groupby("id")["reports"].sum().sort_values(ascending=False).index[:6]
    fig, axs = plt.subplots(2, 3, figsize=(10, 5), sharex=True)
    for ax, i in zip(axs.ravel(), ids):
        s = ref_ser[ref_ser.id == i]
        ax.bar(s.q, s.reports, color="#BBBBBB", width=1)
        ax.bar(s.q, s.lawyer_reports, color="#D55E00", width=1)
        ax.plot(s.q, s.expected, color="#0072B2", lw=1)
        ax.scatter(s.q[s.surge], s.reports[s.surge], s=8, color="black", zorder=3)
        ax.set_title(i, fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(out_fig, "reference_series.png"), dpi=200); plt.close(fig)
    if "p_gb" in f and f["p_gb"].notna().any():
        from sklearn.metrics import roc_curve
        fig, ax = plt.subplots(figsize=(3.5, 3.5))
        for era, m in [("CV <=2022", f.start <= TRAIN_END_Q), ("test >=2023", f.start > TRAIN_END_Q)]:
            g = f[m & f.p_gb.notna()]
            if g.label.nunique() == 2:
                fp, tp, _ = roc_curve(g.label, g.p_gb); ax.plot(fp, tp, label=era)
        ax.plot([0, 1], [0, 1], ls=":", color="grey"); ax.legend(fontsize=7)
        ax.set_xlabel("False-positive rate"); ax.set_ylabel("True-positive rate")
        fig.tight_layout(); fig.savefig(os.path.join(out_fig, "classifier_roc.png"), dpi=200); plt.close(fig)


# =============================================================================
# MAIN
# =============================================================================
def find_new_quarter_dir(main_base):
    """Folder under /kaggle/input holding FDA quarterly ASCII files (loose or zipped), if any."""
    if not os.path.isdir("/kaggle/input"):
        return None
    hits = []
    for dirpath, _, fnames in os.walk("/kaggle/input"):
        if any(QFILE.match(f) for f in fnames) or any(re.match(r"faers_ascii_\d{4}q[1-4]\.zip$", f, re.I) for f in fnames):
            hits.append(dirpath)
    return os.path.commonpath(hits) if hits else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DEFAULT_BASE)
    ap.add_argument("--new-quarters", default="auto",
                    help="folder with FDA quarterly ASCII files (DEMO24Q1.txt ...); 'auto' searches /kaggle/input; 'none' to skip")
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--cache", default=DEFAULT_CACHE)
    ap.add_argument("--sqlite", default=None)
    ap.add_argument("--rebuild", action="store_true")
    args, _ = ap.parse_known_args()
    t_start = time.time()
    for sub in ("tables", "figures"):
        os.makedirs(os.path.join(args.out, sub), exist_ok=True)
    Tt = lambda n: os.path.join(args.out, "tables", n)
    Ff = lambda n: os.path.join(args.out, "figures", n)

    if args.rebuild or not os.path.exists(os.path.join(args.cache, "arrays.npz")):
        sources = [Source(args.base, args.sqlite)]
        nq = None if args.new_quarters == "none" else (find_new_quarter_dir(args.base) if args.new_quarters == "auto"
                                                         else args.new_quarters)
        if nq:
            qs = QuarterSource(nq)
            if qs.has("demo"):
                sources.append(qs)
                log(f"Newer FDA quarters found in {nq}: {qs.quarters()}")
        else:
            log("No newer FDA quarterly files found (temporal test will use 2023 data only)")
        build_cache(sources, args.cache)
    D = Data(args.cache)
    results = {"sources": json.load(open(os.path.join(args.cache, "sources.json")))}
    qv = D.q[(D.q >= 0) & D.f_d2]
    # last quarter with at least 20% of the median quarterly volume (drops near-empty trailing quarters)
    cnt = np.bincount(qv)
    good = np.where(cnt >= 0.2 * np.median(cnt[cnt > 0]))[0]
    T = int(good.max()) + 1
    log(f"Quarters analysed: {quarter_label(0)} to {quarter_label(T - 1)} ({T} quarters)")
    results["quarters"] = [quarter_label(0), quarter_label(T - 1)]

    # ---------------------------------------------------------------- reporter mix over time
    has_reac = np.zeros(D.NREP, bool); has_reac[D.reac_rid] = True
    U0 = D.f_d2 & has_reac & (D.q >= 0) & (D.q < T)
    mix = pd.DataFrame({"q": np.arange(T),
                        "reports": np.bincount(D.q[U0], minlength=T)[:T],
                        "lawyer": np.bincount(D.q[U0 & (D.occ == OCC_LW)], minlength=T)[:T],
                        "consumer": np.bincount(D.q[U0 & (D.occ == OCC_CN)], minlength=T)[:T],
                        "hcp": np.bincount(D.q[U0 & (D.occ == OCC_HCP)], minlength=T)[:T]})
    mix["quarter"] = [quarter_label(q) for q in mix.q]; mix["year"] = Q0_YEAR + mix.q // 4
    mix.to_csv(Tt("quarterly_reporter_mix.csv"), index=False)

    # ---------------------------------------------------------------- aggregation
    sigt, pairs, tsl, tot = aggregate(D, T)
    P = len(pairs)
    Y = np.zeros((P, T), np.float32)
    Y[tsl["pair"].values, tsl["q"].values] = tsl["n"].values
    M = tot["root_q"][pairs["root"].values][:, :T].astype(np.float32) - Y
    E, z, phi, b = expected_counts(Y, M)
    S = surge_flags(Y, E, z, phi)
    eps = episodes_from_flags(S)
    eps["root"] = pairs["root"].values[eps["pair"].values]
    eps["pt"] = pairs["pt"].values[eps["pair"].values]
    log(f"Surges: {int(S.any(1).sum()):,} of {P:,} pairs have >= 1 surge quarter; {len(eps):,} episodes")
    try:
        L = np.zeros((P, T), np.float32)
        L[tsl["pair"].values, tsl["q"].values] = tsl["lw"].values
        results["detection_benchmark"] = detection_benchmark(Y, M, E, z, phi, L, S, T, os.path.join(args.out, "tables"))
        export_series(Y, L, tot["root_q"][:, :T], pairs, D, args.out)
        del L
    except Exception as ex:  # the benchmark must never stop the main analysis
        log(f"  detection benchmark skipped: {ex!r}")
    f = episode_features(eps, pairs, tsl, Y, E, z, S, phi, T)
    f["drug"] = D.root_names[f["root"].values]; f["event"] = D.pt_names[f["pt"].values]
    f["start_q"] = [quarter_label(q) for q in f.start]; f["end_q"] = [quarter_label(q) for q in f.end]
    log(f"  litigation-labelled episodes (lawyer share >= {LW_LABEL}): {int(f.label.sum()):,} "
        f"({100 * f.label.mean():.1f}%)")
    results["pairs_ts"] = P; results["pairs_with_surge"] = int(S.any(1).sum()); results["episodes"] = len(f)
    results["litigation_episodes"] = int(f.label.sum())

    # ---------------------------------------------------------------- classifier
    f, cres = classifier_eval(f, os.path.join(args.out, "tables"))
    results["classifier"] = cres

    # ---------------------------------------------------------------- distortion
    lr0, lo0, s0 = signal_table(sigt, tot)
    lr1, lo1, s1 = signal_table_nolw(sigt, tot)
    sp_index = pd.Series(np.arange(len(sigt)), index=pd.MultiIndex.from_arrays([sigt.root.values, sigt.pt.values]))
    pair_sig_idx = sp_index.reindex(pd.MultiIndex.from_arrays([pairs.root.values, pairs.pt.values])).values
    rem_all = np.zeros(len(sigt)); rem_pred = np.zeros(len(sigt))
    for p, s_, e_, pg in f[["pair", "start", "end", "p_gb"]].itertuples(index=False):
        i = pair_sig_idx[p]
        if np.isfinite(i):
            c = Y[p, s_:e_ + 1].sum()
            rem_all[int(i)] += c
            if np.isfinite(pg) and pg >= 0.5:
                rem_pred[int(i)] += c
    lr2, lo2, s2 = signal_table(sigt, tot, rem_all)
    lr3, lo3, s3 = signal_table(sigt, tot, rem_pred)
    dist = []
    for nm, s_ in [("without lawyer reports", s1), ("without own surge-episode reports", s2),
                   ("without own predicted-litigation episodes", s3)]:
        dist.append(dict(analysis=nm, signals_all=int(s0.sum()), signals_after=int(s_.sum()),
                         lost=int((s0 & ~s_).sum()), gained=int((~s0 & s_).sum()),
                         lost_pct=100 * (s0 & ~s_).sum() / max(s0.sum(), 1)))
    dist = pd.DataFrame(dist); dist.to_csv(Tt("signal_distortion_summary.csv"), index=False)
    results["distortion"] = dist.to_dict("records")
    chg = sigt.copy()
    chg["drug"] = D.root_names[chg.root.values]; chg["event"] = D.pt_names[chg.pt.values]
    chg["ror"] = np.exp(lr0); chg["ror_lo"] = np.exp(lo0); chg["ror_nolawyer"] = np.exp(lr1)
    chg["ror_nolawyer_lo"] = np.exp(lo1); chg["signal"] = s0; chg["signal_nolawyer"] = s1
    chg["signal_nosurge"] = s2; chg["surge_reports"] = rem_all
    changed = chg[(s0 != s1) | (s0 != s2)].sort_values("a_lw", ascending=False)
    changed.drop(columns=["root", "pt"]).to_csv(Tt("signals_changed.csv"), index=False)
    log("Distortion:\n" + dist.to_string(index=False))

    # ---------------------------------------------------------------- reference set
    ref, ref_ser = reference_eval(D, tot, pairs, f, T, os.path.join(args.out, "tables"))
    ok = ref[ref.status == "ok"]
    results["reference"] = dict(n=len(ref), found=len(ok),
                                with_surge=int((ok.surge_quarters > 0).sum()),
                                with_litigation_episode=int((ok.db_litigation_episodes > 0).sum()),
                                median_lawyer_share=float(ok.lawyer_share.median()) if len(ok) else None,
                                signal_lost_without_lawyers=int((ok.signal & ~ok.signal_nolawyer).sum()))
    log("Reference litigated pairs:\n" + ref[["id", "reports", "lawyer_share", "surge_quarters", "first_surge",
                                              "lawyer_share_surge", "ror", "ror_nolawyer", "db_episodes",
                                              "db_litigation_episodes", "db_max_p_gb"]].to_string(index=False))
    # base rate among all time-series pairs, for comparison
    lit_pairs = f.groupby("pair")["label"].max()
    results["base_rate_pairs_with_litigation_episode"] = float(lit_pairs.reindex(range(P)).fillna(0).mean())

    # ---------------------------------------------------------------- save
    keep_cols = ["pair", "drug", "event", "start_q", "end_q", "start", "end", "n_ep", "lw_share", "label",
                 "p_gb", "p_logit"] + FEATURES
    f[keep_cols].to_csv(Tt("episodes.csv.gz"), index=False, compression="gzip")
    top = (f.sort_values("n_ep", ascending=False).head(200)[["drug", "event", "start_q", "end_q", "n_ep",
                                                             "lw_share", "p_gb"]])
    top.to_csv(Tt("top_episodes.csv"), index=False)
    lwtop = pd.DataFrame({"drug": D.root_names, "reports": tot["root_tot"], "lawyer_reports": tot["root_lw"]})
    lwtop = lwtop[lwtop.lawyer_reports > 0].sort_values("lawyer_reports", ascending=False).head(50)
    lwtop.to_csv(Tt("top_drugs_lawyer_reports.csv"), index=False)
    quick_figures(os.path.join(args.out, "figures"), mix, ref_ser, f, cres)
    results["runtime_min"] = (time.time() - t_start) / 60
    with open(os.path.join(args.out, "results.json"), "w") as fh:
        json.dump(results, fh, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    with open(os.path.join(args.out, "run_log.txt"), "w") as fh:
        fh.write("\n".join(LOG_LINES))
    log(f"Done in {results['runtime_min']:.1f} min. Results in {args.out}")


if __name__ == "__main__":
    main()
