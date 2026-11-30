"""Comorbidity of the referral-level liver cohort, computed from raw claim diagnosis rows.

Input: data/raw/livrtl_dx.csv.gz, written by R/00_extract.R (one row per referral claim of a liver patient:
pid, year, FKL15A, FKL16, FKL17A, FKL18, SDX). Output: the two tables of pillar G, in the shape the engine wrote them
(eng_comorbid, eng_comorbid_count), with two corrections made in edition 4:

  1. A missing diagnosis field is not a diagnosis. A condition counts for a patient only when a code is present;
     the SQL of editions 2 and 3 added NULLs, which put patients with empty fields into the "3+" row.
  2. The share is taken over the patients who have referral claims (the cohort the report names), not over the whole
     analytic cohort, which also holds patients seen only in primary care.

Same reading rules as the engine: the entry diagnosis field FKL15A and the secondary diagnosis string SDX are read
(FKL16, FKL17A and FKL18 are not), a code matches at the start of FKL15A or after a non-letter in SDX, years 2015-2024.
"""
import numpy as np
import pandas as pd

# key, ICD-10 pattern, label as the engine wrote it
TRACKED = [
    ("dm", "E1[0-4]", "Diabetes (E10-14)"),
    ("ht", "I1[0-5]", "Hipertensi (I10-15)"),
    ("ihd", "I2[0-5]", "Penyakit Jantung Iskemik (I20-25)"),
    ("obesity", "E6[5-8]", "Obesitas (E65-68)"),
    ("ckd", "N1[789]", "Penyakit Ginjal Kronik (N17-19)"),
    ("anemia", "D6[0-4]", "Anemia (D60-64)"),
    ("hiv", "B2[0-4]", "HIV (B20-24)"),
    ("tb", "A1[5-9]", "Tuberkulosis (A15-19)"),
]
COUNTED = ["dm", "ht", "ihd", "ckd", "obesity"]      # the five conditions behind the count of pillar G.2


def patient_flags(raw: pd.DataFrame) -> pd.DataFrame:
    """One row per patient with a True/False column for every tracked condition (False when no code is present)."""
    d = raw[(raw["year"] >= 2015) & (raw["year"] <= 2024)].copy()
    dx = d["FKL15A"].fillna("").astype(str).str.upper()
    sdx = d["SDX"].fillna("").astype(str).str.upper()
    for key, rx, _ in TRACKED:
        d[key] = dx.str.match(f"^{rx}") | sdx.str.contains(f"(?:^|[^A-Z]){rx}", regex=True)
    return d.groupby("pid")[[k for k, _, _ in TRACKED]].any()


def comorbid(flags: pd.DataFrame) -> pd.DataFrame:
    """Patients per condition and share of the referral-level cohort (same columns as eng_comorbid)."""
    n_ref = len(flags)
    out = pd.DataFrame({"komorbid": [lab for _, _, lab in TRACKED],
                        "n_pts": [int(flags[k].sum()) for k, _, _ in TRACKED]})
    out["pct"] = np.round(100 * out["n_pts"] / n_ref, 1)
    return out.sort_values("n_pts", ascending=False, kind="stable").reset_index(drop=True)


def comorbid_count(flags: pd.DataFrame) -> pd.DataFrame:
    """Patients by number of the five counted conditions: 0, 1, 2, 3+ (same columns as eng_comorbid_count)."""
    ncc = flags[COUNTED].sum(axis=1)
    lab = ncc.map(lambda n: "0" if n == 0 else "1" if n == 1 else "2" if n == 2 else "3+")
    out = lab.value_counts().rename_axis("n_komorbid").reset_index(name="n_pts")
    out = out.set_index("n_komorbid").reindex(["0", "1", "2", "3+"], fill_value=0).reset_index()
    out["pct"] = np.round(100 * out["n_pts"] / out["n_pts"].sum(), 1)
    return out


def count_is_consistent(cc: pd.DataFrame, cm: pd.DataFrame) -> bool:
    """The identity every comorbidity count must satisfy: patients by number of conditions cannot carry more
    conditions than the condition table lists. Used to test a published count without access to the claims."""
    labels = {lab for k, _, lab in TRACKED if k in COUNTED}
    total = int(cm.loc[cm["komorbid"].isin(labels), "n_pts"].sum())
    n = dict(zip(cc["n_komorbid"].astype(str), cc["n_pts"]))
    least = n.get("1", 0) + 2 * n.get("2", 0) + 3 * n.get("3+", 0)
    return least <= total
