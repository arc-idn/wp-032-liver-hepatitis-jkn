"""NCD-T-04 cost figures on the verified amount (FKL48), rebuilt from raw referral-claim rows.

Why this file exists. The engine of 5 September 2026 (R/sql_engine/01_engine_liver_hepatitis.R, 02_analysis_extras.R) summed
FKL47, the CLAIMED amount, inside PostgreSQL. Every ARC cost figure uses FKL48, the VERIFIED amount (decision of 7 November
2026). The raw rows now carry both columns (R/00_extract.R writes data/raw/livrtl_dx.csv.gz with PSTV15, FKL19A, FKL47 and
FKL48, and data/raw/member_province.csv.gz), so the cost tables are rebuilt here, in Python, with no database.

Order of work (the same order as the NCD-P-05 rebuild):
  1. The same code is run on FKL47 and must give the frozen tables of the engine back (parity check, below).
  2. Only then is it run on FKL48, and the FKL48 tables are the ones the report shows.
A claim whose amount is missing or not above zero is left out of every cost figure, as the engine did for FKL47.

Reading rules copied from the engine (R/sql_engine/01_engine_liver_hepatitis.R):
  - a hospital claim is in the case universe when a liver code (B15-B19, K70-K77) sits in FKL15A, FKL16, FKL17A or FKL18, or
    in the secondary diagnosis string SDX (word boundary);
  - its diagnostic code is the first liver code found in FKL15A, FKL17A, FKL16, FKL18 and then SDX; the group rank is
    1 viral hepatitis, 2 cirrhosis and fibrosis (K70, K74), 3 hepatic failure (K72), 4 other liver disease;
  - level of care: FKL10 = 2 is inpatient, anything else outpatient; the case-mix group is FKL19A, trimmed and in capitals;
  - every amount is projected with PSTV15, the participant weight of the claim row.
"""
import os
import numpy as np
import pandas as pd

LIV3 = r"^(?:B1[5-9]|K7[0-7])"
LIV_ANY = r"(B1[5-9]|K7[0-7])"
SDX_RX = r"(?:^|[^A-Z])(?:B1[5-9]|K7[0-7])"
SEG_RANK = {"PBI APBN": 1, "PBI APBD": 2, "Bukan Pekerja": 3, "PBPU (Mandiri)": 4, "PPU": 5}
AGE_BR = [-1, 14, 24, 34, 44, 54, 64, 74, np.inf]
AGE_LB = ["0-14", "15-24", "25-34", "35-44", "45-54", "55-64", "65-74", "75+"]
RAW_COLS = ["pid", "year", "FKL10", "FKL15A", "FKL16", "FKL17A", "FKL18", "SDX", "PSTV15", "FKL19A", "FKL47", "FKL48"]
# the numbers the extract must reproduce before any cost figure is trusted (the engine's own counts)
EXPECTED_CLAIMS_IN_UNIVERSE = 80878   # sum of eng_util_year raw_visits at referral level = claims with FKL47 > 0 (eng_cost_year)


def rnd(x, d=0):
    """SQL round() on numeric: halves away from zero (numpy and R round halves to even)."""
    x = np.asarray(x, dtype=float)
    return np.sign(x) * np.floor(np.abs(x) * 10 ** d + 0.5 + 1e-7) / 10 ** d


def has_cost_columns(path):
    """True when the raw claim file carries the amount columns (it does after the extension of R/00_extract.R is run)."""
    if not os.path.exists(path):
        return False
    head = pd.read_csv(path, nrows=0)
    return all(c in head.columns for c in ("PSTV15", "FKL19A", "FKL47", "FKL48"))


def read_claims(path):
    d = pd.read_csv(path, dtype={"pid": str, "FKL15A": str, "FKL16": str, "FKL17A": str, "FKL18": str, "SDX": str, "FKL19A": str})
    return d


def _first_liver3(s):
    """upper(left(trim(col), 3)) when it is a liver code, otherwise missing (the engine's nc())."""
    t = s.fillna("").astype(str).str.strip(" ").str.upper().str[:3]
    return t.where(t.str.match(LIV3), other=np.nan)


def universe(cl, amount):
    """The engine's `mh` table among referral claims: the claims that pass the case rule, with code, group rank, level, group, cost."""
    up = {c: cl[c].fillna("").astype(str).str.upper() for c in ("FKL15A", "FKL16", "FKL17A", "FKL18", "SDX")}
    rule = (up["FKL15A"].str.contains(LIV3) | up["FKL16"].str.contains(LIV3) | up["FKL17A"].str.contains(LIV3)
            | up["FKL18"].str.contains(LIV3) | up["SDX"].str.contains(SDX_RX))
    m = cl[rule].copy()
    code = _first_liver3(m["FKL15A"])
    for c in ("FKL17A", "FKL16", "FKL18"):
        code = code.fillna(_first_liver3(m[c]))
    sdx = m["SDX"].fillna("").astype(str).str.upper().str.extract(LIV_ANY, expand=False)
    code = code.fillna(sdx)
    g = pd.Series(9, index=m.index)
    g[code.str.match(LIV3, na=False)] = 4
    g[code.isin(["K72"])] = 3
    g[code.isin(["K70", "K74"])] = 2
    g[code.str.match(r"^B1[5-9]", na=False)] = 1
    m["grank"] = g
    m["lvl"] = np.where(m["FKL10"] == 2, "fkrtl_inp", "fkrtl_out")
    m["yr"] = m["year"].astype(int)
    m["w"] = m["PSTV15"].astype(float)
    m["cbg"] = m["FKL19A"].where(m["FKL19A"].notna(), None)
    m["cbg"] = m["cbg"].map(lambda v: v.strip(" ").upper() if isinstance(v, str) else None)
    a = m[amount].astype(float)
    m["cost"] = a.where(a > 0)
    return m


def claim_tables(m):
    """cost_year, cirr_cost_year, cost_setting, cbg_top, cirr_cost_per_adm: the engine's five claim-level cost tables."""
    p = m[m["cost"].notna()].copy()
    p["cw"] = p["cost"] * p["w"]
    out = {}
    rows = []
    for yr, g in p.groupby("yr"):
        rows.append(dict(yr=int(yr), n_claims=len(g), total_bil_idr=float(rnd(g["cw"].sum() / 1e9, 1)),
                         mean_cost=float(rnd(g["cost"].mean())), median_cost=float(g["cost"].median())))
    out["eng_cost_year"] = pd.DataFrame(rows)
    rows = []
    for yr, g in p.groupby("yr"):
        c = g[g["grank"].isin([2, 3])]
        rows.append(dict(yr=int(yr), cirr_bil=float(rnd(c["cw"].sum() / 1e9, 1)), all_liver_bil=float(rnd(g["cw"].sum() / 1e9, 1)),
                         n_cirr_claims=len(c)))
    out["eng_cirr_cost_year"] = pd.DataFrame(rows)
    inp = p["lvl"] == "fkrtl_inp"
    kat = np.where(inp & p["grank"].isin([2, 3]), "Sirosis/Gagal Hati - Rawat Inap",
          np.where(inp & (p["grank"] == 1), "Hepatitis Virus - Rawat Inap",
          np.where(inp, "Penyakit Hati Lain - Rawat Inap", "Rawat Jalan Hati")))
    rows = []
    for k, g in p.groupby(pd.Series(kat, index=p.index)):
        rows.append(dict(kategori=k, n_claims=len(g), total_bil_idr=float(rnd(g["cw"].sum() / 1e9, 2)), mean_cost=float(rnd(g["cost"].mean()))))
    out["eng_cost_setting"] = pd.DataFrame(rows).sort_values("total_bil_idr", ascending=False, kind="stable").reset_index(drop=True)
    b = p[p["cbg"].notna() & (p["cbg"] != "")]
    rows = []
    for k, g in b.groupby("cbg"):
        rows.append(dict(cbg=k, n_claims=len(g), total_bil_idr=float(rnd(g["cw"].sum() / 1e9, 2)), mean_cost=float(rnd(g["cost"].mean()))))
    cb = pd.DataFrame(rows).sort_values(["total_bil_idr", "cbg"], ascending=[False, True], kind="stable").head(15)
    out["eng_cbg_top"] = cb.reset_index(drop=True)
    a = p[(p["lvl"] == "fkrtl_inp") & p["grank"].isin([2, 3])]
    rows = []
    for yr, g in a.groupby("yr"):
        rows.append(dict(yr=int(yr), n_adm=len(g), mean_cost_per_adm=float(rnd(g["cost"].mean())), median_cost_per_adm=float(g["cost"].median())))
    out["eng_cirr_cost_per_adm"] = pd.DataFrame(rows)
    return out


def patient_costs(m, pids):
    """Total and cirrhosis cost per patient over the case-universe claims (missing when a patient has no claim with an amount)."""
    p = m[m["cost"].notna()]
    tc = p.groupby("pid")["cost"].sum()
    cc = p[p["grank"].isin([2, 3])].groupby("pid")["cost"].sum()
    return tc.reindex(pids).to_numpy(), cc.reindex(pids).to_numpy()


def _wmean(v, w):
    ok = ~np.isnan(v)
    return np.sum(v[ok] * w[ok]) / np.sum(w[ok])


def _conc_index(d, num):
    """The engine's ci_of(): group by membership segment, rank, 2 * sum(p (cw - .5) y) / sum(p y).
    In the engine y is `sum(num * w) / sum(w)` written inside the same summarise() that has just redefined w as the group
    total, so y is the unweighted group sum of `num`; the same reading is kept here so that the published indices come back."""
    d = d[d["seg_lab"].isin(SEG_RANK)]
    g = d.assign(r=d["seg_lab"].map(SEG_RANK), v=d[num].astype(float)).groupby("r").apply(
        lambda x: pd.Series({"w": x["w"].sum(), "y": x["v"].sum()}), include_groups=False).sort_index()
    p = g["w"] / g["w"].sum()
    cw = p.cumsum() - p / 2
    return float(rnd(2 * np.sum(p * (cw - 0.5) * g["y"]) / np.sum(p * g["y"]), 4))


def patient_tables(pt, frozen, prov_member=None):
    """Tables derived from the patient's total cost. `pt` holds the frozen patient frame with total_cost and cirr_cost replaced
    by the amount being tabulated. `frozen` maps table names to the frozen engine tables (for the unchanged columns and for
    the rows the engine kept). `prov_member` is the participant-record province per patient (from R/00_extract.R), or None."""
    out = {}
    w = pt["w"].to_numpy(float)
    tc = pt["total_cost"].to_numpy(float)
    pos = pt[pt["total_cost"] > 0].sort_values("total_cost", ascending=False, kind="stable")
    cum = np.cumsum(pos["total_cost"] * pos["w"]) / np.sum(pos["total_cost"] * pos["w"])
    cump = np.cumsum(pos["w"]) / np.sum(pos["w"])
    out["eng_pareto"] = pd.DataFrame({"top_pct": [1, 5, 10, 20],
        "spend_share": [float(rnd(100 * cum.to_numpy()[np.argmax(cump.to_numpy() >= q)], 1)) for q in (.01, .05, .10, .20)]})
    out["cost_total_bil"] = float(rnd(np.nansum(tc * w) / 1e9, 1))
    out["cirr_cost_total_bil"] = float(rnd(np.nansum(pt["cirr_cost"].to_numpy(float) * w) / 1e9, 1))
    # x_cost_by_subgroup
    rows = []
    for gname, g in pt.groupby("grp"):
        v = g["total_cost"].to_numpy(float)
        ok = ~np.isnan(v)
        rows.append(dict(grp=gname, wt_pts=float(g["w"].sum()), cost_bil=float(rnd(np.nansum(v * g["w"]) / 1e9, 1)),
                         mean_cost_juta=float(rnd(_wmean(v, g["w"].to_numpy(float)) / 1e6, 3)),
                         median_cost_juta=float(rnd(np.median(v[ok]) / 1e6, 3))))
    sg = pd.DataFrame(rows)
    sg["pct_of_spend"] = rnd(100 * sg["cost_bil"] / sg["cost_bil"].sum(), 1)
    out["x_cost_by_subgroup"] = sg.sort_values("cost_bil", ascending=False, kind="stable").reset_index(drop=True)
    # x_lorenz_cost
    lor = pt[pt["total_cost"] > 0].sort_values("total_cost", kind="stable")
    cw = (lor["w"].cumsum() / lor["w"].sum()).to_numpy().copy()
    cc = ((lor["total_cost"] * lor["w"]).cumsum() / (lor["total_cost"] * lor["w"]).sum()).to_numpy().copy()
    cw[-1] = 1.0   # R sums in extended precision, so its last cumulative share is exactly 1; float64 can end a hair above
    cc[-1] = 1.0
    grid = np.round(np.arange(0, 51) * 0.02, 2)
    ii = np.searchsorted(cw, grid, side="right")
    ii[ii == 0] = 1
    out["x_lorenz_cost"] = pd.DataFrame({"pop_share": grid, "cost_share": np.round(cc[ii - 1], 4)})
    # x_concentration_index: only the spending row depends on the amount
    d2 = pt.assign(cost=pt["total_cost"].fillna(0.0))
    ci = frozen["x_concentration_index"].copy()
    ci.loc[ci["indicator"] == "Spending per patient", "concentration_index"] = _conc_index(d2, "cost")
    out["x_concentration_index"] = ci
    # the columns the engine's other profile tables carry for cost, replaced on the rows the engine kept
    age_band = pd.cut(pt["age"], AGE_BR, labels=AGE_LB)
    ap = frozen["x_age_profile"].copy()
    ap["cost_per_pt_juta"] = [float(rnd(_wmean(pt.loc[age_band == b, "total_cost"].to_numpy(float), pt.loc[age_band == b, "w"].to_numpy(float)) / 1e6, 3))
                              for b in ap["age_band"]]
    out["x_age_profile"] = ap
    if prov_member is not None:
        pm = pt[["pid"]].merge(prov_member, on="pid", how="left")["prov_member"].to_numpy()
        isl = frozen["eng_geo_prov"][["prov", "island"]].drop_duplicates().set_index("prov")["island"]
        island = pd.Series(pm).map(isl).fillna("Tidak diketahui").to_numpy()
        ip = frozen["x_island_profile"].copy()
        ip["cost_per_pt_juta"] = [float(rnd(_wmean(tc[island == k], w[island == k]) / 1e6, 3)) for k in ip["island"]]
        out["x_island_profile"] = ip
        pp = frozen["x_province_profile"].copy()
        pp["cost_per_pt_juta"] = [float(rnd(_wmean(tc[pm == k], w[pm == k]) / 1e6, 3)) for k in pp["prov"]]
        out["x_province_profile"] = pp
    return out


def decomposition(cost_year, frozen_dec):
    """x_cost_decomposition: the spending columns follow the cost-by-year table; people and contacts are the engine's."""
    cy = cost_year[["yr", "total_bil_idr", "mean_cost"]].astype(float)
    d = cy.merge(frozen_dec[["yr", "wt_pts", "wt_visits"]], on="yr")
    d["visits_per_patient"] = rnd(d["wt_visits"] / d["wt_pts"], 2)
    d["cost_per_visit_juta"] = rnd(d["total_bil_idr"] * 1e9 / d["wt_visits"] / 1e6, 3)
    d["cost_per_patient_juta"] = rnd(d["total_bil_idr"] * 1e9 / d["wt_pts"] / 1e6, 3)
    b = d[d["yr"] == 2015].iloc[0]
    d["idx_patients"] = rnd(100 * d["wt_pts"] / b["wt_pts"], 1)
    d["idx_visits_pp"] = rnd(100 * d["visits_per_patient"] / b["visits_per_patient"], 1)
    d["idx_cost_pv"] = rnd(100 * d["cost_per_visit_juta"] / b["cost_per_visit_juta"], 1)
    d["idx_total"] = rnd(100 * d["total_bil_idr"] / b["total_bil_idr"], 1)
    d["yr"] = d["yr"].astype(int)
    return d[list(frozen_dec.columns)]


def build(cl, pt, frozen, amount, prov_member=None):
    """Every cost table on the named amount column ('FKL47' or 'FKL48')."""
    m = universe(cl, amount)
    t = claim_tables(m)
    tc, cc = patient_costs(m, pt["pid"])
    p2 = pt.copy()
    p2["total_cost"] = tc
    p2["cirr_cost"] = cc
    t.update(patient_tables(p2, frozen, prov_member))
    t["x_cost_decomposition"] = decomposition(t["eng_cost_year"], frozen["x_cost_decomposition"])
    t["_pt"] = p2
    t["_universe_claims"] = len(m)
    t["_claims_with_amount"] = int(m["cost"].notna().sum())
    return t


# ---------------------------------------------------------------------------------------------------------------------
# Parity: the FKL47 run against the frozen tables of the engine (last printed digit allowed)
# ---------------------------------------------------------------------------------------------------------------------
TOL = {  # table: (key columns, {value column: absolute tolerance})
    "eng_cost_year": (["yr"], {"n_claims": 0, "total_bil_idr": 0.1001, "mean_cost": 1.001, "median_cost": 0.5}),
    "eng_cirr_cost_year": (["yr"], {"cirr_bil": 0.1001, "all_liver_bil": 0.1001, "n_cirr_claims": 0}),
    "eng_cost_setting": (["kategori"], {"n_claims": 0, "total_bil_idr": 0.01001, "mean_cost": 1.001}),
    "eng_cbg_top": (["cbg"], {"n_claims": 0, "total_bil_idr": 0.01001, "mean_cost": 1.001}),
    "eng_cirr_cost_per_adm": (["yr"], {"n_adm": 0, "mean_cost_per_adm": 1.001, "median_cost_per_adm": 0.5}),
    "eng_pareto": (["top_pct"], {"spend_share": 0.2}),
    "x_cost_by_subgroup": (["grp"], {"wt_pts": 0.01, "cost_bil": 0.1001, "mean_cost_juta": 0.0011, "median_cost_juta": 0.0011, "pct_of_spend": 0.1001}),
    "x_lorenz_cost": (["pop_share"], {"cost_share": 0.0002}),
    "x_concentration_index": (["indicator"], {"concentration_index": 0.0002}),
    "x_age_profile": (["age_band"], {"cost_per_pt_juta": 0.0011}),
    "x_island_profile": (["island"], {"cost_per_pt_juta": 0.0011}),
    "x_province_profile": (["prov"], {"cost_per_pt_juta": 0.0011}),
    "x_cost_decomposition": (["yr"], {"total_bil_idr": 0.1001, "mean_cost": 1.001, "cost_per_visit_juta": 0.0011,
                                      "cost_per_patient_juta": 0.0011, "idx_cost_pv": 0.1001, "idx_total": 0.1001}),
}


def parity(new, frozen):
    """Dict {table: True/False}. A table passes when it has the frozen table's rows and every checked column agrees within
    its tolerance (a missing value must be missing in both)."""
    res = {}
    for name, (keys, vals) in TOL.items():
        if name not in new or name not in frozen:
            continue
        a, b = new[name], frozen[name]
        mg = a.merge(b, on=keys, suffixes=("_n", "_o"))
        ok = len(mg) == len(b) == len(a)
        if ok:
            for v, tol in vals.items():
                x, y = mg[v + "_n"].astype(float), mg[v + "_o"].astype(float)
                ok &= bool(((x - y).abs() <= tol).where(~(x.isna() | y.isna()), x.isna() & y.isna()).all())
        res[name] = ok
    res["cost_total_bil"] = abs(new["cost_total_bil"] - float(frozen["_cost_total_bil"])) <= 0.1001
    res["cirr_cost_total_bil"] = abs(new["cirr_cost_total_bil"] - float(frozen["_cirr_cost_total_bil"])) <= 0.1001
    old = frozen["_pt"]
    a = new["_pt"][["pid", "total_cost", "cirr_cost"]].merge(old[["pid", "total_cost", "cirr_cost"]], on="pid", suffixes=("_n", "_o"))
    for c in ("total_cost", "cirr_cost"):
        x, y = a[c + "_n"], a[c + "_o"]
        res["patients_" + c] = bool(((x - y).abs() <= 0.5).where(~(x.isna() | y.isna()), x.isna() & y.isna()).all())
    return res
