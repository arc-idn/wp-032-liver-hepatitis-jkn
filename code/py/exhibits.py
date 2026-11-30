"""Exhibits of the liver and viral hepatitis paper (NCD-T-04): reads the aggregate tables of data/frozen/, rebuilds the cost
tables from the raw claim rows, and draws every figure and table of the paper as one function each (f_<name>, t_<name>).
Each table function writes the numbers it shows to outputs/tables/<name>.csv. Imported by report_liver_hepatitis_EN.qmd."""
import os, sys, json, math, io
import re as _re
from pathlib import Path
import importlib.util

ROOT = next((p for p in [Path.cwd(), *Path.cwd().parents] if (p / "data" / "frozen").is_dir() and (p / "py").is_dir()), None)
if ROOT is None:
    raise SystemExit("Render this file from inside the analysis folder of the liver paper (it holds data/, py/ and geo/).")
os.chdir(ROOT)
FROZEN = ROOT / "data" / "frozen" / "liver_jkn_aggregates"
RAW = ROOT / "data" / "raw"
GEO = ROOT / "geo"
OUT = ROOT / "outputs"
(OUT / "tables").mkdir(parents=True, exist_ok=True)

NEED = {"pandas": "pandas", "numpy": "numpy", "matplotlib": "matplotlib", "IPython": "ipython", "openpyxl": "openpyxl"}
_missing = [pip for mod, pip in NEED.items() if importlib.util.find_spec(mod) is None]
if _missing:
    raise SystemExit("Install first: pip install " + " ".join(_missing) + "  (versions in py/requirements.txt)")
sys.path.insert(0, str(ROOT / "py"))
import arc_mpl
import pandas as pd, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from IPython.display import SVG as _SVG, Markdown as _MD, display as _disp
from collections import defaultdict
arc_mpl.apply(code="NCD-T-04", max_width_in=9.0)

COST_OVERRIDE = {}      # filled by the cost step below with the tables rebuilt on the verified amount
P = defaultdict(str)    # titles of figures are carried by the captions of the paper, not drawn inside the figure
def box(*a, **k):
    return None

def D(name):
    if name in COST_OVERRIDE:
        return COST_OVERRIDE[name].copy()
    return pd.read_csv(FROZEN / f"{name}.csv")

PAL = arc_mpl.palette("NCD-T-04")
NAVY, BLUE, TEAL, AMBER, RED, GREEN = PAL["lead"], PAL["tint"], PAL["teal"], PAL["gold"], PAL["rust"], PAL["green"]
GREY, LGREY = PAL["grey"], "#cbd5e1"
SEQ = [NAVY, BLUE, TEAL, AMBER, GREEN, RED, GREY]
TABLES = {}

def _cell(v, prec, thousands):
    if v is None or (isinstance(v, float) and v != v):
        return "not shown"
    if isinstance(v, (bool, np.bool_)):
        return str(v)
    if isinstance(v, (float, np.floating)):
        return f"{v:,.{prec}f}"
    if isinstance(v, (int, np.integer)):
        return f"{v:,}" if thousands else str(v)
    return str(v).replace("|", "\\|").replace("\n", " ")

def tbl(df, note=None, unit="person", basis=None, prec=1, index=False, rename=None, name=None, cap=None):
    """Write the numbers of a table to outputs/tables/<name>.csv and show it as a pipe table (the caption, unit and source sit in the
    caption of the paper). Whole numbers of five or more digits get a thousands separator unless the column holds years."""
    d = df.rename(columns=rename) if rename else df
    d = d.reset_index() if index else d
    if name:
        key = name
        while key in TABLES:
            key += "_b"
        TABLES[key] = d
        d.to_csv(OUT / "tables" / f"{key}.csv", index=False)
    cols = list(d.columns)
    align, th = [], []
    for c in cols:
        s = d[c]
        isnum = pd.api.types.is_numeric_dtype(s) and not pd.api.types.is_bool_dtype(s)
        align.append("---:" if isnum else ":---")
        yearlike = isnum and s.dropna().between(1900, 2100).all()
        th.append(isnum and pd.api.types.is_integer_dtype(s) and not yearlike and s.abs().max() >= 10000)
    lines = ["| " + " | ".join(str(c).replace("|", "\\|") for c in cols) + " |", "|" + "|".join(align) + "|"]
    for row in d.itertuples(index=False):
        lines.append("| " + " | ".join(_cell(v, prec, th[i]) for i, v in enumerate(row)) + " |")
    _disp(_MD("\n".join(lines)))

def fig_caption(unit="person", basis=None, note=None):
    return None

def newfig(w=9, h=4.6):
    return plt.subplots(figsize=(w, h))

def zero_base(ax, vals):
    vals = [v for v in vals if v == v]
    ax.set_ylim(0, (max(vals) * 1.12) if vals else 1)

def thousands_x(ax):
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:,.0f}"))

_FIGN = [0]
def show(fig):
    """Draw the figure as an SVG for the caption below it. A figure with one titled panel loses that title (the caption carries it);
    panel titles of a multi-panel figure stay."""
    titled = [a for a in fig.axes if a.get_title() or a.get_title(loc="left") or a.get_title(loc="right")]
    if len(titled) <= 1:
        for a in titled:
            for loc in ("center", "left", "right"):
                a.set_title("", loc=loc)
    if getattr(fig, "_suptitle", None) is not None:
        fig._suptitle.set_text("")
    _FIGN[0] += 1
    plt.rcParams["svg.hashsalt"] = f"arcfig{_FIGN[0]}"
    fig.tight_layout()
    buf = io.StringIO()
    fig.savefig(buf, format="svg", bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)
    svg = buf.getvalue()
    svg = svg[svg.find("<svg"):]
    svg = _re.sub(r"<metadata>.*?</metadata>", "", svg, flags=_re.S)
    _disp(_SVG(data=svg))


# ---- the aggregate tables the exhibits and the number register read ---------------------------------------------
flow    = D("eng_cohort_flow").iloc[0]
strata  = D("eng_strata_patient")
prev    = D("eng_prev_year_total")
anchor  = D("anchor_results")
band    = D("x_specification_band")
deff    = D("x_design_effect")
dec     = D("x_cost_decomposition")
ci      = D("x_concentration_index")
segall  = D("eng_ses_gradient")
segcirr = D("eng_ses_gradient_cirr")
cost_y  = D("eng_cost_year")
sry     = D("x_served_rate_year")

N_MEMBER  = int(flow["member_cohort"]); N_RTL = int(flow["liver_dx_pts"])
N_CIRR    = int(flow["cirr_pts"]);      N_FKTP = int(flow["fktp_liver_pts"])
N_COHORT  = int(flow["analytic_cohort"])
WT_2024   = float(prev.loc[prev.yr == 2024, "wt_pts"].iloc[0])
SPEND_TOT = float(cost_y["total_bil_idr"].sum())
CFR_DEC   = float(D("eng_cfr_decomp")["cfr_pct"].iloc[0])
CIRR_RICH = float(segcirr.loc[segcirr.segmen == "PBPU (Mandiri)", "rate_per100k"].iloc[0])
CIRR_POOR = float(segcirr.loc[segcirr.segmen == "PBI APBD", "rate_per100k"].iloc[0])
CI_MON    = float(ci.loc[ci.indicator == "Three or more specialist visits", "concentration_index"].iloc[0])
CI_CIRR   = float(ci.loc[ci.indicator == "Any cirrhosis or hepatic failure", "concentration_index"].iloc[0])

# ---- cost on the verified amount ------------------------------------------------------------------------------------
# Puts every cost figure on the verified amount (FKL48). With the raw claim rows of R/00_extract.R in data/raw/, the cost tables
# are rebuilt by py/cost_fkl48.py: first on FKL47, which must give the engine's frozen tables back (parity), then on FKL48, and
# the FKL48 tables replace the frozen ones wherever D() is called. Without those rows the frozen tables (claimed amount, FKL47)
# stay and are labelled as such. Reads data/raw/livrtl_dx.csv.gz, data/raw/member_province.csv.gz, data/frozen/.../pt_frame.csv.gz
# and the frozen cost tables; writes outputs/tables/t-fkl48-changes.csv.
import cost_fkl48 as CF
RAW_CLAIMS = RAW / "livrtl_dx.csv.gz"
RAW_MEM = RAW / "member_province.csv.gz"
COST_OVERRIDE.clear()                                                      # frozen tables are read first
COST_READY = CF.has_cost_columns(RAW_CLAIMS) and RAW_MEM.exists()
PT = pd.read_csv(FROZEN / "pt_frame.csv.gz", dtype={"pid": str})
FZ = {n: D(n) for n in list(CF.TOL) + ["eng_geo_prov"]}                     # the engine's tables, claimed amount (FKL47)
FZ_PRIVATE = dict(FZ, _pt=PT, _cost_total_bil=float(np.nansum(PT["total_cost"] * PT["w"]) / 1e9),
                  _cirr_cost_total_bil=float(np.nansum(PT["cirr_cost"] * PT["w"]) / 1e9))
if COST_READY:
    CL = CF.read_claims(RAW_CLAIMS)
    PROV = pd.read_csv(RAW_MEM, dtype={"pid": str})
    CLAIMED = CF.build(CL, PT, FZ, "FKL47", PROV)
    PARITY = CF.parity(CLAIMED, FZ_PRIVATE)
    if CLAIMED["_universe_claims"] != CF.EXPECTED_CLAIMS_IN_UNIVERSE:
        PARITY["claims_in_universe"] = False
    if not all(PARITY.values()) and os.environ.get("ARC_PARITY") != "warn":
        raise SystemExit("Cost tables rebuilt on FKL47 do not match the engine's frozen tables: "
                         + ", ".join(k for k, v in PARITY.items() if not v))
    VERIFIED = CF.build(CL, PT, FZ, "FKL48", PROV)
    for k, v in VERIFIED.items():
        if isinstance(v, pd.DataFrame) and not k.startswith("_"):
            COST_OVERRIDE[k] = v
    COST_LABEL = "verified amount (FKL48)"
    COST_TOTAL_BIL, CIRR_TOTAL_BIL = VERIFIED["cost_total_bil"], VERIFIED["cirr_cost_total_bil"]
    N_AMOUNT_CLAIMS = (CLAIMED["_claims_with_amount"], VERIFIED["_claims_with_amount"])
else:
    CLAIMED = dict(FZ)
    PARITY = {}
    COST_LABEL = "claimed amount (FKL47), the verified amount is not yet extracted"
    COST_TOTAL_BIL, CIRR_TOTAL_BIL = FZ_PRIVATE["_cost_total_bil"], FZ_PRIVATE["_cirr_cost_total_bil"]
    N_AMOUNT_CLAIMS = (int(FZ["eng_cost_year"]["n_claims"].sum()),) * 2
AMT = COST_LABEL.split(",")[0]
# the objects the text and the exhibits read, now on the amount named in AMT
dec = D("x_cost_decomposition"); ci = D("x_concentration_index"); cost_y = D("eng_cost_year")
SPEND_TOT = float(cost_y["total_bil_idr"].sum())
CI_MON = float(ci.loc[ci.indicator == "Three or more specialist visits", "concentration_index"].iloc[0])
CI_CIRR = float(ci.loc[ci.indicator == "Any cirrhosis or hepatic failure", "concentration_index"].iloc[0])

# every changed cell, claimed against the amount now shown (one row per table, key and column), for the revision history
CHANGES = []
for _name, (_keys, _vals) in CF.TOL.items():
    _new, _old = D(_name), FZ[_name]
    _mg = _new.merge(_old, on=_keys, suffixes=("_new", "_claimed"))
    for _v in _vals:
        _a, _b = _mg[_v + "_new"].astype(float), _mg[_v + "_claimed"].astype(float)
        for _i in range(len(_mg)):
            if _a.iloc[_i] == _a.iloc[_i] and _b.iloc[_i] == _b.iloc[_i] and _a.iloc[_i] != _b.iloc[_i]:
                CHANGES.append({"table": _name, "key": " / ".join(str(_mg[k].iloc[_i]) for k in _keys), "column": _v,
                                "claimed_FKL47": _b.iloc[_i], "now_shown": _a.iloc[_i],
                                "change_pct": round(100 * (_a.iloc[_i] - _b.iloc[_i]) / _b.iloc[_i], 2) if _b.iloc[_i] else np.nan})
CHANGES = pd.DataFrame(CHANGES, columns=["table", "key", "column", "claimed_FKL47", "now_shown", "change_pct"])
CHANGES.to_csv(OUT / "tables" / "t-fkl48-changes.csv", index=False)

# ---- concentration indices with the weighted group mean (py/equity_fix.py) ---------------------------------------------------
if not COST_READY:
    raise SystemExit("Missing data/raw/livrtl_dx.csv.gz or member_province.csv.gz: the paper reads the raw referral claims (see README.md).")
import equity_fix as EQ
CI_PRINTED = pd.read_csv(FROZEN / "x_concentration_index.csv")                    # the engine's printed values (faulty group mean)
_m48 = CF.universe(CL, "FKL48")
CI_FRAME = EQ.patient_frame(VERIFIED["_pt"], _m48)
_chk = EQ.printed_check(EQ.patient_frame(CLAIMED["_pt"], CF.universe(CL, "FKL47")))      # the printed formula on the claimed amount must return the printed values
_pr = CI_PRINTED.set_index("indicator")["concentration_index"]
CI_PARITY = {k: abs(_chk[k] - _pr[k]) <= 0.0002 for k in _chk}
if not all(CI_PARITY.values()) and os.environ.get("ARC_PARITY") != "warn":
    raise SystemExit("The printed concentration indices are not reproduced from the patient frame and the raw claims: " + ", ".join(k for k, v in CI_PARITY.items() if not v))
CI_ROWS, CI_MULTI = EQ.corrected_table(CI_FRAME)
CI_NEW = pd.DataFrame({"indicator": list(CI_PRINTED["indicator"]),
                       "concentration_index": [CI_ROWS.get(k, float("nan")) for k in CI_PRINTED["indicator"]]})
COST_OVERRIDE["x_concentration_index"] = CI_NEW
ci = D("x_concentration_index")
CI_MON = float(ci.loc[ci.indicator == "Three or more specialist visits", "concentration_index"].iloc[0])
CI_CIRR = float(ci.loc[ci.indicator == "Any cirrhosis or hepatic failure", "concentration_index"].iloc[0])

# ---- province maps ---------------------------------------------------------------------------------------------------
# Map helper: reads the province boundaries (geo/id_prov.topo.json, geo/provinces.csv) and defines choropleth(), which the province maps below call. Draws nothing; writes nothing.
import csv as _csv
TOPO = GEO / "id_prov.topo.json"
PROVCSV = GEO / "provinces.csv"

def _load_prov_polys():
    t = json.load(open(TOPO))
    sc, tr = t["transform"]["scale"], t["transform"]["translate"]
    arcs = []
    for a in t["arcs"]:
        x = y = 0; pts = []
        for dx, dy in a:
            x += dx; y += dy
            pts.append((x * sc[0] + tr[0], y * sc[1] + tr[1]))
        arcs.append(pts)
    def ring(idxs):
        out = []
        for i in idxs:
            seg = arcs[~i][::-1] if i < 0 else arcs[i]
            out.extend(seg if not out else seg[1:])
        return out
    geoms = t["objects"]["provinces"]["geometries"]
    lut = {int(r["topojson_idx"]): (r["gis_code"], r["name"]) for r in _csv.DictReader(open(PROVCSV))}
    out = {}
    for i, g in enumerate(geoms):
        polys = g["arcs"] if g["type"] == "MultiPolygon" else [g["arcs"]]
        rings = [ring(r) for poly in polys for r in poly]
        code, name = lut.get(i, (None, None))
        if code is not None:
            out.setdefault(int(code), {"name": name, "rings": []})["rings"].extend(rings)
    return out

PROV_POLYS = _load_prov_polys()

def choropleth(values, title, label, cmap="YlGnBu"):
    from matplotlib.collections import PolyCollection
    import matplotlib.cm as cm
    from matplotlib.colors import Normalize
    vals = [v for v in values.values() if v == v]
    norm = Normalize(min(vals), max(vals)); mp = matplotlib.colors.LinearSegmentedColormap.from_list("arc_seq", PAL["seq"])   # centre ramp; the cmap argument is kept for the calls
    fig, ax = plt.subplots(figsize=(9.6, 4.4))
    polys, cols = [], []
    for code, geo in PROV_POLYS.items():
        v = values.get(code, float("nan"))
        c = mp(norm(v)) if v == v else "#e2e8f0"
        for r in geo["rings"]:
            if len(r) > 2:
                polys.append(r); cols.append(c)
    ax.add_collection(PolyCollection(polys, facecolors=cols, edgecolors="white", linewidths=0.3))
    ax.autoscale_view(); ax.set_aspect(1.0); ax.axis("off"); ax.grid(False)
    sm = cm.ScalarMappable(norm=norm, cmap=mp); sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, fraction=0.025, pad=0.01); cb.set_label(label, fontsize=9)
    ax.set_title(title)
    show(fig)

# ---- comorbidity (pillar G) ------------------------------------------------------------------------------------------
# Builds the comorbidity tables of pillar G (patients per condition, patients by number of conditions). From data/raw/livrtl_dx.csv.gz through py/comorbidity.py when R/00_extract.R has been run, otherwise from the frozen engine tables with the share taken over the referral-level cohort. Reads data/raw/livrtl_dx.csv.gz or eng_comorbid and eng_comorbid_count from data/frozen. Writes nothing.
import comorbidity as CM
cm0, cc0 = D("eng_comorbid"), D("eng_comorbid_count")
if (RAW / "livrtl_dx.csv.gz").exists():
    _flags = CM.patient_flags(pd.read_csv(RAW / "livrtl_dx.csv.gz", dtype={"pid": str}))
    assert len(_flags) == N_RTL, "the raw file must hold the referral-level cohort"
    cm_src, cc_src = CM.comorbid(_flags), CM.comorbid_count(_flags)
    # patients per condition must equal the engine's (same reading rules): only the share and the count change
    _same = cm0.set_index("komorbid")["n_pts"].reindex(cm_src["komorbid"]).to_numpy()
    assert (cm_src["n_pts"].to_numpy() == _same).all(), "raw rows disagree with the engine's condition counts"
else:
    cm_src = cm0.copy()
    cm_src["pct"] = np.round(100 * cm_src["n_pts"] / N_RTL, 1)      # edition 4: share over the referral-level cohort
    cc_src = cc0.copy()
COUNT_OK = CM.count_is_consistent(cc_src, cm_src)
_pct = dict(zip(cm_src["komorbid"], cm_src["pct"]))


# ---- labels and helpers shared by several exhibits ---------------------------------------------------------------------
LBL = {"any_cirr": "Cirrhosis or fibrosis", "any_hepfail": "Hepatic failure",
       "any_inp": "Admitted to hospital", "any_fktp": "Seen in primary care",
       "any_viral": "Viral hepatitis"}
SEGNM = {"PBI APBN": "Nationally subsidised", "PBI APBD": "Regionally subsidised",
         "PBPU (Mandiri)": "Self-paying informal", "PPU": "Formal-sector worker", "Bukan Pekerja": "Non-worker"}
TERM = {"(Intercept)": "Baseline odds", "age_c": "Per ten years of age",
        "sex_labPerempuan": "Female against male",
        "seg_labBukan Pekerja": "Non-worker against nationally subsidised",
        "seg_labPBI APBD": "Regionally subsidised against nationally subsidised",
        "seg_labPBPU (Mandiri)": "Self-paying informal against nationally subsidised",
        "seg_labPPU": "Formal worker against nationally subsidised",
        "islandJawa": "Java against Bali and Nusa Tenggara",
        "islandKalimantan": "Kalimantan against Bali and Nusa Tenggara",
        "islandMaluku-Papua": "Maluku and Papua against Bali and Nusa Tenggara",
        "islandSulawesi": "Sulawesi against Bali and Nusa Tenggara",
        "islandSumatera": "Sumatra against Bali and Nusa Tenggara",
        "islandTidak diketahui": "Island not resolvable"}

def model_tbl(name):
    m = D(name).copy()
    m["Term"] = m["term"].map(TERM).fillna(m["term"])
    m = m[~m["term"].isin(["islandTidak diketahui"])]
    m = m[["Term", "or", "lo", "hi", "p"]]
    m.columns = ["Term", "Odds ratio", "Lower bound", "Upper bound", "p value"]
    return m

def forest(name, title):
    mm = D(name)
    mm = mm[~mm["term"].isin(["(Intercept)", "islandTidak diketahui"])].copy()
    mm["lab"] = mm["term"].map(TERM).fillna(mm["term"])
    mm = mm.sort_values("or")
    fig, ax = newfig(9, 4.6)
    y = np.arange(len(mm))
    ax.hlines(y, mm["lo"], mm["hi"], color=GREY, lw=2)
    sig = (mm["lo"] > 1) | (mm["hi"] < 1)
    ax.scatter(mm["or"], y, s=44, color=[NAVY if s else LGREY for s in sig], zorder=3)
    ax.axvline(1, color="#334155", lw=1.2)
    ax.set_yticks(y); ax.set_yticklabels(mm["lab"], fontsize=8.5)
    ax.set_xscale("log"); ax.set_xlabel("odds ratio, log scale")
    ax.set_title(title)
    show(fig)


# ---- exhibits -------------------------------------------------------------------------------------------------------
def t_flow():
    global steps
    # Table in section 'Cohort construction': Cohort construction. Reads the objects built above. Writes outputs/tables/t-flow.csv.
    steps = pd.DataFrame({
        "Step": ["Sample members in the file",
                 "Members with any referral-level claim, 2015 to 2024",
                 "Members with a liver diagnosis at referral level",
                 "Members with a liver diagnosis in primary care",
                 "Members with a cirrhosis or hepatic-failure code",
                 "Analytic cohort, either route"],
        "People": [N_MEMBER, int(flow["any_fkrtl_claim"]), N_RTL, N_FKTP, N_CIRR, N_COHORT]})
    steps["Share of the member file, per cent"] = (100 * steps["People"] / N_MEMBER).round(3)
    tbl(steps, unit="person", basis="sample", prec=0,
        note="Counts are sample records, not projected, because a participant flow is a statement about the file.", name="t-flow", cap="Table F.1: Cohort construction")


def f_flow():
    global ax, b, bars, fig, lab, v, val
    # Figure in section 'Cohort construction': Liver disease is found at the hospital, not in primary care. Reads the objects built above.
    fig, ax = newfig(9, 4.0)
    lab = ["Member file", "Any referral claim", "Liver dx at referral", "Liver dx in primary care", "Analytic cohort"]
    val = [N_MEMBER, int(flow["any_fkrtl_claim"]), N_RTL, N_FKTP, N_COHORT]
    bars = ax.barh(range(len(lab))[::-1], val, color=[GREY, BLUE, NAVY, TEAL, AMBER], height=0.62)
    ax.set_yticks(range(len(lab))[::-1]); ax.set_yticklabels(lab)
    ax.set_xlabel("people in the sample"); thousands_x(ax)
    ax.set_xlim(0, max(val) * 1.15)
    for b, v in zip(bars, val):
        ax.text(v * 1.01, b.get_y() + b.get_height() / 2, f"{v:,.0f}", va="center", fontsize=9, color="#334155")
    ax.set_title("Liver disease is found at the hospital, not in primary care")
    show(fig)
    fig_caption(unit="person", basis="sample", note="Companion values in the table above.")


def t_carelevel():
    global cv
    # Table in section 'Cohort construction': Cohort construction. Reads eng_coverage from data/frozen. Writes outputs/tables/t-carelevel.csv.
    cv = D("eng_coverage").rename(columns={"grpc": "Care level reached", "wt": "Projected people",
                                           "raw": "Sample records", "pct": "Share, per cent"})
    cv["Care level reached"] = cv["Care level reached"].replace({
        "FKTP saja": "Primary care only", "FKTP + FKRTL": "Both primary and referral care",
        "FKRTL saja": "Referral care only"})
    tbl(cv.sort_values("Share, per cent", ascending=False), unit="person", basis="weighted", prec=1, name="t-carelevel", cap="Table F.2: Cohort construction (2)")


def t_band():
    global b
    # Table in section 'The band across diagnosis fields': The band across diagnosis fields. Reads the objects built above. Writes outputs/tables/t-band.csv.
    b = band.rename(columns={"specification": "Case definition", "patients": "People",
                             "claims": "Claims", "pct_of_adopted": "Share of the adopted definition, per cent"})
    tbl(b, unit="person", basis="sample", prec=1,
        note="Applied to the referral record only, so the counts are the referral-level cohort and not the analytic cohort.", name="t-band", cap="Table F.3: The band across diagnosis fields")


def f_band():
    global ax, bb, fig, i, v
    # Figure in section 'The band across diagnosis fields': Reading only the primary diagnosis would miss two thirds of liver patients. Reads the objects built above.
    fig, ax = newfig(9, 4.4)
    bb = band.sort_values("patients")
    ax.barh(range(len(bb)), bb["patients"],
            color=[NAVY if s.endswith("(adopted)") else BLUE for s in bb["specification"]], height=0.6)
    ax.set_yticks(range(len(bb)))
    ax.set_yticklabels([s.replace(" (adopted)", "") for s in bb["specification"]], fontsize=9)
    ax.set_xlabel("people identified at referral level"); thousands_x(ax)
    ax.set_xlim(0, bb["patients"].max() * 1.15)
    for i, v in enumerate(bb["patients"]):
        ax.text(v * 1.01, i, f"{v:,.0f}", va="center", fontsize=9, color="#334155")
    ax.set_title("Reading only the primary diagnosis would miss two thirds of liver patients")
    show(fig)
    fig_caption(unit="person", basis="sample")


def t_coverage():
    global cov
    # Table in section 'Which years each series may start': Which years each series may start. Reads x_field_coverage_year from data/frozen. Writes outputs/tables/t-coverage.csv.
    cov = D("x_field_coverage_year").rename(columns={
        "yr": "Year", "pct_fkl15a": "Entry diagnosis", "pct_fkl16": "Admission diagnosis",
        "pct_fkl17a": "Primary diagnosis", "pct_fkl18": "Discharge diagnosis",
        "pct_sdx": "Secondary diagnosis"})
    tbl(cov, unit="claim", basis="sample", prec=1,
        note="Per cent of referral claims in which the field is populated.", name="t-coverage", cap="Table F.4: Which years each series may start")


def f_coverage():
    global ax, c, col, cov2, fig, lab
    # Figure in section 'Which years each series may start': Two of the five diagnosis fields are empty in 2015 and 2016. Reads x_field_coverage_year from data/frozen.
    cov2 = D("x_field_coverage_year")
    fig, ax = newfig(9, 4.2)
    for c, lab, col in [("pct_fkl15a", "Entry diagnosis", NAVY), ("pct_fkl16", "Admission diagnosis", TEAL),
                        ("pct_fkl17a", "Primary diagnosis", AMBER), ("pct_sdx", "Secondary diagnosis", GREEN)]:
        ax.plot(cov2["yr"], cov2[c], marker="o", ms=4, lw=2, label=lab, color=col)
    ax.set_ylim(0, 108); ax.set_xlabel("year"); ax.set_ylabel("per cent of claims populated")
    ax.legend(ncols=4, fontsize=8.5, loc="lower center", bbox_to_anchor=(0.5, -0.30))
    ax.set_title("Two of the five diagnosis fields are empty in 2015 and 2016")
    show(fig)
    fig_caption(unit="claim", basis="sample", note="Companion values in the table above.")


def t_anchor():
    global a
    # Table in section 'Validation against the published sample statistics': Validation against the published sample statistics. Reads the objects built above. Writes outputs/tables/t-anchor.csv.
    a = anchor.copy()
    a["Set"] = np.where(a["gate"] == "in_gate", "Used to fix the specification", "Set aside before the run")
    tbl(a[["anchor_id", "Set", "table_no", "page", "characteristic", "level_label",
           "published_pct", "reproduced_pct", "pct_gap"]].rename(columns={
        "anchor_id": "Id", "table_no": "Published table", "page": "Page", "characteristic": "Characteristic",
        "level_label": "Level", "published_pct": "Published, per cent",
        "reproduced_pct": "Reproduced, per cent", "pct_gap": "Gap, percentage points"}),
        unit="published value", basis="weighted", prec=2,
        note="Source: BPJS Kesehatan, Buku Data Sampel BPJS Kesehatan Tahun 2015-2020, edition of 2021, tables 4, 5, 6, 10, 11 and 12.", name="t-anchor", cap="Table F.5: Validation against the published sample statistics")


def f_anchor():
    global a2, ax, fig, y
    # Figure in section 'Validation against the published sample statistics': Sixty-six published values against their reproductions, largest gap 0.01 points. Reads the objects built above.
    fig, ax = newfig(9, 5.0)
    a2 = anchor.sort_values("published_pct")
    y = np.arange(len(a2))
    ax.hlines(y, a2["published_pct"], a2["reproduced_pct"], color=LGREY, lw=1.4)
    ax.scatter(a2["published_pct"], y, s=26, color=NAVY, label="published", zorder=3)
    ax.scatter(a2["reproduced_pct"], y, s=18, color=AMBER, label="reproduced", zorder=4)
    ax.set_yticks([]); ax.set_xlabel("per cent"); ax.set_xscale("symlog", linthresh=0.1)
    ax.legend(loc="lower right")
    ax.set_title("Sixty-six published values against their reproductions, largest gap 0.01 points")
    show(fig)
    fig_caption(unit="published value", basis="weighted",
                note="One row per published value, ordered by size. The two markers coincide at this scale for every row.")


def t_deff():
    global d2
    # Table in section 'Weighting, uncertainty and the household design effect': Weighting, uncertainty and the household design effect. Reads the objects built above. Writes outputs/tables/t-deff.csv.
    d2 = deff.copy(); d2["Indicator"] = d2["indicator"].map(LBL)
    d2 = d2[["Indicator", "estimate_pct", "lo_pct", "hi_pct", "se_cluster", "se_weight_only", "deff", "n_clusters"]]
    d2.columns = ["Indicator", "Estimate, per cent", "Lower bound", "Upper bound",
                  "Clustered standard error", "Weight-only standard error", "Variance ratio", "Households"]
    tbl(d2, unit="person", basis="weighted", prec=3,
        note="Bounds are 95 per cent, linearised over households. A variance ratio below one means the weight-only interval is too wide, above one that it is too narrow.", name="t-deff", cap="Table F.6: Weighting, uncertainty and the household design effect")


def f_deff():
    global ax, dd, fig, i, v, y
    # Figure in section 'Weighting, uncertainty and the household design effect': Severe outcomes disperse across households, viral hepatitis clusters within them. Reads the objects built above.
    fig, ax = newfig(9, 4.0)
    dd = deff.copy(); dd["lab"] = dd["indicator"].map(LBL)
    y = np.arange(len(dd))
    ax.barh(y, dd["deff"], color=[TEAL if v < 1 else AMBER for v in dd["deff"]], height=0.55)
    ax.axvline(1, color=RED, lw=1.4, ls="--")
    ax.set_yticks(y); ax.set_yticklabels(dd["lab"], fontsize=9)
    ax.set_xlim(0, 1.3); ax.set_xlabel("clustered variance divided by weight-only variance")
    for i, v in enumerate(dd["deff"]):
        ax.text(v + 0.02, i, f"{v:.2f}", va="center", fontsize=9, color="#334155")
    ax.set_title("Severe outcomes disperse across households, viral hepatitis clusters within them")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_excluded():
    global ex
    # Table in section 'Codes held outside the case definition': Codes held outside the case definition. Reads eng_excluded_codes from data/frozen. Writes outputs/tables/t-excluded.csv.
    ex = D("eng_excluded_codes").rename(columns={
        "z225_carrier_pts": "Hepatitis carrier, Z22.5",
        "z861_history_pts": "Personal history of hepatitis, Z86.1"}).T.reset_index()
    ex.columns = ["Code group", "People"]
    tbl(ex, unit="person", basis="sample", prec=0,
        note="Held outside the case definition and reported in their own right.", name="t-excluded", cap="Table F.7: Codes held outside the case definition")


def t_papua_member():
    global pm
    # Table in section 'Province codes: an integrity check that fires': Province codes: an integrity check that fires. Reads province_code_integrity_member from data/frozen. Writes outputs/tables/t-papua-member.csv.
    pm = D("province_code_integrity_member").rename(columns={
        "member_year": "Sample edition", "w91": "Projected members, code 91", "w94": "Projected members, code 94",
        "n91": "Participants, code 91", "n94": "Participants, code 94",
        "share91": "Share coded 91, per cent", "transposed": "Transposed"})
    tbl(pm, unit="person", basis="both", prec=1,
        note="Code 91 is Papua Barat and code 94 is Papua. The 2017-2018 edition reverses their sizes.", name="t-papua-member", cap="Table F.8: Province codes: an integrity check that fires")


def f_papua():
    global a1, a2, ax_, fig, pc1, pc2
    # Figure in section 'Province codes: an integrity check that fires': Participant record, by edition. Reads province_code_integrity_claims, province_code_integrity_member from data/frozen.
    pc1 = D("province_code_integrity_member"); pc2 = D("province_code_integrity_claims")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 4.2))
    a1.bar(range(len(pc1)), pc1["share91"], color=[RED if t else NAVY for t in pc1["transposed"]], width=0.6)
    a1.set_xticks(range(len(pc1))); a1.set_xticklabels(pc1["member_year"], rotation=45, ha="right", fontsize=8)
    a1.axhline(50, color=GREY, lw=1.2, ls="--"); a1.set_ylim(0, 100)
    a1.set_ylabel("per cent of the two provinces coded 91"); a1.set_title("Participant record, by edition", fontsize=10.5)
    a2.bar(pc2["yr"], pc2["share91"], color=[RED if t else NAVY for t in pc2["transposed"]], width=0.66)
    a2.axhline(50, color=GREY, lw=1.2, ls="--"); a2.set_ylim(0, 100)
    a2.set_title("Visit record, by year", fontsize=10.5)
    for ax_ in (a1, a2):
        ax_.grid(axis="y", color="#e2e8f0"); ax_.set_axisbelow(True)
    fig.suptitle("Papua and Papua Barat are transposed in 2017 and 2018, and only there",
                 fontsize=11, fontweight="bold")
    show(fig)
    fig_caption(unit="record", basis="sample", note="Red bars are the transposed periods. Companion values in the tables above and below.")


def t_papua_claims():
    global pc
    # Table in section 'Province codes: an integrity check that fires': Province codes: an integrity check that fires. Reads province_code_integrity_claims from data/frozen. Writes outputs/tables/t-papua-claims.csv.
    pc = D("province_code_integrity_claims").rename(columns={
        "yr": "Visit year", "c91": "Claims coded 91", "c94": "Claims coded 94",
        "share91": "Share coded 91, per cent", "transposed": "Transposed"})
    tbl(pc, unit="claim", basis="sample", prec=1, name="t-papua-claims", cap="Table F.9: Province codes: an integrity check that fires (2)")


def t_table1():
    global t1
    # Table in section 'The cohort against the general insured population': The cohort against the general insured population. Reads eng_table1 from data/frozen. Writes outputs/tables/t-table1.csv.
    t1 = D("eng_table1").rename(columns={
        "char": "Characteristic", "level": "Level", "FKTP": "Primary care, per cent",
        "FKRTL": "Referral care, per cent", "Overall": "Whole cohort, per cent",
        "GeneralPop": "General insured population, per cent"})
    tbl(t1, unit="person", basis="weighted", prec=1,
        note="Columns are weighted shares within each population.", name="t-table1", cap="Table T.1: The cohort against the general insured population")


def t_table1n():
    global t1n
    # Table in section 'The cohort against the general insured population': The cohort against the general insured population. Reads eng_table1_n from data/frozen. Writes outputs/tables/t-table1n.csv.
    t1n = D("eng_table1_n").rename(columns={"kolom": "Column", "wt": "Projected people", "raw": "Sample records"})
    tbl(t1n, unit="person", basis="both", prec=0,
        note="The denominator behind each column of the table above.", name="t-table1n", cap="Table T.2: The cohort against the general insured population (2)")


def t_repr():
    global rp
    # Table in section 'Representation against the insured population': Representation against the insured population. Reads eng_repr_index from data/frozen. Writes outputs/tables/t-repr.csv.
    rp = D("eng_repr_index").rename(columns={
        "char": "Characteristic", "level": "Level", "Overall": "Served cohort, per cent",
        "GeneralPop": "Insured population, per cent", "repr": "Representation index"})
    tbl(rp, unit="person", basis="weighted", prec=2,
        note="Index above one means over-representation in liver care relative to membership size.", name="t-repr", cap="Table T.3: Representation against the insured population")


def f_repr():
    global ax, cols, fig, rp2, y
    # Figure in section 'Representation against the insured population': Nationally subsidised members appear in liver care at 0.61 of their membership share. Reads eng_repr_index from data/frozen.
    rp2 = D("eng_repr_index").sort_values("repr")
    fig, ax = newfig(9, 5.2)
    y = np.arange(len(rp2))
    cols = [RED if v < 0.8 else (GREEN if v > 1.2 else GREY) for v in rp2["repr"]]
    ax.hlines(y, 1, rp2["repr"], color=LGREY, lw=1.2)
    ax.scatter(rp2["repr"], y, s=42, color=cols, zorder=3)
    ax.axvline(1, color="#334155", lw=1.2)
    ax.set_yticks(y); ax.set_yticklabels(rp2["level"], fontsize=8.5)
    ax.set_xlim(0, max(2.0, rp2["repr"].max() * 1.1))
    ax.set_xlabel("served share divided by membership share")
    ax.set_title("Nationally subsidised members appear in liver care at 0.61 of their membership share")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_prev():
    global p1
    # Table in section 'Two denominators, one series': Two denominators, one series. Reads the objects built above. Writes outputs/tables/t-prev.csv.
    p1 = sry[["yr", "raw_pts", "wt_pts", "projected_members", "rate_fixed_frame", "rate_moving_frame"]].copy()
    p1.columns = ["Year", "Sample records", "Projected people served", "Projected members in the frame",
                  "Per 100,000, fixed 2024 base", "Per 100,000, base of the year"]
    tbl(p1, unit="person", basis="weighted", prec=1,
        note="The frame base is the sum of participant weights in the sample edition covering that year.", name="t-prev", cap="Table A.1: Two denominators, one series")


def f_prev():
    global ax, fig
    # Figure in section 'Two denominators, one series': On a moving membership base the served rate is flat until 2021. Reads the objects built above.
    fig, ax = newfig(9, 4.4)
    ax.plot(sry["yr"], sry["rate_fixed_frame"], marker="o", lw=2.2, color=NAVY, label="fixed 2024 membership base")
    ax.plot(sry["yr"], sry["rate_moving_frame"], marker="s", lw=2.2, color=AMBER, label="membership base of the year")
    zero_base(ax, list(sry["rate_moving_frame"]) + list(sry["rate_fixed_frame"]))
    ax.set_xlabel("year"); ax.set_ylabel("people served per 100,000 members"); ax.legend()
    ax.set_title("On a moving membership base the served rate is flat until 2021")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_inc():
    global inc
    # Table in section 'First contact each year': First contact each year. Reads eng_incidence from data/frozen. Writes outputs/tables/t-inc.csv.
    inc = D("eng_incidence").rename(columns={"yr": "Year", "wt_new": "Projected first contacts",
                                             "raw_new": "Sample records"})
    tbl(inc, unit="person", basis="weighted", prec=0,
        note="First recorded liver contact in the ten-year window. 2015 is excluded because everybody in that year is by construction a first contact.", name="t-inc", cap="Table A.2: First contact each year")


def f_inc():
    global ax, fig, ic2
    # Figure in section 'First contact each year': The flow of new liver patients dipped in 2020 and 2021 and has since exceeded 2019. Reads eng_incidence from data/frozen.
    ic2 = D("eng_incidence")
    fig, ax = newfig(9, 4.0)
    ax.bar(ic2["yr"], ic2["wt_new"] / 1e3, color=BLUE, width=0.66)
    zero_base(ax, list(ic2["wt_new"] / 1e3))
    ax.set_xlabel("year"); ax.set_ylabel("thousand first contacts, projected")
    ax.set_title("The flow of new liver patients dipped in 2020 and 2021 and has since exceeded 2019")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_hepcirr():
    global cr, hp
    # Table in section 'Viral hepatitis and cirrhosis move differently': Viral hepatitis and cirrhosis move differently. Reads eng_cirrhosis_prev_year, eng_hep_prev_year from data/frozen. Writes outputs/tables/t-hepcirr.csv.
    hp = D("eng_hep_prev_year").rename(columns={"yr": "Year", "raw_pts": "Viral hepatitis, sample",
                                                "wt_pts": "Viral hepatitis, projected"})
    cr = D("eng_cirrhosis_prev_year").rename(columns={"yr": "Year", "raw_pts": "Cirrhosis, sample",
                                                      "wt_pts": "Cirrhosis, projected"})
    tbl(hp.merge(cr, on="Year"), unit="person", basis="both", prec=0, name="t-hepcirr", cap="Table A.3: Viral hepatitis and cirrhosis move differently")


def f_hepcirr():
    global ax, c2, fig, h2
    # Figure in section 'Viral hepatitis and cirrhosis move differently': Viral hepatitis detection grew two and a half times, cirrhosis barely moved. Reads eng_cirrhosis_prev_year, eng_hep_prev_year from data/frozen.
    h2 = D("eng_hep_prev_year"); c2 = D("eng_cirrhosis_prev_year")
    fig, ax = newfig(9, 4.4)
    ax.plot(h2["yr"], h2["wt_pts"] / 1e3, marker="o", lw=2.2, color=TEAL, label="viral hepatitis")
    ax.plot(c2["yr"], c2["wt_pts"] / 1e3, marker="s", lw=2.2, color=RED, label="cirrhosis or fibrosis")
    zero_base(ax, list(h2["wt_pts"] / 1e3) + list(c2["wt_pts"] / 1e3))
    ax.set_xlabel("year"); ax.set_ylabel("thousand people, projected"); ax.legend()
    ax.set_title("Viral hepatitis detection grew two and a half times, cirrhosis barely moved")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_stable():
    global st
    # Table in section 'The stable cohort is too small to carry a trend': The stable cohort is too small to carry a trend. Reads eng_stable_prev from data/frozen. Writes outputs/tables/t-stable.csv.
    st = D("eng_stable_prev").rename(columns={"yr": "Year", "raw_pts": "Sample records",
                                              "wt_pts": "Projected people served"})
    tbl(st, unit="person", basis="both", prec=0,
        note="Members present in the sample from the first year. Sample counts below 110 in every year; not interpreted.", name="t-stable", cap="Table A.4: The stable cohort is too small to carry a trend")


def t_strata():
    global sx
    # Table in section 'What the burden is made of': What the burden is made of. Reads the objects built above. Writes outputs/tables/t-strata.csv.
    sx = strata.rename(columns={"grp": "Diagnostic group", "weighted": "Projected people",
                                "raw": "Sample records", "pct_w": "Share, per cent"})
    tbl(sx, unit="person", basis="weighted", prec=1,
        note="A patient is assigned to the most severe liver group they carry, so the groups are mutually exclusive.", name="t-strata", cap="Table A.5: What the burden is made of")


def f_strata():
    global ax, fig, i, ss, v
    # Figure in section 'What the burden is made of': One patient in six carries structurally advanced liver disease. Reads the objects built above.
    ss = strata.sort_values("pct_w")
    fig, ax = newfig(9, 3.8)
    ax.barh(range(len(ss)), ss["pct_w"], color=NAVY, height=0.6)
    ax.set_yticks(range(len(ss))); ax.set_yticklabels([g.split(" (")[0] for g in ss["grp"]], fontsize=9)
    ax.set_xlabel("per cent of the served population"); ax.set_xlim(0, ss["pct_w"].max() * 1.18)
    for i, v in enumerate(ss["pct_w"]):
        ax.text(v + 0.7, i, f"{v:.1f}", va="center", fontsize=9, color="#334155")
    ax.set_title("One patient in six carries structurally advanced liver disease")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_viral():
    global vs
    # Table in section 'Which virus': Which virus. Reads eng_viral_split from data/frozen. Writes outputs/tables/t-viral.csv.
    vs = D("eng_viral_split").rename(columns={"etiologi": "Aetiology", "raw_pts": "Sample records",
                                              "wt_pts": "Projected people", "pct": "Share, per cent"})
    vs["Aetiology"] = vs["Aetiology"].replace({
        "Hepatitis B (HBV)": "Hepatitis B", "Hepatitis C (HCV)": "Hepatitis C",
        "Virus tak dispesifikasi (B18/B19)": "Virus not specified, B18 or B19",
        "Hepatitis A (akut)": "Hepatitis A, acute", "HBV + HCV": "Both B and C"})
    tbl(vs, unit="person", basis="weighted", prec=1,
        note="Aetiology is read from the four-character code where present. Almost a third of viral hepatitis is recorded without one.", name="t-viral", cap="Table A.6: Which virus")


def f_viral():
    global NM, ax, fig, i, v, v2
    # Figure in section 'Which virus': Almost a third of viral hepatitis is recorded without saying which virus. Reads eng_viral_split from data/frozen.
    v2 = D("eng_viral_split").sort_values("pct")
    fig, ax = newfig(9, 3.8)
    NM = {"Hepatitis B (HBV)": "Hepatitis B", "Hepatitis C (HCV)": "Hepatitis C",
          "Virus tak dispesifikasi (B18/B19)": "Not specified", "Hepatitis A (akut)": "Hepatitis A",
          "HBV + HCV": "Both B and C"}
    ax.barh(range(len(v2)), v2["pct"], color=[AMBER if x.startswith("Virus tak") else NAVY for x in v2["etiologi"]], height=0.6)
    ax.set_yticks(range(len(v2))); ax.set_yticklabels([NM.get(x, x) for x in v2["etiologi"]], fontsize=9)
    ax.set_xlabel("per cent of viral hepatitis patients"); ax.set_xlim(0, v2["pct"].max() * 1.18)
    for i, v in enumerate(v2["pct"]):
        ax.text(v + 1, i, f"{v:.1f}", va="center", fontsize=9, color="#334155")
    ax.set_title("Almost a third of viral hepatitis is recorded without saying which virus")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_hbvhcv():
    global hh
    # Table in section 'The recorded B to C ratio over time': The recorded B to C ratio over time. Reads eng_hbv_hcv_year from data/frozen. Writes outputs/tables/t-hbvhcv.csv.
    hh = D("eng_hbv_hcv_year").rename(columns={"yr": "Year", "raw_hbv": "Hepatitis B, sample records",
                                               "raw_hcv": "Hepatitis C, sample records"})
    hh["Ratio, B to C"] = (hh["Hepatitis B, sample records"] / hh["Hepatitis C, sample records"]).round(1)
    tbl(hh, unit="person", basis="sample", prec=1,
        note="Counted on the four-character code, so both columns exclude the unspecified group.", name="t-hbvhcv", cap="Table A.7: The recorded B to C ratio over time")


def t_agesex():
    global asx
    # Table in section 'The age and sex structure of served patients': The age and sex structure of served patients. Reads x_age_sex from data/frozen. Writes outputs/tables/t-agesex.csv.
    asx = D("x_age_sex").rename(columns={"age_band": "Age band", "sex_lab": "Sex",
                                         "wt_pts": "Projected people", "pct_within_band": "Share of the band, per cent",
                                         "pct_all": "Share of all served, per cent"})
    asx["Sex"] = asx["Sex"].map({"Laki-laki": "Male", "Perempuan": "Female"})
    tbl(asx, unit="person", basis="weighted", prec=2, name="t-agesex", cap="Table A.8: The age and sex structure of served patients")


def f_pyramid():
    global a3, ax, bands, f, fig, lim, m, y
    # Figure in section 'The age and sex structure of served patients': Men outnumber women in every band until 75. Reads x_age_sex from data/frozen.
    a3 = D("x_age_sex")
    bands = list(dict.fromkeys(a3["age_band"]))
    m = [a3[(a3.age_band == b) & (a3.sex_lab == "Laki-laki")]["wt_pts"].sum() / 1e3 for b in bands]
    f = [a3[(a3.age_band == b) & (a3.sex_lab == "Perempuan")]["wt_pts"].sum() / 1e3 for b in bands]
    fig, ax = newfig(9, 4.6)
    y = np.arange(len(bands))
    ax.barh(y, [-v for v in m], color=BLUE, height=0.7, label="male")
    ax.barh(y, f, color=AMBER, height=0.7, label="female")
    ax.set_yticks(y); ax.set_yticklabels(bands)
    lim = max(max(m), max(f)) * 1.15
    ax.set_xlim(-lim, lim)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{abs(v):,.0f}"))
    ax.set_xlabel("thousand people served, projected"); ax.legend(loc="lower right")
    ax.axvline(0, color="#334155", lw=1)
    ax.set_title("Men outnumber women in every band until 75")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_fmratio():
    global fm
    # Table in section 'The female to male ratio by age': The female to male ratio by age. Reads x_age_sex_ratio from data/frozen. Writes outputs/tables/t-fmratio.csv.
    fm = D("x_age_sex_ratio").rename(columns={"age_band": "Age band", "Laki-laki": "Male, projected",
                                              "Perempuan": "Female, projected", "fm_ratio": "Female to male ratio"})
    tbl(fm, unit="person", basis="weighted", prec=2,
        note="A ratio below one means more men than women are served in that band.", name="t-fmratio", cap="Table A.9: The female to male ratio by age")


def t_agerate():
    global ar
    # Table in section 'The served rate against the insured population': The served rate against the insured population. Reads x_served_rate_by_age from data/frozen. Writes outputs/tables/t-agerate.csv.
    ar = D("x_served_rate_by_age").rename(columns={"band4": "Age band", "liver_wt": "Projected people served",
                                                   "gp_wt": "Projected members in the band",
                                                   "rate_per100k": "Served per 100,000"})
    tbl(ar.sort_values("Served per 100,000", ascending=False), unit="person", basis="weighted", prec=1,
        note="Denominator is the general insured population of the sample, distributed across bands by its own weighted age structure.", name="t-agerate", cap="Table A.10: The served rate against the insured population")


def f_agerate():
    global a4, ax, fig, i, v
    # Figure in section 'The served rate against the insured population': The served rate peaks at 40 to 59 and falls after 60. Reads x_served_rate_by_age from data/frozen.
    a4 = D("x_served_rate_by_age").set_index("band4").loc[["<18", "18-39", "40-59", ">=60"]].reset_index()
    fig, ax = newfig(9, 4.0)
    ax.bar(a4["band4"], a4["rate_per100k"], color=[LGREY, BLUE, NAVY, AMBER], width=0.6)
    zero_base(ax, list(a4["rate_per100k"]))
    ax.set_xlabel("age band"); ax.set_ylabel("people served per 100,000 members")
    for i, v in enumerate(a4["rate_per100k"]):
        ax.text(i, v * 1.02, f"{v:,.0f}", ha="center", fontsize=9.5, color="#334155")
    ax.set_title("The served rate peaks at 40 to 59 and falls after 60")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_ageprofile():
    global ap
    # Table in section 'Severity and cost across the life course': Severity and cost across the life course. Reads x_age_profile from data/frozen. Writes outputs/tables/t-ageprofile.csv.
    ap = D("x_age_profile").rename(columns={"age_band": "Age band", "wt_pts": "Projected people",
                                            "pct_cirr": "With cirrhosis, per cent", "pct_inp": "Admitted, per cent",
                                            "pct_died": "Died in follow-up, per cent",
                                            "cost_per_pt_juta": "Spending per patient, million rupiah"})
    tbl(ap, unit="person", basis="weighted", prec=2, note=f"Ten-year totals within each band. Spending is the {AMT}.", name="t-ageprofile", cap="Table A.11: Severity and cost across the life course")


def f_ageprofile():
    global ag, ax, ax2, fig, h1, h2, l1, l2
    # Figure in section 'Severity and cost across the life course': Cirrhosis and death both rise monotonically with age. Reads x_age_profile from data/frozen.
    ag = D("x_age_profile")
    fig, ax = newfig(9, 4.4)
    ax.bar(ag["age_band"], ag["pct_cirr"], color=NAVY, width=0.6, label="with cirrhosis")
    zero_base(ax, list(ag["pct_cirr"]))
    ax.set_xlabel("age band"); ax.set_ylabel("per cent of served patients with cirrhosis")
    ax2 = ax.twinx()
    ax2.plot(ag["age_band"], ag["pct_died"], marker="o", lw=2.2, color=RED, label="died in follow-up")
    ax2.set_ylim(0, ag["pct_died"].max() * 1.15); ax2.set_ylabel("per cent who died"); ax2.grid(False)
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left")
    ax.set_title("Cirrhosis and death both rise monotonically with age")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_fktpdx():
    global fd
    # Table in section 'The small primary-care footprint': The small primary-care footprint. Reads eng_fktp_dx from data/frozen. Writes outputs/tables/t-fktpdx.csv.
    fd = D("eng_fktp_dx").rename(columns={"grp": "Diagnostic group", "raw": "Sample records", "wt": "Projected contacts"})
    fd["Diagnostic group"] = [g.split(" (")[0] for g in fd["Diagnostic group"]]
    fd["Share, per cent"] = (100 * fd["Projected contacts"] / fd["Projected contacts"].sum()).round(1)
    tbl(fd[["Diagnostic group", "Sample records", "Projected contacts", "Share, per cent"]],
        unit="primary-care contact", basis="weighted", prec=1, name="t-fktpdx", cap="Table B.1: The small primary-care footprint")


def f_fktpdx():
    global ax, fig, fx, i, v
    # Figure in section 'The small primary-care footprint': Primary care labels hepatitis; the hospital manages cirrhosis. Reads eng_fktp_dx from data/frozen.
    fx = D("eng_fktp_dx").copy()
    fx["share"] = 100 * fx["wt"] / fx["wt"].sum()
    fx = fx.sort_values("share")
    fig, ax = newfig(9, 3.6)
    ax.barh(range(len(fx)), fx["share"], color=TEAL, height=0.6)
    ax.set_yticks(range(len(fx))); ax.set_yticklabels([g.split(" (")[0] for g in fx["grp"]], fontsize=9)
    ax.set_xlabel("per cent of projected primary-care liver contacts"); ax.set_xlim(0, fx["share"].max() * 1.18)
    for i, v in enumerate(fx["share"]):
        ax.text(v + 1.2, i, f"{v:.1f}", va="center", fontsize=9, color="#334155")
    ax.set_title("Primary care labels hepatitis; the hospital manages cirrhosis")
    show(fig)
    fig_caption(unit="primary-care contact", basis="weighted", note="Companion values in the table above.")


def t_fktpyear():
    global fy
    # Table in section 'The small primary-care footprint': The small primary-care footprint. Reads eng_fktp_year from data/frozen. Writes outputs/tables/t-fktpyear.csv.
    fy = D("eng_fktp_year").rename(columns={"yr": "Year", "raw": "Sample records", "wt": "Projected contacts"})
    tbl(fy, unit="primary-care contact", basis="weighted", prec=0, name="t-fktpyear", cap="Table B.2: The small primary-care footprint (2)")


def f_fktpyear():
    global ax, fig, fy2
    # Figure in section 'The small primary-care footprint': Primary-care liver contacts quadrupled but from a very low base. Reads eng_fktp_year from data/frozen.
    fy2 = D("eng_fktp_year")
    fig, ax = newfig(9, 4.0)
    ax.bar(fy2["yr"], fy2["wt"] / 1e3, color=TEAL, width=0.68)
    zero_base(ax, list(fy2["wt"] / 1e3))
    ax.set_xlabel("year"); ax.set_ylabel("thousand contacts, projected")
    ax.set_title("Primary-care liver contacts quadrupled but from a very low base")
    show(fig)
    fig_caption(unit="primary-care contact", basis="weighted", note="Companion values in the table above.")


def t_visits():
    global vp
    # Table in section 'How much care each patient receives': How much care each patient receives. Reads x_visits_per_patient from data/frozen. Writes outputs/tables/t-visits.csv.
    vp = D("x_visits_per_patient").rename(columns={"vb": "Contacts in ten years", "wt_pts": "Projected people",
                                                   "pct": "Share, per cent"})
    tbl(vp, unit="person", basis="weighted", prec=1, name="t-visits", cap="Table B.3: How much care each patient receives")


def f_visits():
    global ax, fig, i, v, vp2
    # Figure in section 'How much care each patient receives': More than half of all liver patients are seen once and never return. Reads x_visits_per_patient from data/frozen.
    vp2 = D("x_visits_per_patient")
    fig, ax = newfig(9, 3.9)
    ax.bar(vp2["vb"], vp2["pct"], color=NAVY, width=0.64)
    zero_base(ax, list(vp2["pct"]))
    ax.set_xlabel("liver contacts in ten years"); ax.set_ylabel("per cent of served population")
    for i, v in enumerate(vp2["pct"]):
        ax.text(i, v + 1.0, f"{v:.1f}", ha="center", fontsize=9.5, color="#334155")
    ax.set_title("More than half of all liver patients are seen once and never return")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_visitsgrp():
    global vg
    # Table in section 'How much care each patient receives': How much care each patient receives. Reads x_visits_by_subgroup from data/frozen. Writes outputs/tables/t-visitsgrp.csv.
    vg = D("x_visits_by_subgroup").rename(columns={"grp": "Diagnostic group", "n_pts": "Sample records",
                                                   "mean_visits": "Mean contacts", "median_visits": "Median contacts",
                                                   "p90_visits": "Ninetieth percentile"})
    vg["Diagnostic group"] = [g.split(" (")[0] for g in vg["Diagnostic group"]]
    tbl(vg.sort_values("Mean contacts", ascending=False), unit="person", basis="both", prec=2,
        note="Mean is weighted, median and percentile are on sample records.", name="t-visitsgrp", cap="Table B.4: How much care each patient receives (2)")


def t_setting():
    global ss
    # Table in section 'Outpatient and inpatient': Outpatient and inpatient. Reads eng_setting_split from data/frozen. Writes outputs/tables/t-setting.csv.
    ss = D("eng_setting_split").rename(columns={"setting": "Setting", "raw": "Claims, sample", "wt": "Claims, projected"})
    ss["Setting"] = ss["Setting"].replace({"Rawat Jalan (RJTL)": "Outpatient referral care",
                                           "Rawat Inap (RITL)": "Inpatient referral care"})
    ss["Share of claims, per cent"] = (100 * ss["Claims, sample"] / ss["Claims, sample"].sum()).round(2)
    tbl(ss, unit="claim", basis="both", prec=2, name="t-setting", cap="Table C.1: Outpatient and inpatient")


def t_util():
    global piv, uy
    # Table in section 'Outpatient and inpatient': Outpatient and inpatient. Reads eng_util_year from data/frozen. Writes outputs/tables/t-util.csv.
    uy = D("eng_util_year")
    piv = uy.pivot_table(index="yr", columns="level", values="wt_visits", aggfunc="sum").fillna(0)
    piv.columns = [c.replace("FKRTL Rawat Inap", "Referral inpatient").replace("FKRTL Rawat Jalan", "Referral outpatient").replace("FKTP (Primer)", "Primary care") for c in piv.columns]
    tbl(piv.round(0).reset_index().rename(columns={"yr": "Year"}), unit="contact", basis="weighted", prec=0,
        note="Projected liver contacts by level of care and year.", name="t-util", cap="Table C.2: Outpatient and inpatient (2)")


def f_util():
    global ax, c, col, fig, lab, p2
    # Figure in section 'Outpatient and inpatient': Referral outpatient care grew fastest; admissions grew too. Reads eng_util_year from data/frozen.
    p2 = D("eng_util_year").pivot_table(index="yr", columns="level", values="wt_visits", aggfunc="sum").fillna(0)
    fig, ax = newfig(9, 4.4)
    for c, (col, lab) in {"FKTP (Primer)": (TEAL, "primary care"),
                          "FKRTL Rawat Jalan": (NAVY, "referral outpatient"),
                          "FKRTL Rawat Inap": (AMBER, "referral inpatient")}.items():
        if c in p2.columns:
            ax.plot(p2.index, p2[c] / 1e3, marker="o", lw=2.2, color=col, label=lab)
    zero_base(ax, [v / 1e3 for c in p2.columns for v in p2[c]])
    ax.set_xlabel("year"); ax.set_ylabel("thousand contacts, projected"); ax.legend()
    ax.set_title("Referral outpatient care grew fastest; admissions grew too")
    show(fig)
    fig_caption(unit="contact", basis="weighted", note="Companion values in the table above.")


def t_losgrp():
    global lg
    # Table in section 'Length of stay': Length of stay. Reads eng_los from data/frozen. Writes outputs/tables/t-losgrp.csv.
    lg = D("eng_los").copy()
    lg["Diagnostic group"] = [g.split(" (")[0] for g in lg["grp"]]
    lg = lg[["Diagnostic group", "n_inp", "mean_los", "median_los", "q1", "q3"]]
    lg.columns = ["Diagnostic group", "Admissions, sample", "Mean stay, days", "Median stay, days",
                  "First quartile", "Third quartile"]
    tbl(lg, unit="admission", basis="sample", prec=1, name="t-losgrp", cap="Table C.3: Length of stay")


def t_losclass():
    global lc
    # Table in section 'Length of stay': Length of stay. Reads eng_los_class from data/frozen. Writes outputs/tables/t-losclass.csv.
    lc = D("eng_los_class").rename(columns={"kelas_rs": "Hospital class", "n_inp": "Admissions, sample",
                                            "mean_los": "Mean stay, days", "median_los": "Median stay, days"})
    lc["Hospital class"] = lc["Hospital class"].replace({
        "RS Kelas A": "Class A", "RS Kelas B": "Class B", "RS Kelas C": "Class C",
        "RS Kelas D": "Class D", "RS Khusus/Lain": "Specialist or other"})
    tbl(lc, unit="admission", basis="sample", prec=1, name="t-losclass", cap="Table C.4: Length of stay (2)")


def f_losclass():
    global ax, fig, i, lab, lc2, order, v
    # Figure in section 'Length of stay': A class A hospital keeps a liver patient twice as long as a class D one. Reads eng_los_class from data/frozen.
    order = ["RS Kelas D", "RS Kelas C", "RS Kelas B", "RS Kelas A", "RS Khusus/Lain"]
    lab = ["Class D", "Class C", "Class B", "Class A", "Specialist or other"]
    lc2 = D("eng_los_class").set_index("kelas_rs").loc[order].reset_index()
    fig, ax = newfig(9, 4.0)
    ax.bar(lab, lc2["mean_los"], color=[LGREY, BLUE, NAVY, AMBER, RED], width=0.62)
    zero_base(ax, list(lc2["mean_los"]))
    ax.set_xlabel("hospital class"); ax.set_ylabel("mean length of stay, days")
    for i, v in enumerate(lc2["mean_los"]):
        ax.text(i, v + 0.15, f"{v:.1f}", ha="center", fontsize=9.5, color="#334155")
    ax.set_title("A class A hospital keeps a liver patient twice as long as a class D one")
    show(fig)
    fig_caption(unit="admission", basis="sample", note="Companion values in the table above.")


def t_decomplos():
    global dl
    # Table in section 'Length of stay': Length of stay. Reads eng_decomp_los from data/frozen. Writes outputs/tables/t-decomplos.csv.
    dl = D("eng_decomp_los").rename(columns={"n_inp": "Admissions for decompensated disease",
                                             "mean_los": "Mean stay, days", "median_los": "Median stay, days",
                                             "p90_los": "Ninetieth percentile, days"})
    tbl(dl, unit="admission", basis="sample", prec=1, name="t-decomplos", cap="Table C.5: Length of stay (3)")


def t_ownership():
    global ow
    # Table in section 'Who provides the care': Who provides the care. Reads eng_ownership from data/frozen. Writes outputs/tables/t-ownership.csv.
    ow = D("eng_ownership").rename(columns={"owner": "Ownership", "raw": "Claims, sample", "wt": "Claims, projected"})
    ow["Ownership"] = ow["Ownership"].replace({"Swasta": "Private", "Publik": "Public", "Lainnya": "Other"})
    ow["Share, per cent"] = (100 * ow["Claims, sample"] / ow["Claims, sample"].sum()).round(2)
    tbl(ow, unit="claim", basis="both", prec=2, name="t-ownership", cap="Table C.6: Who provides the care")


def t_refrate():
    global rr
    # Table in section 'The primary-care gate': The primary-care gate. Reads eng_referral_rate_year from data/frozen. Writes outputs/tables/t-refrate.csv.
    rr = D("eng_referral_rate_year").rename(columns={"yr": "Year", "pct_via_fktp": "Linked to a primary-care visit, per cent"})
    tbl(rr, unit="referral claim", basis="sample", prec=1,
        note="The first three years reflect the link field being unpopulated, not the absence of referral.", name="t-refrate", cap="Table D.1: The primary-care gate")


def f_refrate():
    global ax, fig, rr2
    # Figure in section 'The primary-care gate': From 2019 only about three liver referrals in five carry a primary-care link. Reads eng_referral_rate_year from data/frozen.
    rr2 = D("eng_referral_rate_year")
    fig, ax = newfig(9, 4.0)
    ax.bar(rr2["yr"], rr2["pct_via_fktp"], color=[LGREY if y <= 2017 else NAVY for y in rr2["yr"]], width=0.68)
    ax.set_ylim(0, 100); ax.set_xlabel("year"); ax.set_ylabel("per cent of referral claims linked")
    ax.set_title("From 2019 only about three liver referrals in five carry a primary-care link")
    show(fig)
    fig_caption(unit="referral claim", basis="sample", note="Grey years are not interpretable. Companion values in the table above.")


def t_referrer():
    global rt
    # Table in section 'Who refers': Who refers. Reads eng_referrer_type from data/frozen. Writes outputs/tables/t-referrer.csv.
    rt = D("eng_referrer_type").rename(columns={"perujuk": "Referring facility", "raw": "Claims, sample", "pct": "Share, per cent"})
    rt["Referring facility"] = rt["Referring facility"].replace({
        "Puskesmas": "Primary health centre", "Klinik Pratama": "Primary clinic", "Rumah Sakit": "Hospital",
        "Dokter Umum": "General practitioner", "Klinik Utama": "Specialist clinic", "Dokter Gigi": "Dentist",
        "Apotik": "Pharmacy", "Laboratorium": "Laboratory", "Lainnya": "Other"})
    rt = rt.groupby("Referring facility", as_index=False).agg({"Claims, sample": "sum", "Share, per cent": "sum"})
    tbl(rt.sort_values("Claims, sample", ascending=False), unit="referral claim", basis="sample", prec=1, name="t-referrer", cap="Table D.2: Who refers")


def f_referrer():
    global NAMES, ax, fig, i, rf, v
    # Figure in section 'Who refers': Hospitals refer more liver patients than public health centres do. Reads eng_referrer_type from data/frozen.
    rf = D("eng_referrer_type"); rf = rf[rf["pct"] > 0].sort_values("pct")
    NAMES = {"Puskesmas": "Primary health centre", "Klinik Pratama": "Primary clinic", "Rumah Sakit": "Hospital",
             "Dokter Umum": "General practitioner", "Klinik Utama": "Specialist clinic", "Dokter Gigi": "Dentist",
             "Apotik": "Pharmacy", "Laboratorium": "Laboratory", "Lainnya": "Other"}
    fig, ax = newfig(9, 4.0)
    ax.barh(range(len(rf)), rf["pct"], color=[NAVY if v > 14 else LGREY for v in rf["pct"]], height=0.6)
    ax.set_yticks(range(len(rf))); ax.set_yticklabels([NAMES.get(x, x) for x in rf["perujuk"]], fontsize=9)
    ax.set_xlabel("per cent of referral claims"); ax.set_xlim(0, rf["pct"].max() * 1.18)
    for i, v in enumerate(rf["pct"]):
        ax.text(v + 0.4, i, f"{v:.1f}", va="center", fontsize=9, color="#334155")
    ax.set_title("Hospitals refer more liver patients than public health centres do")
    show(fig)
    fig_caption(unit="referral claim", basis="sample", note="Companion values in the table above.")


def t_refgeo():
    global rg, rgt
    # Table in section 'Distance and the emergency door': Distance and the emergency door. Reads eng_referral_geo from data/frozen. Writes outputs/tables/t-refgeo.csv.
    rg = D("eng_referral_geo")
    rgt = pd.DataFrame({
        "Referral geography": ["Within the patient's district", "Across a district boundary", "Across a province boundary"],
        "Events": [int(rg["same_kab"].iloc[0]), int(rg["cross_kab"].iloc[0]), int(rg["cross_prov"].iloc[0])]})
    rgt["Share, per cent"] = (100 * rgt["Events"] / int(rg["tot"].iloc[0])).round(2)
    tbl(rgt, unit="referral event", basis="sample", prec=2,
        note=f"Total resolvable referral events {int(rg['tot'].iloc[0]):,}.", name="t-refgeo", cap="Table D.3: Distance and the emergency door")


def t_emerg():
    global em
    # Table in section 'Distance and the emergency door': Distance and the emergency door. Reads eng_emergency_year from data/frozen. Writes outputs/tables/t-emerg.csv.
    em = D("eng_emergency_year").rename(columns={"yr": "Year", "raw_igd": "Emergency claims, sample",
                                                 "tot_fkrtl": "All referral claims, sample",
                                                 "wt_igd": "Emergency, projected", "pct_igd": "Emergency, per cent"})
    tbl(em, unit="referral claim", basis="both", prec=1, name="t-emerg", cap="Table D.4: Distance and the emergency door (2)")


def f_emerg():
    global ax, em2, fig
    # Figure in section 'Distance and the emergency door': Emergency entry fell from 2.1 to 0.5 per cent as outpatient volume grew. Reads eng_emergency_year from data/frozen.
    em2 = D("eng_emergency_year")
    fig, ax = newfig(9, 4.0)
    ax.plot(em2["yr"], em2["pct_igd"], marker="o", lw=2.2, color=RED)
    zero_base(ax, list(em2["pct_igd"]))
    ax.set_xlabel("year"); ax.set_ylabel("per cent of referral claims entering through emergency")
    ax.set_title("Emergency entry fell from 2.1 to 0.5 per cent as outpatient volume grew")
    show(fig)
    fig_caption(unit="referral claim", basis="sample", note="Companion values in the table above.")


def t_mfgeo():
    global mg
    # Table in section 'Where members are registered': Where members are registered. Reads eng_mf_geo from data/frozen. Writes outputs/tables/t-mfgeo.csv.
    mg = D("eng_mf_geo").rename(columns={"tot": "Members with a resolvable registration",
                                         "same_prov": "Same province, per cent", "same_kab": "Same district, per cent"})
    tbl(mg, unit="person", basis="sample", prec=1, name="t-mfgeo", cap="Table D.5: Where members are registered")


def t_mfprov():
    global mp, prov_names
    # Table in section 'Where members are registered': Where members are registered. Reads eng_geo_prov, eng_mf_geo_prov from data/frozen. Writes outputs/tables/t-mfprov.csv.
    mp = D("eng_mf_geo_prov").rename(columns={"prov": "Province code", "members": "Members",
                                              "pct_same_kab": "Registered in own district, per cent"})
    prov_names = D("eng_geo_prov")[["prov", "prov_name"]].rename(columns={"prov": "Province code", "prov_name": "Province"})
    mp = mp.merge(prov_names, on="Province code", how="left")
    tbl(mp[["Province", "Members", "Registered in own district, per cent"]].sort_values("Registered in own district, per cent"),
        unit="person", basis="sample", prec=1,
        note="Ordered from the province where members are least often registered in their own district.", name="t-mfprov", cap="Table D.6: Where members are registered (2)")


def f_mfprov():
    global ax, fig, mf
    # Figure in section 'Where members are registered': Registration outside the home district concentrates in a handful of provinces. Reads eng_geo_prov, eng_mf_geo_prov from data/frozen.
    mf = D("eng_mf_geo_prov").merge(D("eng_geo_prov")[["prov", "prov_name"]], on="prov", how="left")
    mf = mf.dropna(subset=["prov_name"]).sort_values("pct_same_kab")
    fig, ax = newfig(9, 6.2)
    ax.barh(range(len(mf)), mf["pct_same_kab"], color=BLUE, height=0.66)
    ax.set_yticks(range(len(mf))); ax.set_yticklabels(mf["prov_name"], fontsize=7.6)
    ax.set_xlim(0, 100); ax.set_xlabel("per cent of members registered in their own district")
    ax.axvline(85.8, color=RED, lw=1.4, ls="--")
    ax.text(86.5, 1.2, "national 85.8", color=RED, fontsize=8.5)
    ax.set_title("Registration outside the home district concentrates in a handful of provinces")
    show(fig)
    fig_caption(unit="person", basis="sample", note="Companion values in the table above.")


def t_island():
    global il
    # Table in section 'The island gradient': The island gradient. Reads eng_served_rate_island from data/frozen. Writes outputs/tables/t-island.csv.
    il = D("eng_served_rate_island").rename(columns={"island": "Island group", "liver_wt": "Projected people served",
                                                     "genpop_wt": "Projected members", "rate_per100k": "Served per 100,000"})
    tbl(il, unit="person", basis="weighted", prec=0, name="t-island", cap="Table E.1: The island gradient")


def f_island():
    global ax, fig, i, il2, v
    # Figure in section 'The island gradient': Java serves two and a half times the rate of Maluku and Papua. Reads eng_served_rate_island from data/frozen.
    il2 = D("eng_served_rate_island").sort_values("rate_per100k")
    fig, ax = newfig(9, 4.0)
    ax.barh(range(len(il2)), il2["rate_per100k"], color=NAVY, height=0.6)
    ax.set_yticks(range(len(il2))); ax.set_yticklabels(il2["island"])
    ax.set_xlabel("people served per 100,000 members"); thousands_x(ax)
    ax.set_xlim(0, il2["rate_per100k"].max() * 1.15)
    for i, v in enumerate(il2["rate_per100k"]):
        ax.text(v * 1.01, i, f"{v:,.0f}", va="center", fontsize=9, color="#334155")
    ax.set_title("Java serves two and a half times the rate of Maluku and Papua")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_islandprofile():
    global ip
    # Table in section 'The island gradient': The island gradient. Reads x_island_profile from data/frozen. Writes outputs/tables/t-islandprofile.csv.
    ip = D("x_island_profile").rename(columns={
        "island": "Island group", "wt_pts": "Projected people served", "pct_cirr": "With cirrhosis, per cent",
        "pct_inp": "Admitted, per cent", "pct_died": "Died in follow-up, per cent",
        "cost_per_pt_juta": "Spending per patient, million rupiah"})
    tbl(ip, unit="person", basis="weighted", prec=2,
        note=f"Island is taken from the participant record. The unresolved group is retained rather than dropped. Spending is the {AMT}.", name="t-islandprofile", cap="Table E.2: The island gradient (2)")


def f_mapprov():
    global pp
    # Figure in section 'Province, on the corrected geography': Province, on the corrected geography. Reads x_province_profile from data/frozen.
    pp = D("x_province_profile")
    choropleth({int(r.prov): float(r.rate_per100k) for r in pp.itertuples()},
               "Served rate for liver disease, by province", "people served per 100,000 members")
    fig_caption(unit="person", basis="weighted",
                note="Province is taken from the participant record, so the 2017 and 2018 transposition does not enter. Grey provinces are suppressed or absent. Companion values in the table below.")


def t_provrate():
    global pr
    # Table in section 'Province, on the corrected geography': Province, on the corrected geography. Reads the objects built above. Writes outputs/tables/t-provrate.csv.
    pp = D("x_province_profile")
    pr = pp[["prov_name", "island", "raw_pts", "liver_wt", "rate_per100k", "pct_cirr", "pct_inp", "pct_died", "cost_per_pt_juta"]].copy()
    pr.columns = ["Province", "Island group", "Sample patients", "Projected people served", "Served per 100,000",
                  "With cirrhosis, per cent", "Admitted, per cent", "Died in follow-up, per cent",
                  "Spending per patient, million rupiah"]
    tbl(pr.sort_values("Served per 100,000", ascending=False), unit="person", basis="weighted", prec=2,
        note=f"Provinces with fewer than 30 sample patients are suppressed. Spending is the {AMT}.", name="t-provrate", cap="Table E.3: Province, on the corrected geography")


def t_provcmp():
    global pc3
    # Table in section 'What the province correction changes': What the province correction changes. Reads x_province_rate_comparison from data/frozen. Writes outputs/tables/t-provcmp.csv.
    pc3 = D("x_province_rate_comparison").rename(columns={
        "prov_name": "Province", "claims_based_rate": "From the claim record, per 100,000",
        "member_based_rate": "From the participant record, per 100,000",
        "difference": "Difference", "pct_change": "Change, per cent"})
    tbl(pc3[["Province", "From the claim record, per 100,000", "From the participant record, per 100,000",
             "Difference", "Change, per cent"]], unit="province", basis="weighted", prec=1,
        note="Ordered by the size of the change. Blank rows are provinces present in only one of the two constructions.", name="t-provcmp", cap="Table E.4: What the province correction changes")


def f_provcmp():
    global ax, cols, fig, pc4
    # Figure in section 'What the province correction changes': Provinces that host referral hospitals lose most when the claim province is dropped. Reads x_province_rate_comparison from data/frozen.
    pc4 = D("x_province_rate_comparison").dropna(subset=["pct_change"]).sort_values("pct_change")
    fig, ax = newfig(9, 5.6)
    cols = [RED if v < -4 else (GREEN if v > 2 else GREY) for v in pc4["pct_change"]]
    ax.barh(range(len(pc4)), pc4["pct_change"], color=cols, height=0.66)
    ax.axvline(0, color="#334155", lw=1.2)
    ax.set_yticks(range(len(pc4))); ax.set_yticklabels(pc4["prov_name"], fontsize=7.6)
    ax.set_xlabel("change in served rate when province is taken from the participant record, per cent")
    ax.set_title("Provinces that host referral hospitals lose most when the claim province is dropped")
    show(fig)
    fig_caption(unit="province", basis="weighted", note="Companion values in the table above.")


def t_papuareassign():
    global pr2
    # Table in section 'Where the source of province disagrees': Where the source of province disagrees. Reads x_papua_reassignment from data/frozen. Writes outputs/tables/t-papuareassign.csv.
    pr2 = D("x_papua_reassignment").rename(columns={
        "prov": "Province on the claim", "prov_member": "Province on the participant record", "patients": "Patients"})
    tbl(pr2.head(12), unit="person", basis="sample", prec=0,
        note="The twelve largest combinations involving Papua or Papua Barat. Off-diagonal rows are patients the two sources place differently.", name="t-papuareassign", cap="Table E.5: Where the source of province disagrees")


def t_provagree():
    global ag2
    # Table in section 'Where the source of province disagrees': Where the source of province disagrees. Reads x_province_source_agreement from data/frozen. Writes outputs/tables/t-provagree.csv.
    ag2 = D("x_province_source_agreement").rename(columns={
        "agree": "Patients placed identically", "n": "Patients with both sources", "pct_agree": "Agreement, per cent"})
    tbl(ag2, unit="person", basis="sample", prec=2, name="t-provagree", cap="Table E.6: Where the source of province disagrees (2)")


def t_cirrprov():
    global cp2
    # Table in section 'Where advanced disease concentrates': Where advanced disease concentrates. Reads eng_cirr_rate_prov from data/frozen. Writes outputs/tables/t-cirrprov.csv.
    cp2 = D("eng_cirr_rate_prov").rename(columns={"prov_name": "Province", "island": "Island group",
                                                  "raw_pts": "Sample patients with cirrhosis",
                                                  "cirr_wt": "Projected people with cirrhosis",
                                                  "genpop_wt": "Projected members", "rate_per100k": "Cirrhosis per 100,000"})
    tbl(cp2[["Province", "Island group", "Sample patients with cirrhosis", "Projected people with cirrhosis",
             "Projected members", "Cirrhosis per 100,000"]].sort_values("Cirrhosis per 100,000", ascending=False),
        unit="person", basis="weighted", prec=0,
        note="Provinces with fewer than 20 sample cirrhosis patients are suppressed. Province is taken from the claim record in this engine table.", name="t-cirrprov", cap="Table E.7: Where advanced disease concentrates")


def f_cirrmap():
    global cp5
    # Figure in section 'Where advanced disease concentrates': Where advanced disease concentrates. Reads eng_cirr_rate_prov from data/frozen.
    cp5 = D("eng_cirr_rate_prov")
    choropleth({int(r.prov): float(r.rate_per100k) for r in cp5.itertuples()},
               "Cirrhosis rate, by province", "people with cirrhosis per 100,000 members", cmap="OrRd")
    fig_caption(unit="person", basis="weighted",
                note="Grey provinces are suppressed for small numbers. Companion values in the table above.")


def t_district():
    global dp, dsum
    # Table in section 'District coverage of the sample': District coverage of the sample. Reads eng_district_prev from data/frozen. Writes outputs/tables/t-district.csv.
    dp = D("eng_district_prev")
    dsum = pd.DataFrame({
        "Measure": ["Districts with any served patient", "Median served patients per district, sample",
                    "Districts with fewer than 100 sample patients", "Districts with fewer than 30 sample patients",
                    "Largest district count, sample"],
        "Value": [len(dp), float(dp["raw_pts"].median()), int((dp["raw_pts"] < 100).sum()),
                  int((dp["raw_pts"] < 30).sum()), int(dp["raw_pts"].max())]})
    tbl(dsum, unit="district", basis="sample", prec=0,
        note="District rates are computed and retained in the output bundle and are not interpreted here.", name="t-district", cap="Table E.8: District coverage of the sample")


def t_decomp():
    global dc
    # Table in section 'How advanced the disease is when the system sees it': How advanced the disease is when the system sees it. Reads eng_decomp_cohort from data/frozen. Writes outputs/tables/t-decomp.csv.
    dc = D("eng_decomp_cohort").rename(columns={"n_cirrhosis": "Patients with cirrhosis or hepatic failure",
                                                "n_decompensated": "Of whom carrying a decompensation marker",
                                                "pct_decompensated": "Decompensated, per cent"})
    tbl(dc, unit="person", basis="sample", prec=1, name="t-decomp", cap="Table P.1: How advanced the disease is when the system sees it")


def t_decompmark():
    global dm
    # Table in section 'How advanced the disease is when the system sees it': How advanced the disease is when the system sees it. Reads eng_decomp_cohort, eng_decomp_markers from data/frozen. Writes outputs/tables/t-decompmark.csv.
    dm = D("eng_decomp_markers").T.reset_index()
    dm.columns = ["Decompensation marker", "Patients"]
    dm["Decompensation marker"] = dm["Decompensation marker"].replace({
        "ascites": "Ascites, R18", "varices": "Oesophageal varices, I85",
        "gibleed": "Gastrointestinal haemorrhage, K92", "hepfail": "Hepatic failure or encephalopathy, K72",
        "hepatorenal": "Hepatorenal syndrome, K76.7"})
    dm["Share of cirrhosis patients, per cent"] = (100 * dm["Patients"] / int(D("eng_decomp_cohort")["n_cirrhosis"].iloc[0])).round(1)
    tbl(dm, unit="person", basis="sample", prec=1,
        note="A patient may carry more than one marker, so the shares do not sum to the decompensated total.", name="t-decompmark", cap="Table P.2: How advanced the disease is when the system sees it (2)")


def f_decompmark():
    global NM, ax, dm2, fig, i, v
    # Figure in section 'How advanced the disease is when the system sees it': Bleeding and ascites are the commonest way cirrhosis announces itself here. Reads eng_decomp_markers from data/frozen.
    dm2 = D("eng_decomp_markers").T.reset_index()
    dm2.columns = ["marker", "n"]
    NM = {"ascites": "Ascites", "varices": "Varices", "gibleed": "GI haemorrhage",
          "hepfail": "Hepatic failure", "hepatorenal": "Hepatorenal syndrome"}
    dm2 = dm2.sort_values("n")
    fig, ax = newfig(9, 3.8)
    ax.barh(range(len(dm2)), dm2["n"], color=RED, height=0.6)
    ax.set_yticks(range(len(dm2))); ax.set_yticklabels([NM[m] for m in dm2["marker"]], fontsize=9)
    ax.set_xlabel("patients carrying the marker, sample"); ax.set_xlim(0, dm2["n"].max() * 1.18)
    for i, v in enumerate(dm2["n"]):
        ax.text(v * 1.02, i, f"{v:,.0f}", va="center", fontsize=9, color="#334155")
    ax.set_title("Bleeding and ascites are the commonest way cirrhosis announces itself here")
    show(fig)
    fig_caption(unit="person", basis="sample", note="Companion values in the table above.")


def t_decompyear():
    global dy
    # Table in section 'Decompensation over time': Decompensation over time. Reads eng_decomp_year from data/frozen. Writes outputs/tables/t-decompyear.csv.
    dy = D("eng_decomp_year").rename(columns={"yr": "Year", "raw_decomp_adm": "Admissions with a marker, sample",
                                              "raw_decomp_pts": "Patients with a marker, sample"})
    tbl(dy, unit="admission", basis="sample", prec=0, name="t-decompyear", cap="Table P.3: Decompensation over time")


def f_decompyear():
    global ax, dy2, fig
    # Figure in section 'Decompensation over time': Decompensation admissions rose 42 per cent while cirrhosis prevalence did not. Reads eng_decomp_year from data/frozen.
    dy2 = D("eng_decomp_year")
    fig, ax = newfig(9, 4.0)
    ax.bar(dy2["yr"], dy2["raw_decomp_adm"], color=NAVY, width=0.66, label="admissions")
    ax.plot(dy2["yr"], dy2["raw_decomp_pts"], marker="o", lw=2.2, color=AMBER, label="patients")
    zero_base(ax, list(dy2["raw_decomp_adm"]))
    ax.set_xlabel("year"); ax.set_ylabel("sample records"); ax.legend()
    ax.set_title("Decompensation admissions rose 42 per cent while cirrhosis prevalence did not")
    show(fig)
    fig_caption(unit="admission", basis="sample", note="Companion values in the table above.")


def t_cfr():
    global cf, cf2
    # Table in section 'What happens to those admissions': What happens to those admissions. Reads eng_cfr_decomp, eng_cfr_inp from data/frozen. Writes outputs/tables/t-cfr.csv.
    cf = D("eng_cfr_decomp").rename(columns={"n_adm": "Admissions for decompensated disease",
                                             "n_death": "In-hospital deaths", "cfr_pct": "Case fatality, per cent"})
    cf2 = D("eng_cfr_inp").rename(columns={"n_inp": "All liver admissions", "n_death": "In-hospital deaths",
                                           "cfr_pct": "Case fatality, per cent"})
    tbl(pd.concat([
        cf.rename(columns={"Admissions for decompensated disease": "Admissions"}).assign(Group="Decompensated liver disease"),
        cf2.rename(columns={"All liver admissions": "Admissions"}).assign(Group="All liver admissions")
    ])[["Group", "Admissions", "In-hospital deaths", "Case fatality, per cent"]],
        unit="admission", basis="sample", prec=2,
        note="Death is the discharge status coded 3 only, which excludes patients who died after discharge.", name="t-cfr", cap="Table P.4: What happens to those admissions")


def t_mortgrp():
    global mg2
    # Table in section 'Mortality by disease group': Mortality by disease group. Reads eng_mort_by_grp from data/frozen. Writes outputs/tables/t-mortgrp.csv.
    mg2 = D("eng_mort_by_grp").rename(columns={"grp2": "Group", "n_pts": "Patients, sample",
                                               "wt_pts": "Projected patients", "deaths": "Deaths, sample",
                                               "wt_deaths": "Projected deaths", "mort_pct": "Died, per cent"})
    mg2["Group"] = mg2["Group"].replace({
        "Sirosis/Gagal Hati": "Cirrhosis or hepatic failure",
        "Hepatitis Virus (tanpa sirosis)": "Viral hepatitis without cirrhosis",
        "Penyakit Hati Lain": "Other liver disease"})
    tbl(mg2, unit="person", basis="both", prec=1,
        note="Death is taken from the membership record, which captures deaths outside hospital as well.", name="t-mortgrp", cap="Table P.5: Mortality by disease group")


def f_mortgrp():
    global NM2, ax, fig, i, mg3, v
    # Figure in section 'Mortality by disease group': Reaching this system before cirrhosis is a three and a half fold difference in mortality. Reads eng_mort_by_grp from data/frozen.
    mg3 = D("eng_mort_by_grp").sort_values("mort_pct")
    NM2 = {"Sirosis/Gagal Hati": "Cirrhosis or\nhepatic failure",
           "Hepatitis Virus (tanpa sirosis)": "Viral hepatitis\nwithout cirrhosis",
           "Penyakit Hati Lain": "Other liver\ndisease"}
    fig, ax = newfig(9, 3.8)
    ax.barh(range(len(mg3)), mg3["mort_pct"], color=[GREY, GREY, RED], height=0.55)
    ax.set_yticks(range(len(mg3))); ax.set_yticklabels([NM2[g] for g in mg3["grp2"]], fontsize=9)
    ax.set_xlabel("per cent who died during follow-up"); ax.set_xlim(0, mg3["mort_pct"].max() * 1.18)
    for i, v in enumerate(mg3["mort_pct"]):
        ax.text(v + 0.4, i, f"{v:.1f}", va="center", fontsize=9.5, color="#334155")
    ax.set_title("Reaching this system before cirrhosis is a three and a half fold difference in mortality")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_mortyear():
    global my
    # Table in section 'Deaths by year, two sources': Deaths by year, two sources. Reads eng_mort_inhosp from data/frozen. Writes outputs/tables/t-mortyear.csv.
    my = D("eng_mort_inhosp").rename(columns={"yr": "Year", "raw_deaths": "In-hospital deaths, sample",
                                              "wt_deaths": "In-hospital deaths, projected"})
    tbl(my, unit="death", basis="both", prec=0, name="t-mortyear", cap="Table P.6: Deaths by year, two sources")


def f_mortyear():
    global ax, fig, mp2, mv
    # Figure in section 'Deaths by year, two sources': The membership record sees roughly twice the deaths the discharge field does. Reads eng_mort_inhosp, eng_mort_pstv18 from data/frozen.
    mv = D("eng_mort_inhosp"); mp2 = D("eng_mort_pstv18")
    fig, ax = newfig(9, 4.0)
    ax.bar(mv["yr"], mv["raw_deaths"], color=NAVY, width=0.6, label="in-hospital, discharge status")
    ax.plot(mp2["dyear"], mp2["raw_deaths"], marker="o", lw=2.2, color=RED, label="all-cause, membership record")
    zero_base(ax, list(mv["raw_deaths"]) + list(mp2["raw_deaths"]))
    ax.set_xlabel("year"); ax.set_ylabel("deaths, sample records"); ax.legend()
    ax.set_title("The membership record sees roughly twice the deaths the discharge field does")
    show(fig)
    fig_caption(unit="death", basis="sample", note="Companion values in the tables above and below.")


def t_mortmember():
    global mp3
    # Table in section 'Deaths by year, two sources': Deaths by year, two sources. Reads eng_mort_pstv18 from data/frozen. Writes outputs/tables/t-mortmember.csv.
    mp3 = D("eng_mort_pstv18").rename(columns={"dyear": "Year of death", "raw_deaths": "Deaths, sample",
                                               "wt_deaths": "Projected deaths"})
    tbl(mp3, unit="death", basis="both", prec=0,
        note="All-cause deaths recorded in the membership file among cohort members, populated for recent snapshot years only.", name="t-mortmember", cap="Table P.7: Deaths by year, two sources (2)")


def t_progression():
    global pg
    # Table in section 'From hepatitis to cirrhosis': From hepatitis to cirrhosis. Reads eng_progression from data/frozen. Writes outputs/tables/t-progression.csv.
    pg = D("eng_progression").rename(columns={"n_viral": "Viral hepatitis patients",
                                              "n_progressed": "Also carrying a cirrhosis code",
                                              "pct_progressed": "Share, per cent",
                                              "median_days_hep_to_cirr": "Median days between the two codes"})
    tbl(pg, unit="person", basis="sample", prec=1,
        note="The interval is not a progression time. Read the accompanying text before using it.", name="t-progression", cap="Table P.8: From hepatitis to cirrhosis")


def t_hcc():
    global hl
    # Table in section 'From hepatitis to cirrhosis': From hepatitis to cirrhosis. Reads eng_hcc_link from data/frozen. Writes outputs/tables/t-hcc.csv.
    hl = D("eng_hcc_link").rename(columns={"n_liver_pts": "Liver patients", "n_with_hcc": "Also carrying a liver cancer code",
                                           "pct_hcc": "Share, per cent"})
    tbl(hl, unit="person", basis="sample", prec=1,
        note="Liver cancer C22 is outside the case definition and is cross-referenced only as the endpoint of the pathway.", name="t-hcc", cap="Table P.9: From hepatitis to cirrhosis (2)")


def t_monitor():
    global hv
    # Table in section 'Specialist monitoring, the closest observable proxy for treatment': Specialist monitoring, the closest observable proxy for treatment. Reads eng_hep_visits_summary from data/frozen. Writes outputs/tables/t-monitor.csv.
    hv = D("eng_hep_visits_summary").rename(columns={"mean_visits": "Mean outpatient visits per patient-year",
                                                     "median_visits": "Median", "pct_ge3_monitoring": "Three or more, per cent"})
    tbl(hv, unit="patient-year", basis="sample", prec=1, name="t-monitor", cap="Table P.10: Specialist monitoring, the closest observable proxy for treatment")


def t_monitorband():
    global ORD, hb
    # Table in section 'Specialist monitoring, the closest observable proxy for treatment': Specialist monitoring, the closest observable proxy for treatment. Reads eng_hep_visits_band from data/frozen. Writes outputs/tables/t-monitorband.csv.
    hb = D("eng_hep_visits_band").rename(columns={"band": "Specialist visits in the year", "n_ptyr": "Patient-years"})
    hb["Specialist visits in the year"] = hb["Specialist visits in the year"].replace({
        "0 (tak ada rawat jalan)": "No visit", "1-2 (sporadis)": "One or two",
        "3-5 (rutin)": "Three to five", "6-11 (intensif)": "Six to eleven",
        "12+ (sangat intensif)": "Twelve or more"})
    ORD = ["No visit", "One or two", "Three to five", "Six to eleven", "Twelve or more"]
    hb = hb.set_index("Specialist visits in the year").loc[ORD].reset_index()
    hb["Share, per cent"] = (100 * hb["Patient-years"] / hb["Patient-years"].sum()).round(1)
    tbl(hb, unit="patient-year", basis="sample", prec=1, name="t-monitorband", cap="Table P.11: Specialist monitoring, the closest observable proxy for treatment (2)")


def f_monitorband():
    global MAP, ax, cols, fig, hb2, i, v
    # Figure in section 'Specialist monitoring, the closest observable proxy for treatment': Two hepatitis patient-years in five contain no specialist visit at all. Reads eng_hep_visits_band from data/frozen.
    hb2 = D("eng_hep_visits_band")
    MAP = {"0 (tak ada rawat jalan)": "No visit", "1-2 (sporadis)": "One or two", "3-5 (rutin)": "Three to five",
           "6-11 (intensif)": "Six to eleven", "12+ (sangat intensif)": "Twelve or more"}
    hb2["lab"] = hb2["band"].map(MAP)
    hb2 = hb2.set_index("lab").loc[["No visit", "One or two", "Three to five", "Six to eleven", "Twelve or more"]].reset_index()
    fig, ax = newfig(9, 4.0)
    cols = [RED, AMBER, TEAL, NAVY, GREEN]
    ax.bar(hb2["lab"], hb2["n_ptyr"], color=cols, width=0.62)
    zero_base(ax, list(hb2["n_ptyr"]))
    ax.set_xlabel("specialist outpatient visits in the year"); ax.set_ylabel("patient-years, sample")
    for i, v in enumerate(hb2["n_ptyr"]):
        ax.text(i, v * 1.02, f"{v:,.0f}", ha="center", fontsize=9.5, color="#334155")
    ax.set_title("Two hepatitis patient-years in five contain no specialist visit at all")
    show(fig)
    fig_caption(unit="patient-year", basis="sample", note="Companion values in the table above.")


def t_gap():
    global vg
    # Table in section 'Continuity between contacts': Continuity between contacts. Reads eng_visit_gap from data/frozen. Writes outputs/tables/t-gap.csv.
    vg = D("eng_visit_gap").rename(columns={"n_gaps": "Consecutive contact pairs", "median_gap": "Median gap, days",
                                            "pct_gap_gt365": "Gaps longer than a year, per cent"})
    tbl(vg, unit="contact pair", basis="sample", prec=1, name="t-gap", cap="Table P.12: Continuity between contacts")


def t_comorb():
    global cm
    # Table: what else these patients carry (patients per condition and share of the referral-level cohort). Reads cm_src (data/frozen eng_comorbid or the raw diagnosis rows). Writes outputs/tables/t-comorb.csv.
    cm = cm_src.rename(columns={"komorbid": "Comorbidity", "n_pts": "Patients", "pct": "Share, per cent"})
    cm["Comorbidity"] = cm["Comorbidity"].replace({
        "Hipertensi (I10-15)": "Hypertension, I10 to I15", "Diabetes (E10-14)": "Diabetes, E10 to E14",
        "Anemia (D60-64)": "Anaemia, D60 to D64", "Penyakit Jantung Iskemik (I20-25)": "Ischaemic heart disease, I20 to I25",
        "Tuberkulosis (A15-19)": "Tuberculosis, A15 to A19",
        "Penyakit Ginjal Kronik (N17-19)": "Chronic kidney disease, N17 to N19",
        "HIV (B20-24)": "HIV, B20 to B24", "Obesitas (E65-68)": "Obesity, E65 to E68"})
    tbl(cm, unit="person", basis="sample", prec=1,
        note=f"Denominator is the referral-level liver cohort of {N_RTL:,} patients, in which comorbidity can be observed. A condition counts only when a code is present in the entry diagnosis field or the secondary diagnosis string.", name="t-comorb", cap="Table G.1: What else these patients carry")


def f_comorb():
    global ax, cm2, fig, i, v
    # Figure: patients carrying each tracked condition, per cent of the referral-level cohort. Reads cm_src. Companion values in the table above.
    cm2 = cm_src.sort_values("pct")
    fig, ax = newfig(9, 4.2)
    ax.barh(range(len(cm2)), cm2["pct"], color=NAVY, height=0.6)
    ax.set_yticks(range(len(cm2))); ax.set_yticklabels([c.split(" (")[0] for c in cm2["komorbid"]], fontsize=9)
    ax.set_xlabel("per cent of the referral-level cohort"); ax.set_xlim(0, cm2["pct"].max() * 1.2)
    for i, v in enumerate(cm2["pct"]):
        ax.text(v + 0.4, i, f"{v:.1f}", va="center", fontsize=9, color="#334155")
    ax.set_title("One liver patient in ten also carries tuberculosis, whose treatment is hepatotoxic")
    show(fig)
    fig_caption(unit="person", basis="sample", note="Companion values in the table above.")


def t_comorbcount():
    global cc
    # Table: patients by number of tracked conditions (0, 1, 2, 3 or more of the five counted). Reads cc_src (data/frozen eng_comorbid_count or the raw diagnosis rows). Writes outputs/tables/t-comorbcount.csv.
    cc = cc_src.rename(columns={"n_komorbid": "Number of tracked comorbidities",
                                "n_pts": "Patients", "pct": "Share, per cent"})
    tbl(cc, unit="person", basis="sample", prec=1,
        note=("The count of patients with three or more conditions is overstated in this edition (see the caution above)." if not COUNT_OK else None), name="t-comorbcount", cap="Table G.2: How many conditions at once")


def f_comorbcount():
    global ax, cc3, fig, i, v
    # Figure: share of the referral-level cohort by number of tracked conditions. Reads cc_src. Companion values in the table above.
    cc3 = cc_src
    fig, ax = newfig(9, 3.6)
    ax.bar(cc3["n_komorbid"].astype(str), cc3["pct"], color=[LGREY, BLUE, NAVY, AMBER], width=0.6)
    zero_base(ax, list(cc3["pct"]))
    ax.set_xlabel("number of tracked comorbidities"); ax.set_ylabel("per cent of the referral-level cohort")
    for i, v in enumerate(cc3["pct"]):
        ax.text(i, v + 1.0, f"{v:.1f}", ha="center", fontsize=9.5, color="#334155")
    ax.set_title("Liver patients by number of tracked conditions")
    show(fig)
    fig_caption(unit="person", basis="sample", note="Companion values in the table above.")


def t_costyear():
    global cy2
    # Table in section 'Spending on liver disease': Spending on liver disease. Reads the objects built above. Writes outputs/tables/t-costyear.csv.
    cy2 = cost_y.rename(columns={"yr": "Year", "n_claims": "Referral claims, sample",
                                 "total_bil_idr": "Projected spending, billion rupiah",
                                 "mean_cost": "Mean cost per claim, rupiah", "median_cost": "Median cost per claim, rupiah"})
    tbl(cy2, unit="claim", basis="both", prec=0,
        note=f"Spending is the {AMT}, projected with the participant weight. No figure is adjusted for inflation.", name="t-costyear", cap="Table H.1: Spending on liver disease")


def t_costclaimed():
    global cl_y, cmp_, vf_y
    # Table in section 'Spending on liver disease': claimed and verified spending by year, side by side. Reads the FKL47 and FKL48 cost tables built in the cost chunk. Writes outputs/tables/t-costclaimed.csv.
    cl_y = CLAIMED["eng_cost_year"].set_index("yr")
    vf_y = D("eng_cost_year").set_index("yr")
    cmp_ = pd.DataFrame({"Year": cl_y.index.to_numpy(), "Claimed amount (FKL47), billion rupiah": cl_y["total_bil_idr"].to_numpy()})
    if COST_READY:
        cmp_["Verified amount (FKL48), billion rupiah"] = vf_y["total_bil_idr"].to_numpy()
        cmp_["Verified as per cent of claimed"] = (100 * vf_y["total_bil_idr"].to_numpy() / cl_y["total_bil_idr"].to_numpy()).round(1)
        cmp_["Claims with a verified amount, sample"] = vf_y["n_claims"].to_numpy()
    _disp(tbl(cmp_, unit="claim", basis="weighted", prec=1, name="t-costclaimed", cap="Table H.1b: Claimed and verified spending by year",
        note="The claimed amount is what the hospital billed; the verified amount is the amount after verification. Every other cost figure in this report uses the verified amount. Projected with the participant weight; no figure is adjusted for inflation."))
    if not COST_READY:
        _disp(box("warn", "The verified amount (FKL48) has not been extracted from the database yet, so every cost figure on this page is still the claimed amount (FKL47)."))


def f_costyear():
    global ax, fig, v, x
    # Figure in section 'Spending on liver disease': projected spending by year, in trillion rupiah, on the verified amount. Reads cost_y from the cost chunk.
    fig, ax = newfig(9, 4.2)
    ax.bar(cost_y["yr"], cost_y["total_bil_idr"] / 1e3, color=NAVY, width=0.66)
    zero_base(ax, list(cost_y["total_bil_idr"] / 1e3))
    ax.set_xlabel("year"); ax.set_ylabel("trillion rupiah, projected")
    for x, v in zip(cost_y["yr"], cost_y["total_bil_idr"] / 1e3):
        ax.text(x, v + 0.02, f"{v:.2f}", ha="center", fontsize=8.5, color="#334155")
    ax.set_title(P["h1_title"])
    show(fig)
    fig_caption(unit="claim", basis="weighted", note="Companion values in the table above.")


def t_cirrcost():
    global cvy
    # Table in section 'Spending on liver disease': Spending on liver disease. Reads eng_cirr_cost_year from data/frozen. Writes outputs/tables/t-cirrcost.csv.
    cvy = D("eng_cirr_cost_year").rename(columns={"yr": "Year", "cirr_bil": "Cirrhosis and hepatic failure, billion rupiah",
                                                  "all_liver_bil": "All liver disease, billion rupiah",
                                                  "n_cirr_claims": "Cirrhosis claims, sample"})
    cvy["Cirrhosis share, per cent"] = (100 * cvy["Cirrhosis and hepatic failure, billion rupiah"] / cvy["All liver disease, billion rupiah"]).round(1)
    tbl(cvy, unit="claim", basis="weighted", prec=1, note=f"Spending is the {AMT}, projected with the participant weight.", name="t-cirrcost", cap="Table H.2: Spending on liver disease (2)")


def t_decomp2():
    global dd
    # Table in section 'What is driving the growth': What is driving the growth. Reads the objects built above. Writes outputs/tables/t-decomp2.csv.
    dd = dec[["yr", "wt_pts", "visits_per_patient", "cost_per_visit_juta", "cost_per_patient_juta",
              "idx_patients", "idx_visits_pp", "idx_cost_pv", "idx_total"]].copy()
    dd.columns = ["Year", "People served, projected", "Contacts per patient", "Cost per contact, million rupiah",
                  "Spending per patient, million rupiah", "People index", "Contacts per patient index",
                  "Cost per contact index", "Total spending index"]
    tbl(dd, unit="person", basis="weighted", prec=2, note=f"Index values are 2015 equals 100. Spending is the {AMT}.", name="t-decomp2", cap="Table H.3: What is driving the growth")


def f_decomp2():
    global ax, c, col, fig, lab
    # Figure in section 'What is driving the growth': indices of spending, people served, contacts per patient and cost per contact. Reads dec from the cost chunk.
    fig, ax = newfig(9, 4.4)
    for c, lab, col in [("idx_total", "total spending", NAVY), ("idx_patients", "people served", TEAL),
                        ("idx_visits_pp", "contacts per patient", AMBER), ("idx_cost_pv", "cost per contact", RED)]:
        ax.plot(dec["yr"], dec[c], marker="o", ms=4, lw=2.2, label=lab, color=col)
    ax.axhline(100, color=GREY, lw=1, ls="--")
    zero_base(ax, list(dec["idx_patients"]))
    ax.set_xlabel("year"); ax.set_ylabel("index, 2015 equals 100"); ax.legend()
    ax.set_title(P["h2_title"])
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_costsetting():
    global cs
    # Table in section 'Where the money goes': Where the money goes. Reads eng_cost_setting from data/frozen. Writes outputs/tables/t-costsetting.csv.
    cs = D("eng_cost_setting").rename(columns={"kategori": "Service category", "n_claims": "Claims, sample",
                                               "total_bil_idr": "Projected spending, billion rupiah",
                                               "mean_cost": "Mean cost per claim, rupiah"})
    cs["Service category"] = cs["Service category"].replace({
        "Sirosis/Gagal Hati - Rawat Inap": "Cirrhosis or hepatic failure, inpatient",
        "Hepatitis Virus - Rawat Inap": "Viral hepatitis, inpatient",
        "Penyakit Hati Lain - Rawat Inap": "Other liver disease, inpatient",
        "Rawat Jalan Hati": "Liver care, outpatient"})
    cs["Share of spending, per cent"] = (100 * cs["Projected spending, billion rupiah"] / cs["Projected spending, billion rupiah"].sum()).round(1)
    tbl(cs, unit="claim", basis="both", prec=0, note=f"Spending is the {AMT}, projected with the participant weight.", name="t-costsetting", cap="Table H.4: Where the money goes")


def f_costsetting():
    global NM3, a1, a2, ax_, cs2, fig
    # Figure in section 'Where the money goes': Total spending. Reads eng_cost_setting from data/frozen.
    cs2 = D("eng_cost_setting").copy()
    NM3 = {"Sirosis/Gagal Hati - Rawat Inap": "Cirrhosis,\ninpatient", "Hepatitis Virus - Rawat Inap": "Hepatitis,\ninpatient",
           "Penyakit Hati Lain - Rawat Inap": "Other liver,\ninpatient", "Rawat Jalan Hati": "Liver care,\noutpatient"}
    cs2["lab"] = cs2["kategori"].map(NM3)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 4.2))
    a1.bar(cs2["lab"], cs2["total_bil_idr"] / 1e3, color=NAVY, width=0.6)
    a1.set_ylim(0, (cs2["total_bil_idr"] / 1e3).max() * 1.15)
    a1.set_ylabel("trillion rupiah, ten-year total"); a1.set_title("Total spending", fontsize=10.5)
    a1.tick_params(axis="x", labelsize=7.6)
    a2.bar(cs2["lab"], cs2["mean_cost"] / 1e6, color=AMBER, width=0.6)
    a2.set_ylim(0, (cs2["mean_cost"] / 1e6).max() * 1.15)
    a2.set_ylabel("million rupiah per claim"); a2.set_title("Price of one claim", fontsize=10.5)
    a2.tick_params(axis="x", labelsize=7.6)
    for ax_ in (a1, a2):
        ax_.grid(axis="y", color="#e2e8f0"); ax_.set_axisbelow(True)
    fig.suptitle(P["h3_title"], fontsize=11, fontweight="bold")
    show(fig)
    fig_caption(unit="claim", basis="both", note="Companion values in the table above.")


def t_costgrp():
    global cg
    # Table in section 'Spending by disease group': Spending by disease group. Reads x_cost_by_subgroup from data/frozen. Writes outputs/tables/t-costgrp.csv.
    cg = D("x_cost_by_subgroup").rename(columns={
        "grp": "Diagnostic group", "wt_pts": "Projected patients", "cost_bil": "Spending, billion rupiah",
        "mean_cost_juta": "Mean per patient, million rupiah", "median_cost_juta": "Median per patient, million rupiah",
        "pct_of_spend": "Share of spending, per cent"})
    cg["Diagnostic group"] = [g.split(" (")[0] for g in cg["Diagnostic group"]]
    tbl(cg, unit="person", basis="weighted", prec=3, note=f"Spending is the {AMT}.", name="t-costgrp", cap="Table H.5: Spending by disease group")


def f_costgrp():
    global ax, cg2, fig, h, y
    # Figure in section 'Spending by disease group': share of patients and share of spending by diagnostic group. Reads x_cost_by_subgroup (verified amount).
    cg2 = D("x_cost_by_subgroup").merge(strata[["grp", "pct_w"]], on="grp")
    fig, ax = newfig(9, 4.0)
    y = np.arange(len(cg2)); h = 0.38
    ax.barh(y + h / 2, cg2["pct_w"], height=h, color=TEAL, label="share of patients")
    ax.barh(y - h / 2, cg2["pct_of_spend"], height=h, color=NAVY, label="share of spending")
    ax.set_yticks(y); ax.set_yticklabels([g.split(" (")[0] for g in cg2["grp"]], fontsize=9)
    ax.set_xlabel("per cent"); ax.legend()
    ax.set_xlim(0, max(cg2["pct_w"].max(), cg2["pct_of_spend"].max()) * 1.15)
    ax.set_title(P["h31_title"])
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_pareto():
    global pa
    # Table in section 'How concentrated the spending is': How concentrated the spending is. Reads eng_pareto from data/frozen. Writes outputs/tables/t-pareto.csv.
    pa = D("eng_pareto").rename(columns={"top_pct": "Top share of patients, per cent",
                                         "spend_share": "Share of spending, per cent"})
    tbl(pa, unit="person", basis="weighted", prec=1, note=f"Spending is the {AMT}.", name="t-pareto", cap="Table H.6: How concentrated the spending is")


def f_lorenz():
    global ax, fig, lz
    # Figure in section 'How concentrated the spending is': Lorenz curve of spending per patient. Reads x_lorenz_cost (verified amount).
    lz = D("x_lorenz_cost")
    fig, ax = newfig(7.6, 5.0)
    ax.plot(lz["pop_share"] * 100, lz["cost_share"] * 100, lw=2.4, color=NAVY, label="observed")
    ax.plot([0, 100], [0, 100], lw=1.4, ls="--", color=GREY, label="equal spending")
    ax.fill_between(lz["pop_share"] * 100, lz["cost_share"] * 100, lz["pop_share"] * 100, color=NAVY, alpha=0.08)
    ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    ax.set_xlabel("cumulative per cent of patients, lowest spending first")
    ax.set_ylabel("cumulative per cent of spending"); ax.legend(loc="upper left")
    ax.set_title(P["h4_title"])
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table above.")


def t_cbg():
    global cb
    # Table in section 'The largest case-mix groups and the price of an admission': The largest case-mix groups and the price of an admission. Reads eng_cbg_top from data/frozen. Writes outputs/tables/t-cbg.csv.
    cb = D("eng_cbg_top").rename(columns={"cbg": "Case-mix group", "n_claims": "Claims, sample",
                                          "total_bil_idr": "Projected spending, billion rupiah",
                                          "mean_cost": "Mean cost per claim, rupiah"})
    cb["Case-mix group"] = cb["Case-mix group"].str.replace(r"\s+", " ", regex=True).str.strip()
    tbl(cb, unit="claim", basis="both", prec=0,
        note=f"Spending is the {AMT}. Entries that are bare numbers are numeric case-mix codes surviving from the years before the field became descriptive, and are retained rather than silently dropped.", name="t-cbg", cap="Table H.7: The largest case-mix groups and the price of an admission")


def t_cirradm():
    global ca
    # Table in section 'The largest case-mix groups and the price of an admission': The largest case-mix groups and the price of an admission. Reads eng_cirr_cost_per_adm from data/frozen. Writes outputs/tables/t-cirradm.csv.
    ca = D("eng_cirr_cost_per_adm").rename(columns={"yr": "Year", "n_adm": "Admissions, sample",
                                                    "mean_cost_per_adm": "Mean cost per admission, rupiah",
                                                    "median_cost_per_adm": "Median cost per admission, rupiah"})
    tbl(ca, unit="admission", basis="sample", prec=0, note=f"Cost is the {AMT}.", name="t-cirradm", cap="Table H.8: The largest case-mix groups and the price of an admission (2)")


def f_cirradm():
    global ax, ca2, fig
    # Figure in section 'The largest case-mix groups and the price of an admission': mean and median cost of a cirrhosis admission by year. Reads eng_cirr_cost_per_adm (verified amount).
    ca2 = D("eng_cirr_cost_per_adm")
    fig, ax = newfig(9, 4.2)
    ax.plot(ca2["yr"], ca2["mean_cost_per_adm"] / 1e6, marker="o", lw=2.2, color=RED, label="mean")
    ax.plot(ca2["yr"], ca2["median_cost_per_adm"] / 1e6, marker="s", lw=2.2, color=NAVY, label="median")
    zero_base(ax, list(ca2["mean_cost_per_adm"] / 1e6))
    ax.set_xlabel("year"); ax.set_ylabel("million rupiah per admission"); ax.legend()
    ax.set_title(P["h5_title"])
    show(fig)
    fig_caption(unit="admission", basis="sample", note="Companion values in the table above.")


def t_segrate():
    global sg
    # Table in section 'Reaching care at all': Reaching care at all. Reads the objects built above. Writes outputs/tables/t-segrate.csv.
    sg = segall.rename(columns={"segmen": "Membership segment", "liver_wt": "Projected people served",
                                "genpop_wt": "Projected members", "rate_per1000": "Served per 1,000 members",
                                "pbi": "Subsidy status"})
    sg["Membership segment"] = sg["Membership segment"].map(SEGNM)
    sg["Subsidy status"] = sg["Subsidy status"].replace({"PBI (disubsidi)": "Subsidised", "Non-PBI": "Contributory"})
    tbl(sg[["Membership segment", "Subsidy status", "Projected people served", "Projected members",
            "Served per 1,000 members"]], unit="person", basis="weighted", prec=2, name="t-segrate", cap="Table I.1: Reaching care at all")


def t_segcirr():
    global sc2
    # Table in section 'Reaching care with advanced disease': Reaching care with advanced disease. Reads the objects built above. Writes outputs/tables/t-segcirr.csv.
    sc2 = segcirr.rename(columns={"segmen": "Membership segment", "cirr_wt": "Projected people with cirrhosis",
                                  "genpop_wt": "Projected members", "rate_per100k": "Cirrhosis per 100,000",
                                  "pbi": "Subsidy status"})
    sc2["Membership segment"] = sc2["Membership segment"].map(SEGNM)
    sc2["Subsidy status"] = sc2["Subsidy status"].replace({"PBI (disubsidi)": "Subsidised", "Non-PBI": "Contributory"})
    tbl(sc2[["Membership segment", "Subsidy status", "Projected people with cirrhosis", "Projected members",
             "Cirrhosis per 100,000"]], unit="person", basis="weighted", prec=1, name="t-segcirr", cap="Table I.2: Reaching care with advanced disease")


def f_seggrad():
    global a, ax1, ax2, ax_, b, fig, lab, order
    # Figure in section 'Reaching care with advanced disease': Reaching care. Reads the objects built above.
    order = ["PBI APBD", "PBI APBN", "PPU", "Bukan Pekerja", "PBPU (Mandiri)"]
    lab = ["Regionally\nsubsidised", "Nationally\nsubsidised", "Formal\nworker", "Non-worker", "Self-paying\ninformal"]
    a = segall.set_index("segmen").loc[order]; b = segcirr.set_index("segmen").loc[order]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.4))
    ax1.bar(lab, a["rate_per1000"], color=[RED, AMBER, GREY, TEAL, NAVY], width=0.62)
    ax1.set_ylim(0, a["rate_per1000"].max() * 1.15); ax1.set_ylabel("served per 1,000 members")
    ax1.set_title("Reaching care", fontsize=10.5); ax1.tick_params(axis="x", labelsize=8)
    ax2.bar(lab, b["rate_per100k"], color=[RED, AMBER, GREY, TEAL, NAVY], width=0.62)
    ax2.set_ylim(0, b["rate_per100k"].max() * 1.15); ax2.set_ylabel("cirrhosis per 100,000")
    ax2.set_title("Reaching care with cirrhosis", fontsize=10.5); ax2.tick_params(axis="x", labelsize=8)
    for ax_ in (ax1, ax2):
        ax_.grid(axis="y", color="#e2e8f0"); ax_.set_axisbelow(True)
    fig.suptitle("Both gradients run the same way, and the one for advanced disease is steeper",
                 fontsize=11, fontweight="bold")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the two tables above.")


def t_monseg():
    global ms
    # Table in section 'Being treated once diagnosed': Being treated once diagnosed. Reads x_monitoring_by_segment from data/frozen. Writes outputs/tables/t-monseg.csv.
    ms = D("x_monitoring_by_segment").rename(columns={"seg_lab": "Membership segment", "n": "Hepatitis patients",
                                                      "pct": "Reaching three or more visits, per cent",
                                                      "n_monitored": "Patients reaching the threshold"})
    ms["Membership segment"] = ms["Membership segment"].map(SEGNM)
    tbl(ms, unit="person", basis="sample", prec=2, name="t-monseg", cap="Table I.3: Being treated once diagnosed")


def t_monmodel():
    # Table in section 'Being treated once diagnosed': Being treated once diagnosed. Reads the objects built above. Writes outputs/tables/t-monmodel.csv.
    tbl(model_tbl("x_model_monitoring"), unit="person", basis="sample", prec=3,
        note="Logistic regression among viral hepatitis patients, outcome three or more specialist visits. Bounds are 95 per cent.", name="t-monmodel", cap="Table I.4: Being treated once diagnosed (2)")


def f_monmodel():
    # Figure in section 'Being treated once diagnosed': Being treated once diagnosed. Reads the objects built above.
    forest("x_model_monitoring", "Contributory members are monitored at nearly twice the odds of the subsidised")
    fig_caption(unit="person", basis="sample", note="Solid markers exclude one. Companion values in the table above.")


def t_ci():
    global ct
    # Table: concentration indices of need and care, weighted group mean, with the printed values of the engine beside them. Writes outputs/tables/t-ci.csv.
    ct = ci.rename(columns={"indicator": "Quantity", "concentration_index": "Concentration index"})
    ct["Measures"] = ["need", "care", "care", "care", "care", "need"]
    ct["From an earlier calculation"] = CI_PRINTED["concentration_index"].to_numpy()
    ct["Reading"] = ["exact"] * 6
    ct.loc[ct["Quantity"] == "Care in two or more years", "Reading"] = f"between {CI_MULTI[0]:+.3f} and {CI_MULTI[1]:+.3f}, two readings"
    ct = ct[["Quantity", "Measures", "Concentration index", "Reading", "From an earlier calculation"]]
    tbl(ct.sort_values("Concentration index", ascending=False), unit="person", basis="weighted", prec=4, name="t-ci")


def f_ci():
    global ax, c2, fig, i, v
    # Figure: concentration indices over the five membership segments; the index of care in two or more years is drawn as a range between its two readings.
    c2 = ci.copy()
    c2["kind"] = ["need", "care", "care", "care", "care", "need"]
    c2 = c2.sort_values("concentration_index", na_position="first")
    fig, ax = newfig(9, 4.2)
    for i, r in enumerate(c2.itertuples()):
        col = GREY if r.kind == "need" else RED
        if r.concentration_index == r.concentration_index:
            ax.barh(i, r.concentration_index, color=col, height=0.58)
            ax.text(r.concentration_index + (0.006 if r.concentration_index >= 0 else -0.006), i, f"{r.concentration_index:+.3f}", va="center",
                    ha="left" if r.concentration_index >= 0 else "right", fontsize=9, color="#334155")
        else:
            ax.hlines(i, CI_MULTI[0], CI_MULTI[1], color=col, lw=7)
            ax.text(CI_MULTI[1] + 0.006, i, f"{CI_MULTI[0]:+.3f} to {CI_MULTI[1]:+.3f}", va="center", fontsize=9, color="#334155")
    ax.axvline(0, color="#334155", lw=1.2)
    ax.set_yticks(range(len(c2))); ax.set_yticklabels(c2["indicator"], fontsize=9)
    ax.set_xlim(min(0, c2["concentration_index"].min()) - 0.06, max(c2["concentration_index"].max(), CI_MULTI[1]) + 0.07)
    ax.set_xlabel("concentration index, positive means concentrated among the better-off segments")
    show(fig)


def f_cccurve():
    global ax, cc, fig, r, xs, ys
    # Figure in section 'The concentration curve for specialist monitoring': The poorest quarter of members holds 13 per cent of monitored patients. Reads x_concentration_curve_monitoring from data/frozen.
    cc = D("x_concentration_curve_monitoring")
    fig, ax = newfig(7.6, 5.0)
    xs = [0] + list(cc["cum_pop"] * 100); ys = [0] + list(cc["cum_ind"] * 100)
    ax.plot(xs, ys, marker="o", lw=2.4, color=NAVY, label="specialist monitoring")
    ax.plot([0, 100], [0, 100], lw=1.4, ls="--", color=GREY, label="proportional to membership")
    ax.fill_between(xs, ys, xs, color=RED, alpha=0.08)
    for r in cc.itertuples():
        ax.annotate(SEGNM.get(r.seg_lab, r.seg_lab).replace(" ", "\n"), (r.cum_pop * 100, r.cum_ind * 100),
                    fontsize=7, xytext={"Regionally subsidised": (-66, 8), "Non-worker": (10, -24)}.get(SEGNM.get(r.seg_lab, r.seg_lab), (5, -12)),
                    textcoords="offset points", color="#334155")
    ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    ax.set_xlabel("cumulative per cent of members, poorest segment first")
    ax.set_ylabel("cumulative per cent of monitored patients"); ax.legend(loc="upper left")
    ax.set_title("The poorest quarter of members holds 13 per cent of monitored patients")
    show(fig)
    fig_caption(unit="person", basis="weighted", note="Companion values in the table below.")


def t_cccurve():
    global ccx
    # Table in section 'The concentration curve for specialist monitoring': The concentration curve for specialist monitoring. Reads the objects built above. Writes outputs/tables/t-cccurve.csv.
    cc = D("x_concentration_curve_monitoring")
    ccx = cc.rename(columns={"seg_lab": "Membership segment", "w": "Projected members",
                             "a": "Projected monitored patients", "cum_pop": "Cumulative share of members",
                             "cum_ind": "Cumulative share of monitored patients"})
    ccx["Membership segment"] = ccx["Membership segment"].map(SEGNM)
    tbl(ccx[["Membership segment", "Projected members", "Projected monitored patients",
             "Cumulative share of members", "Cumulative share of monitored patients"]],
        unit="person", basis="weighted", prec=4, name="t-cccurve", cap="Table I.6: The concentration curve for specialist monitoring")


def t_deathseg():
    global ds
    # Table in section 'Who dies once they have cirrhosis': Who dies once they have cirrhosis. Reads x_cirrhosis_death_by_segment from data/frozen. Writes outputs/tables/t-deathseg.csv.
    ds = D("x_cirrhosis_death_by_segment").rename(columns={"seg_lab": "Membership segment",
                                                           "n": "Cirrhosis patients", "pct": "Died, per cent",
                                                           "n_died": "Deaths"})
    ds["Membership segment"] = ds["Membership segment"].map(SEGNM)
    tbl(ds, unit="person", basis="sample", prec=2, name="t-deathseg", cap="Table I.7: Who dies once they have cirrhosis")


def t_deathmodel():
    # Table in section 'Who dies once they have cirrhosis': Who dies once they have cirrhosis. Reads the objects built above. Writes outputs/tables/t-deathmodel.csv.
    tbl(model_tbl("x_model_cirrhosis_death"), unit="person", basis="sample", prec=3,
        note="Logistic regression among cirrhosis and hepatic-failure patients, outcome death during follow-up. Bounds are 95 per cent.", name="t-deathmodel", cap="Table I.8: Who dies once they have cirrhosis (2)")


def f_deathmodel():
    # Computation in section 'Who dies once they have cirrhosis': Who dies once they have cirrhosis. Reads the objects built above.
    forest("x_model_cirrhosis_death", "Self-payers with cirrhosis die at twice the odds of the nationally subsidised")
    fig_caption(unit="person", basis="sample", note="Solid markers exclude one. Companion values in the table above.")


def t_deathisland():
    global di
    # Table in section 'Death by island': Death by island. Reads x_cirrhosis_death_by_island from data/frozen. Writes outputs/tables/t-deathisland.csv.
    di = D("x_cirrhosis_death_by_island").rename(columns={"island_member": "Island group", "n": "Cirrhosis patients",
                                                          "pct": "Died, per cent", "n_died": "Deaths"})
    tbl(di, unit="person", basis="sample", prec=2,
        note="Island is taken from the participant record.", name="t-deathisland", cap="Table I.9: Death by island")


def t_admmodel():
    # Table in section 'Admission runs the other way': Admission runs the other way. Reads the objects built above. Writes outputs/tables/t-admmodel.csv.
    tbl(model_tbl("x_model_admission"), unit="person", basis="sample", prec=3,
        note="Logistic regression across the whole cohort, outcome any inpatient admission. Bounds are 95 per cent.", name="t-admmodel", cap="Table I.10: Admission runs the other way")


def f_admmodel():
    # Computation in section 'Admission runs the other way': Admission runs the other way. Reads the objects built above.
    forest("x_model_admission", "Every contributory segment is admitted at lower odds than the nationally subsidised")
    fig_caption(unit="person", basis="sample", note="Solid markers exclude one. Companion values in the table above.")


def t_blind():
    global bl
    # Table in section 'What a claims record cannot see': What a claims record cannot see. Reads the objects built above. Writes outputs/tables/t-blind.csv.
    bl = pd.DataFrame({
        "What is not observable": [
            "People who never sought care", "Hepatitis tests that returned negative",
            "Antiviral medicines dispensed", "Viral load, fibrosis stage, liver function",
            "Alcohol use", "The individual hospital or clinician",
            "Whether transplantation or palliation was offered"],
        "Consequence for this report": [
            "Every rate is a served rate, not a prevalence",
            "The denominator of the screening cascade is unknown",
            "Treatment is proxied by specialist contact frequency",
            "Clinical indication cannot be held constant beyond the diagnosis code",
            "Alcoholic and non-alcoholic liver disease cannot be separated reliably",
            "No provider-level variation, no volume-outcome analysis",
            "End-of-life care cannot be described"]})
    tbl(bl, unit="limitation", basis="not applicable", prec=0, name="t-blind", cap="Table Q.1: What a claims record cannot see")


def t_provfix():
    # Table: the province code defect, the check, the finding and the treatment. Reads x_province_rate_comparison and x_province_source_agreement. Writes outputs/tables/t-provfix.csv.
    pc_ = D("x_province_rate_comparison").copy()
    top = pc_.reindex(pc_["pct_change"].abs().sort_values(ascending=False).index).iloc[:2]
    ag_ = D("x_province_source_agreement")["pct_agree"].iloc[0]
    pm_ = D("province_code_integrity_member")
    cl_ = pm_.loc[~pm_["transposed"], "share91"]
    pf = pd.DataFrame({
        "Question": ["Which periods are affected", "How the defect shows",
                     "Which source the paper uses", "How much the correction moves a province",
                     "Largest movement", "Patients whose two sources disagree at all"],
        "Answer": ["Participant file of the 2017-2018 edition, and claims of visit years 2017 and 2018",
                   f"The share of the two provinces' records coded 91 is {cl_.min():.1f} to {cl_.max():.1f}% in the clean periods and {pm_.loc[pm_['transposed'], 'share91'].iloc[0]:.1f}% in the affected edition",
                   "The participant record of the most recent edition",
                   f"Less than {np.ceil(pc_['pct_change'].abs().max()):.0f}% for every province",
                   f"{top['prov_name'].iloc[0]}, {top['pct_change'].iloc[0]:.1f}%, then {top['prov_name'].iloc[1]}, {top['pct_change'].iloc[1]:.1f}%",
                   f"{100 - ag_:.2f}%, most of them treated away from their home province"]})
    tbl(pf, name="t-provfix")


def t_artefacts():
    # Table: findings that look like results and are properties of the instrument, each with its section. Reads eng_progression, x_frame_by_edition, eng_emergency_year, eng_util_year, eng_comorbid.
    pg_ = D("eng_progression").iloc[0]
    fr_ = D("x_frame_by_edition").set_index("member_year")["projected_members"]
    em_ = D("eng_emergency_year").set_index("yr")["pct_igd"]
    uy_ = D("eng_util_year"); o_ = uy_[uy_["lvl"] == "fkrtl_out"].set_index("yr")["raw_visits"]
    ob_ = cm_src.set_index("komorbid").loc["Obesitas (E65-68)", "pct"]
    af = pd.DataFrame({
        "Appears to be": [
            "Gatekeeping introduced in 2018",
            f"Cirrhosis developing {int(pg_['median_days_hep_to_cirr'])} days after hepatitis",
            f"Obesity in {ob_:.1f}% of liver patients",
            f"Emergency presentations falling from {em_.loc[2015]:.1f}% to {em_.loc[2024]:.1f}% of claims",
            f"A membership of {fr_['2024'] / 1e6:,.0f} million in 2024",
            "Papua Barat larger than Papua in 2017 and 2018"],
        "Actually is": [
            "The referral link field becoming populated",
            "Two diagnoses recorded in the same episode of care",
            "The rate at which obesity is coded on a liver claim",
            f"A denominator of outpatient claims growing {o_.loc[2024] / o_.loc[2015]:.1f} times",
            "The weight projection to national membership, not a published membership count",
            "A transposition of the two province codes in the released sample"],
        "Where it appears": ["Referral link, referrers, distance and emergency entry", "From hepatitis to cirrhosis", "Other conditions",
                             "Referral link, referrers, distance and emergency entry", "Patients served and the served rate", "Data checks and the province correction"]})
    tbl(af, name="t-artefacts")


def t_small():
    global sm
    # Table in section 'Small numbers and what they forbid': Small numbers and what they forbid. Reads eng_district_prev, eng_hcc_link, eng_prov_suppressed, eng_stable_prev, eng_viral_split from data/frozen. Writes outputs/tables/t-small.csv.
    sm = pd.DataFrame({
        "Quantity": ["Patients with hepatic failure", "Patients with hepatitis C specified",
                     "Patients with both viruses specified", "Patients with a liver cancer code",
                     "Provinces suppressed for fewer than 30 patients",
                     "Districts with fewer than 100 sample patients",
                     "Stable-cohort patients across all ten years"],
        "Sample records": [int(strata.loc[strata["grp"].str.contains("Gagal Hati"), "raw"].iloc[0]),
                           int(D("eng_viral_split").loc[lambda d: d.etiologi.str.contains("HCV"), "raw_pts"].iloc[0]),
                           int(D("eng_viral_split").loc[lambda d: d.etiologi.str.contains(r"\+"), "raw_pts"].iloc[0]),
                           int(D("eng_hcc_link")["n_with_hcc"].iloc[0]),
                           int(len(D("eng_prov_suppressed"))),
                           int((D("eng_district_prev")["raw_pts"] < 100).sum()),
                           int(D("eng_stable_prev")["raw_pts"].max())]})
    tbl(sm, unit="quantity", basis="sample", prec=0, name="t-small", cap="Table Q.4: Small numbers and what they forbid")


def t_vars():
    global vv
    # Table in section 'Case definition and variable derivation': Case definition and variable derivation. Reads the objects built above. Writes outputs/tables/t-vars.csv.
    vv = pd.DataFrame({
        "Concept": ["Participant identity", "Household", "Weight", "Sex", "Date of birth", "Membership segment",
                    "Ward class", "Residence province", "Year of death", "Diagnosis fields", "Secondary diagnosis",
                    "Case-mix group", "Level of care", "Discharge status", "Claim amount, verified and claimed",
                    "Admission and discharge dates", "Facility ownership", "Hospital class", "Referrer type"],
        "Field": ["PSTV01", "PSTV02", "PSTV15", "PSTV05", "PSTV03", "PSTV08", "PSTV07", "PSTV09", "PSTV18",
                  "FKL15A, FKL16, FKL17A, FKL18", "SDX", "FKL19A", "FKL10", "FKL14", "FKL48 and FKL47",
                  "FKL03 and FKL04", "FKL07", "FKL09", "FKL28"],
        "Note": ["Text in the referral file and numeric elsewhere, cast on both sides of every join",
                 "Cluster identifier for design-based variance", "Projects to national membership",
                 "1 male, 2 female", "Age is derived from it",
                 "1 non-worker, 2 nationally subsidised, 3 regionally subsidised, 4 self-paying informal, 5 formal worker",
                 "1, 2, 3 and 9 for missing", "Taken from the participant record, not the claim",
                 "Populated for decedents in recent snapshot years",
                 "Entry and primary are empty in 2015 and 2016", "Multi-code string, matched with a word boundary",
                 "Numeric until the end of 2016 and descriptive text afterwards", "1 outpatient, 2 inpatient",
                 "3 is death", "Verified amount, used for every cost figure; the claimed amount is shown beside it in the table of claimed and verified spending",
                 "Length of stay is their difference", "Value dictionary mapped", "Value dictionary mapped",
                 "Value dictionary mapped, sentinel 98 excluded"]})
    tbl(vv, unit="variable", basis="not applicable", prec=0,
        note="The full concept-year contract is held in data/VARIABLE_CONTRACT.md in the project folder.", name="t-vars", cap="Table M.1: Case definition and variable derivation")


def t_anchorsummary():
    global asum
    # Table in section 'Reproduction of the published statistics': Reproduction of the published statistics. Reads the objects built above. Writes outputs/tables/t-anchorsummary.csv.
    asum = anchor.groupby("gate").agg(values=("anchor_id", "count"),
                                      largest_gap=("pct_gap", lambda s: s.abs().max())).reset_index()
    asum["gate"] = asum["gate"].replace({"in_gate": "Used to fix the specification",
                                         "held_out": "Set aside before the run"})
    asum.columns = ["Anchor set", "Published values", "Largest gap, percentage points"]
    tbl(asum, unit="published value", basis="weighted", prec=2,
        note="Tolerance fixed before the comparison at 0.05 percentage points for a share and 0.5 per cent for a total.", name="t-anchorsummary", cap="Table M.2: Reproduction of the published statistics")


def t_software():
    global sw
    # Table in section 'Missing data, suppression and software': Missing data, suppression and software. Reads the objects built above. Writes outputs/tables/t-software.csv.
    sw = pd.DataFrame({
        "Component": ["First summary tables of the claims", "Extra summary tables and models", "Check against published values",
                      "Claim rows of the cohort (comorbidity and cost)", "Patient table", "Comorbidity from claim rows",
                      "Cost on the verified amount from claim rows", "Report", "Summary tables", "Database"],
        "Material": ["Cleaning and counting of the claims in the database into the summary tables", "Further tables and models written from the same data",
                     "Recalculation of the values published by BPJS Kesehatan about the sample", "Extract of the referral claims of the cohort patients from the database",
                     "Patient-level table taken from the first summary step", "Comorbidity tables from the diagnosis rows of the claims",
                     "Cost tables from the verified amount of the claim rows", "The text, tables and figures of this paper",
                     "95 comma-separated tables and the patient table", "PostgreSQL, schema reguler"],
        "Language": ["R 4.6.1", "R 4.6.1", "R 4.6.1", "R 4.6.1", "R 4.6.1", "Python", "Python", "Quarto with Python", "not applicable", "SQL"]})
    tbl(sw, unit="artefact", basis="not applicable", prec=0,
        name="t-software", cap="Table M.3: Missing data, suppression and software")


def t_costparity():
    global LAB, pv
    # Table: the FKL47 rebuild against the engine's frozen tables, one row per table. Reads PARITY from the cost step. Writes outputs/tables/t-costparity.csv.
    LAB = {"eng_cost_year": "Spending by year", "eng_cirr_cost_year": "Cirrhosis and hepatic-failure spending by year",
           "eng_cost_setting": "Spending by service category", "eng_cbg_top": "Largest case-mix groups",
           "eng_cirr_cost_per_adm": "Cost of a cirrhosis admission", "eng_pareto": "Concentration of spending",
           "x_cost_by_subgroup": "Spending by diagnostic group", "x_lorenz_cost": "Lorenz curve of spending",
           "x_concentration_index": "Concentration index, spending per patient (formula of the earlier calculation)", "x_age_profile": "Spending per patient by age band",
           "x_island_profile": "Spending per patient by island", "x_province_profile": "Spending per patient by province",
           "x_cost_decomposition": "Spending decomposition", "cost_total_bil": "Ten-year spending total",
           "cirr_cost_total_bil": "Cirrhosis and hepatic-failure spending total", "patients_total_cost": "Total cost of each patient",
           "patients_cirr_cost": "Cirrhosis cost of each patient", "claims_in_universe": "Claims that meet the case definition"}
    rows = {LAB.get(k, k): ("yes" if v else "no") for k, v in PARITY.items()}
    for k, v in CI_PARITY.items():
        rows[f"Concentration index of the earlier calculation, {k.lower()}"] = "yes" if v else "no"
    pv = pd.DataFrame({"Table": list(rows), "Same as the first summary table, on the claimed amount": list(rows.values())})
    tbl(pv, name="t-costparity")


def write_workbook():
    # One workbook with every table behind an exhibit, one sheet per table. Writes outputs/NCD-T-04_report_tables.xlsx.
    with pd.ExcelWriter(OUT / "NCD-T-04_report_tables.xlsx") as xw:
        for _k, _d in TABLES.items():
            _d.to_excel(xw, sheet_name=_k[:31], index=False)


# ---- exhibits added for the paper layout ---------------------------------------------------------------------------------
def f_framework():
    # Conceptual figure: the pathway of liver disease (top row) and what a claim record sees of each step (bottom row). Reads nothing.
    from matplotlib.patches import Rectangle, FancyArrowPatch
    fig, ax = plt.subplots(figsize=(9.6, 5.0))
    ax.set_xlim(0, 100); ax.set_ylim(0, 56); ax.axis("off")
    top = ["Infection or\nother cause", "Silent chronic\nliver disease", "Compensated\ncirrhosis", "Decompensation\n(bleeding, ascites,\nhepatic failure)", "Death"]
    xs = [1, 21, 41, 61, 83]
    wid = [16, 16, 16, 19, 14]
    for x, w, t in zip(xs, wid, top):
        ax.add_patch(Rectangle((x, 38), w, 14, facecolor=BLUE if t != "Death" else GREY, edgecolor="black", linewidth=0.9, alpha=0.55))
        ax.text(x + w / 2, 45, t, ha="center", va="center", fontsize=9)
    for a, b in zip(range(4), range(1, 5)):
        ax.add_patch(FancyArrowPatch((xs[a] + wid[a], 45), (xs[b], 45), arrowstyle="-|>", mutation_scale=12, color="black", linewidth=1))
    ax.text(1, 54.5, "Pathway of the disease (conceptual, not an estimated model)", fontsize=9.5, fontweight="bold", ha="left")
    bottom = [(21, 16, "Test and diagnosis\n(a negative test\nmakes no claim)"), (41, 16, "Primary care\ncontact or hospital\noutpatient visit"),
              (61, 19, "Admission with a\ndecompensation code"), (83, 14, "Discharge status\nor membership\nrecord of death")]
    for x, w, t in bottom:
        ax.add_patch(Rectangle((x, 8), w, 14, facecolor="white", edgecolor="black", linewidth=0.9))
        ax.text(x + w / 2, 15, t, ha="center", va="center", fontsize=8.5)
        ax.add_patch(FancyArrowPatch((x + w / 2, 37.6), (x + w / 2, 22.4), arrowstyle="-|>", mutation_scale=10, color=TEAL, linewidth=1, linestyle="--"))
    ax.add_patch(Rectangle((1, 8), 16, 14, facecolor="#f1f5f9", edgecolor=GREY, linewidth=0.9, linestyle="--"))
    ax.text(9, 15, "Not recorded:\nmedicines, laboratory\nresults, screening", ha="center", va="center", fontsize=8.2, color="#334155")
    ax.text(1, 2.2, "What a JKN claim records at each step. Membership segment, island and province shape access to every step.", fontsize=8.8, ha="left", color="#334155")
    show(fig)


def t_hypotheses():
    # Table: the seven hypotheses, the claims pattern that supports each, and the data that would test it directly. Static text.
    rows = [
        ("H1", "Late detection: most patients first appear in hospital, and most recorded cirrhosis already carries a decompensation marker.",
         "A large share of patients with referral claims only; a decompensated majority among patients with cirrhosis.", "Testing and screening records; stage at first diagnosis from clinical records."),
        ("H2", "The served burden follows the scheme: the growth in patients is largely the growth in membership.",
         "A served rate per member on a moving base that changes much less than the number of patients.", "Member-year file with province, segment and age of each member in each year."),
        ("H3", "Viral hepatitis is detected faster than cirrhosis.",
         "A faster rise in patients with a viral hepatitis code than in patients with a cirrhosis code.", "Testing volumes and positive results by year."),
        ("H4", "Specialist care is not continuous: few hepatitis patients show the visit pattern that monitored treatment requires.",
         "Many patient-years without a specialist visit; few patient-years with many visits; long gaps between contacts.", "Dispensing records for antiviral medicines and laboratory results."),
        ("H5", "An access gradient: subsidised members are under-represented among patients and their patients carry more advanced disease at first record.",
         "A representation index below one for subsidised segments; a higher share of advanced disease among their patients.", "Registry or survey measures of liver disease by segment; first test by segment."),
        ("H6", "Cost follows admissions and is concentrated in a small share of patients.",
         "A large share of spending in admissions; a large share of spending in the top tenth of patients.", "Unit costs of outpatient care and of treatment."),
        ("H7", "Served rates are lowest in eastern Indonesia, and province must come from the participant record.",
         "A lower served rate in Maluku and Papua; a change in every province rate when the source of province changes.", "A member-year file with province by year."),
    ]
    tbl(pd.DataFrame(rows, columns=["Hypothesis", "Statement", "Pattern in the claims that supports it", "Data needed to test it directly"]), name="t-hypotheses")


def t_assumptions():
    # Table: the assumptions of the analysis and the reading each allows. Static text.
    rows = [
        ("A claim is a served patient", "Every count is a count of coded claims; a served rate is a floor under the disease and describes access as well as occurrence."),
        ("The weight projects the sample to all members", "Projected numbers hold when the sample is a random household draw; no post-stratification is applied."),
        ("Household is the clustering unit", "Intervals are linearised over households; a variance ratio shows how far weight-only intervals mislead."),
        ("Province comes from the participant record", "Provinces are comparable across years; the claim province is a province of treatment."),
        ("Visits stand in for treatment", "Specialist outpatient visits are a proxy for monitored treatment; the claims cannot show medicines."),
        ("Segment is a proxy for socio-economic position", "Differences between segments are differences between types of membership; income is not observed."),
        ("Associations are not causes", "Models report adjusted associations within a defined group; no effect of segment or island on outcome is estimated."),
        ("Cost is the verified amount", "Spending excludes claims without a positive amount and is not adjusted for inflation."),
    ]
    tbl(pd.DataFrame(rows, columns=["Assumption", "Reading it allows"]), name="t-assumptions")


def t_cigroups():
    # Table: the weighted group means behind the concentration indices (share of patients in each segment with the characteristic). Reads CI_FRAME. Writes outputs/tables/t-cigroups.csv.
    d = CI_FRAME[CI_FRAME["seg_lab"].isin(EQ.SEG_RANK)].copy()
    d["r"] = d["seg_lab"].map(EQ.SEG_RANK)
    rows = []
    for r, g in d.groupby("r"):
        w = g["w"].to_numpy(float)
        rows.append({"Membership segment": SEGNM[g["seg_lab"].iloc[0]], "Projected patients": float(w.sum()),
                     "Cirrhosis or hepatic failure, %": 100 * np.average(g["cirr"], weights=w),
                     "Any admission, %": 100 * np.average(g["inp"], weights=w),
                     "Three or more specialist visits, %": 100 * np.average(g["monitored"], weights=w),
                     "Died during follow-up, %": 100 * np.average(g["died"], weights=w),
                     "Spending per patient, million rupiah": np.average(g["cost"], weights=w) / 1e6})
    tbl(pd.DataFrame(rows), prec=1, name="t-cigroups")


def t_corrections():
    # Table: corrections of the earlier text and figures, the printed value and the value now shown. The printed values are those of the
    # edition of 8 November 2026; the new values are computed from the tables above. Writes outputs/tables/t-corrections.csv.
    ci_n = D("x_concentration_index").set_index("indicator")["concentration_index"]
    cr = D("x_concentration_curve_monitoring")
    rp_ = D("eng_repr_index"); rp_ = rp_[rp_["char"] == "Segmentasi (Membership)"].set_index("level")["repr"]
    vb_ = D("eng_hep_visits_band").set_index("band")["n_ptyr"]; tot_ = vb_.sum()
    hh = D("eng_hbv_hcv_year"); bc_ = hh["raw_hbv"] / hh["raw_hcv"]
    ap_ = D("x_age_profile").set_index("age_band")["pct_died"]
    s3 = lambda v: f"{v:+.3f}"
    rows = [
        ("Concentration index, any cirrhosis or hepatic failure", "+0.056", s3(ci_n["Any cirrhosis or hepatic failure"]), "The group mean was the unweighted sum of the characteristic in the segment; the weighted mean is used."),
        ("Concentration index, any inpatient admission", "+0.137", s3(ci_n["Any inpatient admission"]), "Same fault."),
        ("Concentration index, three or more specialist visits", "+0.256", s3(ci_n["Three or more specialist visits"]), "Same fault; the visits are counted from the raw claims."),
        ("Concentration index, care in two or more years", "+0.262", f"between {s3(CI_MULTI[0])} and {s3(CI_MULTI[1])}", "Same fault; the years of primary care contacts are not in the folder, so the index is given under two readings."),
        ("Concentration index, spending per patient", "+0.194", s3(ci_n["Spending per patient"]), "Same fault; spending is the verified amount."),
        ("Concentration index, died during follow-up", "+0.078", s3(ci_n["Died during follow-up"]), "Same fault."),
        ("Representation index of self-paying informal members", "1.28", f"{rp_['PBPU (Mandiri)']:.2f}", "The text quoted a value that the table did not carry."),
        ("Representation index of non-workers", "slightly above one", f"{rp_['Bukan Pekerja']:.2f}", "Same cause."),
        ("Share of hepatitis patient-years with three or more specialist visits", "37.4% of patient-years",
         f"{100 * (vb_['3-5 (rutin)'] + vb_['6-11 (intensif)'] + vb_['12+ (sangat intensif)']) / tot_:.1f}% of patient-years", "The printed share is the share among patient-years with at least one visit."),
        ("Share of hepatitis patient-years with no specialist visit", "two in five", f"{100 * vb_['0 (tak ada rawat jalan)'] / tot_:.1f}%", "The printed words did not match the table."),
        ("Range of the ratio of recorded hepatitis B to hepatitis C", "6.9 to 11.4", f"{bc_.min():.1f} to {bc_.max():.1f}", "Recomputed from the sample counts of the table."),
        ("Death during follow-up by age", "rises with age without exception", f"{ap_.loc['65-74']:.1f}% at 65 to 74 and {ap_.loc['75+']:.1f}% at 75 and above", "The table shows a plateau after 65 years."),
        ("Denominator of the referral link, the referring facility and the distance of referral", "liver referral claims",
         "hospital claims of cohort patients, whatever the diagnosis", "The engine tables are built on all hospital claims of the patients in the cohort; no number changes."),
        ("Comparisons with musculoskeletal disease, a stable cohort of 142 people, 9,504,122 referral visits", "quoted", "not quoted",
         "The figures are not computed in the folder; they are removed from the text."),
        ("Statements from outside the data without a source (timing of progression of hepatitis B, toxicity of tuberculosis treatment, cure of hepatitis C, hepatitis B in poorer populations)", "quoted", "not quoted",
         "A statement from outside the data needs a checked source; none was found for these."),
    ]
    tbl(pd.DataFrame(rows, columns=["Item", "Printed", "Now", "Reason"]), name="t-corrections")


def t_codemap():
    # Table: every file of the analysis, what it does, what it reads and what it writes. Static text.
    rows = [
        ("report_liver_hepatitis_EN.qmd, sections/*.qmd", "The paper: runs the steps below, draws the exhibits and writes the text", "The files below", "report_liver_hepatitis_EN.html"),
        ("py/exhibits.py", "Reads the aggregate tables, rebuilds cost and comorbidity from the raw claims, draws every figure and table, writes the numbers behind each table", "data/frozen/, data/raw/, geo/", "outputs/tables/*.csv, outputs/NCD-T-04_report_tables.xlsx"),
        ("py/cost_fkl48.py", "Cost tables on the verified amount, with the run on the claimed amount that must return the engine tables", "data/raw/livrtl_dx.csv.gz, data/frozen/", "Nothing"),
        ("py/comorbidity.py", "Comorbidity tables from the diagnosis rows (an empty diagnosis field is not a diagnosis)", "data/raw/livrtl_dx.csv.gz", "Nothing"),
        ("py/equity_fix.py", "Concentration indices with the weighted group mean, and the check that the printed formula returns the printed values", "The patient frame, the raw claims", "Nothing"),
        ("py/number_register.py", "Registers every number quoted in the text, with the external figures and their sources; prints the run information", "The tables of exhibits.py", "outputs/_numbers.csv"),
        ("py/arc_mpl.py, py/arc_report_quarto.css, py/_arc/arc-report.scss, py/mobile_toc.html, py/apa.csl", "Chart style, page style, contents panel on phones and reference style", "Nothing", "Nothing"),
        ("_quarto.yml, py/inline_css.py", "Options of the page, and the step that inlines the theme stylesheets after rendering", "Nothing", "The inlined html"),
        ("references.bib", "The sources cited in the paper", "Nothing", "Nothing"),
        ("R/00_extract.R", "Database step, run once by an authorised person: reads the referral claims of the cohort patients (SELECT only)", "PostgreSQL database (password from PGPASSWORD or ~/.pgpass)", "data/raw/livrtl_dx.csv.gz, data/raw/member_province.csv.gz, data/raw/extract_log.csv"),
        ("R/00b_freeze_patient_frame.R", "Freezes the patient table of the engine bundle", "The engine bundle", "data/frozen/liver_jkn_aggregates/pt_frame.csv.gz"),
        ("R/sql_engine/01_engine_liver_hepatitis.R, 02_analysis_extras.R, 03_anchor_check.R", "The database engine that wrote the aggregate tables, the extra tables and models, and the reproduction of the published values (kept for the record, not run by the render)", "PostgreSQL (when run)", "The aggregate tables (when run)"),
        ("data/frozen/liver_jkn_aggregates/", "The 95 aggregate tables of the engine run of 5 September 2026 and the frozen patient table", "Nothing", "Nothing"),
        ("data/published_values.csv, data/exhibit_map.csv", "The 66 values published by BPJS Kesehatan about the sample; where each exhibit of the earlier edition is now", "Nothing", "Nothing"),
        ("geo/", "Province boundaries for the maps", "Nothing", "Nothing"),
    ]
    tbl(pd.DataFrame(rows, columns=["File", "What it does", "Reads", "Writes"]), name="t-codemap")


def t_revisions():
    # Table: the editions of this paper, one row each, what changed. Static text.
    rows = [
        ("1", "2 August 2026", "First edition."),
        ("2", "5 September 2026", "Depth rebuild: the reproduction of 66 published values, the specification band of the case definition, household-clustered intervals, the corrected province geography, and the access and outcome models."),
        ("3", "8 September 2026", "Reproducible edition: the engine and its aggregate tables deposited with a checksum and the package versions."),
        ("4", "7 November 2026", "House layout with a question box and tabs for each pillar. The folder holds the database engine, the aggregate tables and the raw-row extract. Pillar G recomputed: the share of each condition over the patients with referral claims, and the count of conditions from the diagnosis rows."),
        ("5", "8 November 2026", "Every cost figure on the verified amount (FKL48) in place of the claimed amount (FKL47), rebuilt from the raw claims after the same code on the claimed amount returned the earlier tables; sentences that did not match their table corrected."),
        ("6", "19 November 2026", "Rewritten as a paper in the house style of the impact report of the free health screening: an abstract, seven research questions with hypotheses, data, methods, results by question, discussion, data still required, answers, checked references, a code map and this table. English only; the earlier layout by pillar is archived. All exhibits of edition 5 are kept (Appendix A.3). Concentration indices recomputed with the weighted group mean (A.2). Labels of the denominators of the referral link, the referring facility and the distance of referral corrected. The writing follows the directorate rules of 18 November 2026, and a language pass by Codex Luna was read against the earlier text."),
        ("7", "22 November 2026", "Reader language: builder terms and references to builder appendices removed from the reader's text; no number changed."),
        ("8", "26 November 2026", "English wording revised throughout under the ARC Editorial Standard (substantive prose edit). Numbers, exhibits and pages unchanged."),
    ]
    tbl(pd.DataFrame(rows, columns=["Edition", "Date", "What changed"]), name="t-revisions")


def t_exhibitmap():
    # Table: where each exhibit of the earlier edition is now. Reads data/exhibit_map.csv. Writes outputs/tables/t-exhibitmap.csv.
    m = pd.read_csv(ROOT / "data" / "exhibit_map.csv")
    m = m[m["old_label"] != "t-corrections"].copy()
    m["Now"] = ["@" + n for n in m["new_label"]]
    m = m.rename(columns={"edition_5_number": "Earlier number", "edition_5_title": "Earlier title", "where": "Section"})
    tbl(m[["Earlier number", "Earlier title", "Now", "Section"]], name="t-exhibitmap")
