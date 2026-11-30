"""Concentration indices of the liver paper, with the weighted group mean.

The engine of 5 September 2026 (R/sql_engine/02_analysis_extras.R, function ci_of) wrote the group mean as
`y = sum(x * w) / sum(w)` inside a summarise() that had just redefined `w` as the group total, so `y` was the unweighted
SUM of x in the group, not its weighted mean. All six printed indices came from that reading (the printed values are kept in
data/frozen as x_concentration_index and are reproduced below with `weighted=False`). Here every index uses the weighted group
mean, so that the index is 2 * sum(p * (cumulative share - 0.5) * y) / sum(p * y) over the five membership segments ranked
from nationally subsidised (poorest) to formal-sector worker.

Four indices (cirrhosis or hepatic failure, any admission, spending per patient, death) come from the frozen patient frame;
`monitored` (three or more outpatient referral claims) is counted from the raw claim rows. `Care in two or more years` needs the
first and last year of every contact including primary care, which are not in this folder for the patients with primary-care
rows, so it is given under two readings (see multi_readings)."""
import numpy as np
import pandas as pd

SEG_RANK = {"PBI APBN": 1, "PBI APBD": 2, "Bukan Pekerja": 3, "PBPU (Mandiri)": 4, "PPU": 5}


def _rnd(x, d=4):
    return float(np.sign(x) * np.floor(np.abs(x) * 10 ** d + 0.5 + 1e-7) / 10 ** d)


def conc_index(d, num, weighted=True):
    """Concentration index of the 0/1 or amount column `num` over the five membership segments."""
    d = d[d["seg_lab"].isin(SEG_RANK)]
    rows = []
    for r, g in d.assign(r=d["seg_lab"].map(SEG_RANK)).groupby("r"):
        W = g["w"].sum()
        x = g[num].astype(float).to_numpy()
        y = np.sum(x * (g["w"].to_numpy() if weighted else W)) / W
        rows.append((r, W, y))
    t = pd.DataFrame(rows, columns=["r", "w", "y"]).sort_values("r")
    p = t["w"] / t["w"].sum()
    cw = p.cumsum() - p / 2
    return _rnd(2 * np.sum(p * (cw - 0.5) * t["y"]) / np.sum(p * t["y"]))


def patient_frame(pt, universe):
    """The patient frame with the indicator columns. `pt`: pid, w, seg_lab, any_cirr, any_inp, dyear, total_cost (the amount
    being used). `universe`: the case-rule referral claims (pid, yr, lvl)."""
    d = pt.copy()
    d["cirr"] = d["any_cirr"].astype(float)
    d["inp"] = d["any_inp"].astype(float)
    d["died"] = d["dyear"].notna().astype(float)
    d["cost"] = d["total_cost"].fillna(0.0)
    n_out = universe[universe["lvl"] == "fkrtl_out"].groupby("pid").size()
    d["monitored"] = (d["pid"].map(n_out).fillna(0) >= 3).astype(float)
    yrs = universe.groupby("pid")["yr"].agg(["min", "max"])
    ymin, ymax = d["pid"].map(yrs["min"]), d["pid"].map(yrs["max"])
    has_ref = ymin.notna()
    multi_ref = (ymax > ymin).astype(float)
    d["multi_hospital_years"] = multi_ref                                           # reading A: hospital years only
    d["multi_primary_as_two"] = np.where(has_ref, multi_ref, 1.0)                    # reading B: patients seen only in primary care count as in contact in two years
    return d


LABELS = {"cirr": "Any cirrhosis or hepatic failure", "inp": "Any inpatient admission",
          "monitored": "Three or more specialist visits", "cost": "Spending per patient", "died": "Died during follow-up"}


def corrected_table(d):
    """The five exact indices, weighted group mean, and the two readings of the sixth."""
    rows = {LABELS[k]: conc_index(d, k) for k in LABELS}
    a = conc_index(d, "multi_hospital_years")
    b = conc_index(d, "multi_primary_as_two")
    return rows, (min(a, b), max(a, b))


def printed_check(d):
    """The printed indices (weighted=False) from the same frame: a check that the frame reads the engine's way."""
    return {LABELS[k]: conc_index(d, k, weighted=False) for k in LABELS}
