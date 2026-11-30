"""Write the cost tables of NCD-T-04 on the verified amount (FKL48) as files, for the hepatitis flagship NCD-FL-04
(DIR-FLAGSHIP ask of 24 Nov 2026, <internal path>).

The report itself already shows these tables: py/exhibits.py rebuilds every cost table with py/cost_fkl48.py, first on
FKL47 (which must give the engine's frozen tables back) and then on FKL48, and shows the FKL48 tables. Those FKL48 tables
were only held in memory during the render; the files under outputs/ and data/frozen/ are the engine's FKL47 tables. This
script runs the same two steps and writes the FKL48 tables to outputs/fkl48/, aggregates only, beside the old files, which
it does not change.

    python3 py/export_fkl48_tables.py        (run from the analysis folder)
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))
import cost_fkl48 as CF  # noqa: E402

FROZEN = ROOT / "data" / "frozen" / "liver_jkn_aggregates"
RAW = ROOT / "data" / "raw"
OUT = ROOT / "outputs" / "fkl48"


def frozen(name):
    return pd.read_csv(FROZEN / f"{name}.csv")


def main():
    cl = CF.read_claims(RAW / "livrtl_dx.csv.gz")
    prov = pd.read_csv(RAW / "member_province.csv.gz", dtype={"pid": str})
    pt = pd.read_csv(FROZEN / "pt_frame.csv.gz", dtype={"pid": str})
    fz = {n: frozen(n) for n in list(CF.TOL) + ["eng_geo_prov"]}
    fz_private = dict(fz, _pt=pt, _cost_total_bil=float(np.nansum(pt["total_cost"] * pt["w"]) / 1e9),
                      _cirr_cost_total_bil=float(np.nansum(pt["cirr_cost"] * pt["w"]) / 1e9))

    claimed = CF.build(cl, pt, fz, "FKL47", prov)                     # step 1: parity with the engine
    par = CF.parity(claimed, fz_private)
    if claimed["_universe_claims"] != CF.EXPECTED_CLAIMS_IN_UNIVERSE:
        par["claims_in_universe"] = False
    bad = [k for k, v in par.items() if not v]
    if bad:
        sys.exit("FKL47 rebuild does not match the engine's frozen tables, nothing written: " + ", ".join(bad))

    verified = CF.build(cl, pt, fz, "FKL48", prov)                    # step 2: the verified amount
    OUT.mkdir(parents=True, exist_ok=True)
    written = []
    for name, df in verified.items():
        if isinstance(df, pd.DataFrame) and not name.startswith("_"):
            df.to_csv(OUT / f"{name}.csv", index=False)
            written.append(name)

    # per-patient and per-admission means, FKL47 against FKL48, by year (what chapter 9 and 11 of the flagship print)
    rows = []
    for amt, t in (("FKL47", claimed), ("FKL48", verified)):
        cy = t["eng_cost_year"].set_index("yr")
        dec = t["x_cost_decomposition"].set_index("yr")
        adm = t["eng_cirr_cost_per_adm"].set_index("yr")
        for yr in cy.index:
            rows.append({"amount": amt, "yr": yr,
                         "total_bil_idr": cy.at[yr, "total_bil_idr"],
                         "mean_cost_per_claim": cy.at[yr, "mean_cost"],
                         "cost_per_patient_juta": dec.at[yr, "cost_per_patient_juta"] if yr in dec.index else np.nan,
                         "mean_cost_per_cirrhosis_admission": adm.at[yr, "mean_cost_per_adm"] if yr in adm.index else np.nan,
                         "median_cost_per_cirrhosis_admission": adm.at[yr, "median_cost_per_adm"] if yr in adm.index else np.nan})
    means = pd.DataFrame(rows)
    means.to_csv(OUT / "means_fkl47_vs_fkl48.csv", index=False)

    # empty, zero or partial: how many universe claims carry a usable amount on each column
    cov = pd.DataFrame([{"amount": a, "universe_claims": t["_universe_claims"], "claims_with_amount_above_zero":
                         t["_claims_with_amount"]} for a, t in (("FKL47", claimed), ("FKL48", verified))])
    cov.to_csv(OUT / "coverage_fkl47_vs_fkl48.csv", index=False)
    print("parity FKL47: all", len(par), "checks pass; FKL48 tables written:", len(written))
    print(cov.to_string(index=False))
    print(means[means.yr == means.yr.max()].to_string(index=False))


if __name__ == "__main__":
    main()
