"""Register of every number quoted in the text of the liver paper.

Each number is computed once here from the tables of exhibits.py (or, for a figure from outside the data, written once with its
source in the comment on the same line) and the text prints it with an inline expression such as `{python} N.srv24`. A key that
is not registered stops the render, so no number in the text can be typed by hand. The register is written to outputs/_numbers.csv
at the end of the render."""
import csv
import re
import numpy as np
import pandas as pd
import exhibits as X
from exhibits import D, OUT

_REG = {}


class _Register:
    def __getattr__(self, key):
        if key.startswith("__") or key not in _REG:
            raise AttributeError(f"number not registered before use: {key}")
        return _REG[key][1]

    def value(self, key):
        return _REG[key][0]


N = _Register()


# Rule of 10: a registered count of 1 to 9 prints as "fewer than 10", unless its key is a number that is not a count of
# people (a median of days, a figure of another source). paper/disclosure/gate.py checks the rendered paper as well.
SDC_KEEP = {"dec_los_med", "ext_liver_deaths_m", "mon_median"}
_SMALL = re.compile(r"^\s*([1-9]|one|two|three|four|five|six|seven|eight|nine|single)\s*$", re.I)


def num(key, value, text):
    if (key not in SDC_KEEP and isinstance(value, (int, float, np.integer, np.floating)) and 1 <= value < 10
            and float(value).is_integer() and isinstance(text, str) and _SMALL.match(text)):
        text = "fewer than 10"
    if key in _REG:
        raise KeyError(f"number registered twice: {key}")
    _REG[key] = (value, text)
    return text


def write_numbers():
    """Write the register to outputs/_numbers.csv (key, value, text)."""
    with open(OUT / "_numbers.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["number", "value", "text"])
        for k in sorted(_REG):
            v, t = _REG[k]
            w.writerow([k, v, t])


# formats -------------------------------------------------------------------------------------------------------------
def I(x):  return f"{x:,.0f}"                       # 27,191
def F(x, d=1):  return f"{x:,.{d}f}"                # 12.3
def P(x, d=1):  return f"{x:,.{d}f}%"               # 12.3%   (x already in per cent)
def S(x, d=3):  return f"{x:+.{d}f}"                # +0.070
def T(x, d=1):  return f"IDR {x / 1e3:,.{d}f} trillion"   # x in billion rupiah
def B(x, d=0):  return f"IDR {x:,.{d}f} billion"          # x in billion rupiah
def M(x, d=1):  return f"IDR {x:,.{d}f} million"          # x in million rupiah
def R(x):  return f"IDR {x:,.0f}"                   # rupiah


def reg(key, value, fmt=I, d=None):
    text = fmt(value) if d is None else fmt(value, d)
    return num(key, float(value) if isinstance(value, (int, float, np.integer, np.floating)) else value, text)


# =====================================================================================================================
# Figures from outside the data, each with its source (the text cites the source with the same number)
# =====================================================================================================================
reg("ext_liver_deaths_m", 2, I)               # Devarbhavi 2023: liver disease accounts for two million deaths annually
reg("ext_liver_deaths_pct", 4, P, 0)          # Devarbhavi 2023: 4% of all deaths worldwide
reg("ext_viral_deaths_m", 1.3, F)             # WHO news release 9 April 2024 on the 2024 Global hepatitis report: 1.3 million deaths per year
reg("ext_hbsag_m", 257.5, F)                  # Polaris Observatory 2023: 257.5 million people HBsAg positive in 2022
reg("ext_hbv_dx_m", 36.0, F)                  # Polaris Observatory 2023: 36.0 million diagnosed
reg("ext_hbv_tx_m", 6.8, F)                   # Polaris Observatory 2023: 6.8 million on treatment
reg("ext_hbv_elig_m", 83.3, F)                # Polaris Observatory 2023: 83.3 million eligible for treatment
reg("ext_apac_deaths_pct", 62.6, P)           # Sarin 2020 (Lancet Gastroenterol Hepatol Commission): Asia-Pacific share of global liver deaths in 2015
reg("ext_apac_hbv_cirr", 50, P, 0)            # Sarin 2020: chronic HBV caused more than half of cirrhosis deaths in the region
reg("ext_aclf28_with", 33.9, P)               # Moreau 2013: 28-day mortality with acute-on-chronic liver failure at enrolment
reg("ext_aclf28_without", 1.9, P)             # Moreau 2013: 28-day mortality without acute-on-chronic liver failure
reg("ext_aclf_n", 1343, I)                    # Moreau 2013: hospitalised patients with cirrhosis and acute decompensation, 29 liver units in 8 European countries
reg("ext_lapointe_spec_lo", 91, P, 0)         # Lapointe-Shaw 2018: specificity of a single hospital diagnostic code for cirrhosis, low end of the range
reg("ext_lapointe_spec_hi", 96, P, 0)         # Lapointe-Shaw 2018: high end of that range
reg("ext_lapointe_dec_lo", 88, P, 0)          # Lapointe-Shaw 2018: sensitivity of the most sensitive algorithm for decompensated cirrhosis, low end of the range
reg("ext_lapointe_dec_hi", 99, P, 0)          # Lapointe-Shaw 2018: high end of that range

# =====================================================================================================================
# Data and methods
# =====================================================================================================================
flow = D("eng_cohort_flow").iloc[0]
reg("n_member", flow["member_cohort"])
reg("n_cohort", flow["analytic_cohort"])
reg("n_rtl", flow["liver_dx_pts"])
reg("n_fktp", flow["fktp_liver_pts"])
reg("n_cirr", flow["cirr_pts"])
fr = D("x_frame_by_edition").set_index("member_year")["projected_members"]
reg("members_2015", fr["2015-2016"] / 1e6, F, 1); _REG["members_2015"] = (fr["2015-2016"], f"{fr['2015-2016'] / 1e6:,.1f} million")
_REG["members_2024"] = (fr["2024"], f"{fr['2024'] / 1e6:,.1f} million")
reg("frame_growth", 100 * (fr["2024"] / fr["2015-2016"] - 1), P, 0)
reg("weight_sum_m", D("anchor_variants").set_index("anchor").loc["weight scale", "value"] / 1e6, F, 0)
sb = D("x_specification_band").set_index("specification")
reg("band_entry", sb.loc["Entry diagnosis only", "patients"])
reg("band_all", sb.loc["Any diagnosis field or a secondary diagnosis (adopted)", "patients"])
reg("band_ratio", sb.loc["Any diagnosis field or a secondary diagnosis (adopted)", "patients"] / sb.loc["Entry diagnosis only", "patients"], F, 1)
an = D("anchor_results")
reg("anchor_n", len(an))
reg("anchor_spec", int((an["gate"] == "in_gate").sum()))
reg("anchor_held", int((an["gate"] != "in_gate").sum()))
reg("anchor_maxgap", float(an["pct_gap"].abs().max()), F, 2)
de = D("x_design_effect").set_index("indicator")["deff"]
reg("deff_hepfail", de["any_hepfail"], F, 2)
reg("deff_cirr", de["any_cirr"], F, 2)
_REG["deff_lo_hi"] = (None, f"{min(de['any_inp'], de['any_fktp'], de['any_viral']):.2f} to {max(de['any_inp'], de['any_fktp'], de['any_viral']):.2f}")
pm = D("province_code_integrity_member")
clean = pm.loc[~pm["transposed"], "share91"]
reg("papua_clean_lo", clean.min(), P); reg("papua_clean_hi", clean.max(), P)
reg("papua_flip", pm.loc[pm["transposed"], "share91"].iloc[0], P)
reg("prov_agree", D("x_province_source_agreement")["pct_agree"].iloc[0], P, 2)
reg("prov_disagree", 100 - D("x_province_source_agreement")["pct_agree"].iloc[0], P, 2)
sp = D("eng_prov_suppressed").iloc[0]
num("supp_prov", sp["prov_name"], sp["prov_name"]); reg("supp_n", sp["raw_pts"])
st = D("eng_strata_patient")
_n = dict(zip(st["grp"], st["raw"]))
reg("n_hepfail", _n["Gagal Hati / Hepatic Failure (K72)"])
vs = D("eng_viral_split").set_index("etiologi")
reg("n_hcv", vs.loc["Hepatitis C (HCV)", "raw_pts"])
reg("n_both", vs.loc["HBV + HCV", "raw_pts"])
# cost counts used in the methods
reg("n_rule_claims", X.CLAIMED["_universe_claims"])
reg("n_claims_claimed", X.N_AMOUNT_CLAIMS[0])
reg("n_claims_verified", X.N_AMOUNT_CLAIMS[1])

# =====================================================================================================================
# RQ1: size, trend and composition
# =====================================================================================================================
pt_y = D("eng_prev_year_total").set_index("yr")
sry = D("x_served_rate_year").set_index("yr")
reg("srv15", pt_y.loc[2015, "wt_pts"]); reg("srv24", pt_y.loc[2024, "wt_pts"])
reg("raw15", pt_y.loc[2015, "raw_pts"]); reg("raw24", pt_y.loc[2024, "raw_pts"])
reg("srv_fold", pt_y.loc[2024, "wt_pts"] / pt_y.loc[2015, "wt_pts"], F, 1)
reg("rate_fixed15", sry.loc[2015, "rate_fixed_frame"], F, 1); reg("rate_fixed24", sry.loc[2024, "rate_fixed_frame"], F, 1)
reg("rate_fixed_fold", sry.loc[2024, "rate_fixed_frame"] / sry.loc[2015, "rate_fixed_frame"], F, 2)
for _y in (2015, 2019, 2021, 2024):
    reg(f"rate_moving{_y % 100:02d}" if _y != 2015 else "rate_moving15", sry.loc[_y, "rate_moving_frame"], F, 1)
reg("rate_moving_fold", sry.loc[2024, "rate_moving_frame"] / sry.loc[2015, "rate_moving_frame"], F, 2)
reg("rate_moving_gain", 100 * (sry.loc[2024, "rate_moving_frame"] / sry.loc[2015, "rate_moving_frame"] - 1), P, 0)
inc = D("eng_incidence").set_index("yr")["wt_new"]
for _y in (2016, 2019, 2021, 2024):
    reg(f"new{_y % 100:02d}", inc.loc[_y], I)
hp = D("eng_hep_prev_year").set_index("yr")["wt_pts"]; cp = D("eng_cirrhosis_prev_year").set_index("yr")["wt_pts"]
reg("hep15", hp.loc[2015]); reg("hep24", hp.loc[2024]); reg("hep_fold", hp.loc[2024] / hp.loc[2015], F, 1)
reg("cirr15", cp.loc[2015]); reg("cirr24", cp.loc[2024]); reg("cirr_gain", 100 * (cp.loc[2024] / cp.loc[2015] - 1), P, 0)
stb = D("eng_stable_prev")["raw_pts"]
reg("stable_min", stb.min()); reg("stable_max", stb.max())
sm = st.set_index("grp")["pct_w"]
reg("strata_other", sm["Penyakit Hati Lainnya (K71/K73/K75-K77)"], P)
reg("strata_viral", sm["Hepatitis Virus (B15-B19)"], P)
reg("strata_cirr", sm["Sirosis & Fibrosis Hati (K70/K74)"], P)
reg("strata_fail", sm["Gagal Hati / Hepatic Failure (K72)"], P)
reg("strata_adv", sm["Sirosis & Fibrosis Hati (K70/K74)"] + sm["Gagal Hati / Hepatic Failure (K72)"], P)
reg("virus_b", vs.loc["Hepatitis B (HBV)", "pct"], P); reg("virus_c", vs.loc["Hepatitis C (HCV)", "pct"], P)
reg("virus_both", vs.loc["HBV + HCV", "pct"], P); reg("virus_a", vs.loc["Hepatitis A (akut)", "pct"], P)
reg("virus_unspec", vs.loc["Virus tak dispesifikasi (B18/B19)", "pct"], P)
hc = D("eng_hbv_hcv_year"); _bc = hc["raw_hbv"] / hc["raw_hcv"]
reg("bc_ratio_min", _bc.min(), F, 1); reg("bc_ratio_max", _bc.max(), F, 1)

# =====================================================================================================================
# RQ2: profile
# =====================================================================================================================
rp = D("eng_repr_index")
def _rp(char, level, col): return float(rp[(rp["char"] == char) & (rp["level"] == level)][col].iloc[0])
reg("male_pat", _rp("Jenis Kelamin", "Laki-laki", "Overall"), P); reg("male_gen", _rp("Jenis Kelamin", "Laki-laki", "GeneralPop"), P)
reg("a4059_pat", _rp("Kelompok Usia", "40-59", "Overall"), P); reg("a4059_gen", _rp("Kelompok Usia", "40-59", "GeneralPop"), P)
reg("u18_pat", _rp("Kelompok Usia", "<18", "Overall"), P); reg("u18_gen", _rp("Kelompok Usia", "<18", "GeneralPop"), P)
SEGL = "Segmentasi (Membership)"
for _k, _lv in (("ppu", "PPU"), ("apbn", "PBI APBN"), ("apbd", "PBI APBD"), ("pbpu", "PBPU (Mandiri)"), ("bp", "Bukan Pekerja")):
    reg(f"repr_{_k}", _rp(SEGL, _lv, "repr"), F, 2)
reg("ppu_pat", _rp(SEGL, "PPU", "Overall"), P); reg("ppu_gen", _rp(SEGL, "PPU", "GeneralPop"), P)
reg("apbn_pat", _rp(SEGL, "PBI APBN", "Overall"), P); reg("apbn_gen", _rp(SEGL, "PBI APBN", "GeneralPop"), P)
reg("repr_4059", _rp("Kelompok Usia", "40-59", "repr"), F, 2); reg("repr_u18", _rp("Kelompok Usia", "<18", "repr"), F, 2)
fm = D("x_age_sex_ratio").set_index("age_band")["fm_ratio"]
reg("fm_0014", fm["0-14"], F, 2); reg("fm_75", fm["75+"], F, 2)
ag = D("x_age_sex"); _ab = ag.groupby("age_band")["wt_pts"].sum()
reg("age_peak_n", _ab.max())
ra = D("x_served_rate_by_age").set_index("band4")["rate_per100k"]
reg("rate_4059", ra["40-59"], I); reg("rate_60p", ra[">=60"], I); reg("rate_1839", ra["18-39"], I); reg("rate_u18", ra["<18"], I)
apf = D("x_age_profile").set_index("age_band")
reg("age_cirr_lo", apf.loc["0-14", "pct_cirr"], P); reg("age_cirr_hi", apf.loc["75+", "pct_cirr"], P)
reg("age_inp_lo", apf.loc["0-14", "pct_inp"], P); reg("age_inp_hi", apf.loc["75+", "pct_inp"], P)
reg("age_died_lo", apf.loc["0-14", "pct_died"], P); reg("age_died_hi", apf.loc["75+", "pct_died"], P)
reg("age_cost_lo", apf.loc["0-14", "cost_per_pt_juta"], F, 1); reg("age_cost_hi", apf.loc["75+", "cost_per_pt_juta"], F, 1)
reg("died_6574", apf.loc["65-74", "pct_died"], P)
cm = X.cm_src.set_index("komorbid")["pct"]
for _k, _lab in (("ht", "Hipertensi (I10-15)"), ("dm", "Diabetes (E10-14)"), ("an", "Anemia (D60-64)"), ("ihd", "Penyakit Jantung Iskemik (I20-25)"),
                 ("tb", "Tuberkulosis (A15-19)"), ("ckd", "Penyakit Ginjal Kronik (N17-19)"), ("hiv", "HIV (B20-24)"), ("ob", "Obesitas (E65-68)")):
    reg(f"cm_{_k}", cm[_lab], P)
cc_ = X.cc_src.set_index(X.cc_src["n_komorbid"].astype(str))["pct"]
for _k in ("0", "1", "2", "3+"):
    reg(f"cc_{_k[0]}", cc_[_k], P)

# =====================================================================================================================
# RQ3: pathway
# =====================================================================================================================
cv = D("eng_coverage").set_index("grpc")["pct"]
reg("cov_ref_only", cv["FKRTL saja"], P); reg("cov_fktp_only", cv["FKTP saja"], P); reg("cov_both", cv["FKTP + FKRTL"], P)
fd = D("eng_fktp_dx").set_index("grank")["raw"]
reg("fktp_hep_n", fd[1]); reg("fktp_oth_n", fd[4]); reg("fktp_cirr_n", fd[2]); reg("fktp_fail_n", fd[3])
fy = D("eng_fktp_year").set_index("yr")["wt"]
reg("fktp15", fy.loc[2015]); reg("fktp24", fy.loc[2024]); reg("fktp_fold", fy.loc[2024] / fy.loc[2015], F, 1)
vp = D("x_visits_per_patient").set_index("vb")["pct"]
reg("vis_1", vp["1"] if "1" in vp.index else vp[1], P); reg("vis_2", vp["2"] if "2" in vp.index else vp[2], P)
reg("vis_10p", vp["10-19"] + vp["20+"], P)
vg = D("x_visits_by_subgroup").set_index("grp")["mean_visits"]
reg("vis_mean_hep", vg["Hepatitis Virus (B15-B19)"], F, 1); reg("vis_mean_fail", vg["Gagal Hati / Hepatic Failure (K72)"], F, 1)
ss = D("eng_setting_split").set_index("setting")["raw"]
reg("n_out", ss["Rawat Jalan (RJTL)"]); reg("n_inp", ss["Rawat Inap (RITL)"])
reg("inp_share", 100 * ss["Rawat Inap (RITL)"] / ss.sum(), P)
uy = D("eng_util_year")
reg("rjtl15", uy[(uy.yr == 2015) & (uy.lvl == "fkrtl_out")]["wt_visits"].iloc[0]); reg("rjtl24", uy[(uy.yr == 2024) & (uy.lvl == "fkrtl_out")]["wt_visits"].iloc[0])
reg("ritl15", uy[(uy.yr == 2015) & (uy.lvl == "fkrtl_inp")]["wt_visits"].iloc[0]); reg("ritl24", uy[(uy.yr == 2024) & (uy.lvl == "fkrtl_inp")]["wt_visits"].iloc[0])
lg = D("eng_los").set_index("grank")["mean_los"]
reg("los_hep", lg[1], F, 1); reg("los_cirr", lg[2], F, 1); reg("los_fail", lg[3], F, 1); reg("los_oth", lg[4], F, 1)
lc = D("eng_los_class").set_index("kelas_rs")["mean_los"]
reg("los_a", lc["RS Kelas A"], F, 1); reg("los_b", lc["RS Kelas B"], F, 1); reg("los_c", lc["RS Kelas C"], F, 1); reg("los_d", lc["RS Kelas D"], F, 1)
dl = D("eng_decomp_los").iloc[0]
reg("dec_los_mean", dl["mean_los"], F, 1); reg("dec_los_med", dl["median_los"], I); reg("dec_los_p90", dl["p90_los"], I)
ow = D("eng_ownership").set_index("owner")["raw"]
reg("own_public", 100 * ow["Publik"] / ow.sum(), P); reg("own_private", 100 * ow["Swasta"] / ow.sum(), P)
rr = D("eng_referral_rate_year").set_index("yr")["pct_via_fktp"]
reg("link_2015", rr.loc[2015], P); reg("link_2017", rr.loc[2017], P); reg("link_2018", rr.loc[2018], P)
reg("link_lo", rr.loc[2019:2024].min(), P); reg("link_hi", rr.loc[2019:2024].max(), P)
rf = D("eng_referrer_type").set_index("perujuk")["pct"]
reg("ref_hosp", rf["Rumah Sakit"], P); reg("ref_puskesmas", rf["Puskesmas"], P); reg("ref_klinik", rf["Klinik Pratama"], P)
rg = D("eng_referral_geo").iloc[0]
reg("refgeo_tot", rg["tot"]); reg("ref_same_kab", 100 * rg["same_kab"] / rg["tot"], P)
reg("ref_cross_kab", 100 * rg["cross_kab"] / rg["tot"], P); reg("ref_cross_prov", 100 * rg["cross_prov"] / rg["tot"], P)
em = D("eng_emergency_year").set_index("yr")["pct_igd"]
reg("igd15", em.loc[2015], P); reg("igd24", em.loc[2024], P)
mg = D("eng_mf_geo").iloc[0]
reg("mf_same_prov", mg["same_prov"], P); reg("mf_same_kab", mg["same_kab"], P)
reg("mf_tot", mg["tot"])

# =====================================================================================================================
# RQ4: stage, outcomes, continuity
# =====================================================================================================================
dc = D("eng_decomp_cohort").iloc[0]
reg("n_decomp", dc["n_decompensated"]); reg("pct_decomp", dc["pct_decompensated"], P)
mk = D("eng_decomp_markers").iloc[0]
reg("mk_gi", mk["gibleed"]); reg("mk_asc", mk["ascites"]); reg("mk_hf", mk["hepfail"]); reg("mk_var", mk["varices"]); reg("mk_hrs", mk["hepatorenal"])
dy = D("eng_decomp_year").set_index("yr")
reg("dec_adm15", dy.loc[2015, "raw_decomp_adm"]); reg("dec_adm24", dy.loc[2024, "raw_decomp_adm"])
reg("dec_pts15", dy.loc[2015, "raw_decomp_pts"]); reg("dec_pts24", dy.loc[2024, "raw_decomp_pts"])
cf = D("eng_cfr_decomp").iloc[0]
reg("cfr_adm", cf["n_adm"]); reg("cfr_death", cf["n_death"]); reg("cfr_pct", cf["cfr_pct"], P, 2)
ca = D("eng_cfr_inp").iloc[0]
reg("cfr_all_n", ca["n_inp"]); reg("cfr_all_pct", ca["cfr_pct"], P, 2)
mb = D("eng_mort_by_grp").set_index("grp2")["mort_pct"]
reg("mort_cirr", mb["Sirosis/Gagal Hati"], P); reg("mort_hep", mb["Hepatitis Virus (tanpa sirosis)"], P); reg("mort_oth", mb["Penyakit Hati Lain"], P)
reg("mort_ratio", mb["Sirosis/Gagal Hati"] / mb["Hepatitis Virus (tanpa sirosis)"], F, 1)
mi = D("eng_mort_inhosp").set_index("yr")["raw_deaths"]; mm = D("eng_mort_pstv18").set_index("dyear")["raw_deaths"]
reg("death_inh24", mi.loc[2024]); reg("death_mem24", mm.loc[2024])
pg = D("eng_progression").iloc[0]
reg("n_viral", pg["n_viral"]); reg("prog_n", pg["n_progressed"]); reg("prog_pct", pg["pct_progressed"], P); reg("prog_days", pg["median_days_hep_to_cirr"], I)
hc2 = D("eng_hcc_link").iloc[0]
reg("hcc_n", hc2["n_with_hcc"]); reg("hcc_pct", hc2["pct_hcc"], P)
vb = D("eng_hep_visits_band").set_index("band")["n_ptyr"]
_tot = vb.sum()
reg("mon_py", _tot)
reg("mon_0", 100 * vb["0 (tak ada rawat jalan)"] / _tot, P); reg("mon_12", 100 * vb["1-2 (sporadis)"] / _tot, P)
reg("mon_35", 100 * vb["3-5 (rutin)"] / _tot, P); reg("mon_611", 100 * vb["6-11 (intensif)"] / _tot, P); reg("mon_12p", 100 * vb["12+ (sangat intensif)"] / _tot, P)
reg("mon_ge3_all", 100 * (vb["3-5 (rutin)"] + vb["6-11 (intensif)"] + vb["12+ (sangat intensif)"]) / _tot, P)
hv = D("eng_hep_visits_summary").iloc[0]
reg("mon_mean", hv["mean_visits"], F, 1); reg("mon_median", hv["median_visits"], I); reg("mon_ge3_visit", hv["pct_ge3_monitoring"], P)
vg2 = D("eng_visit_gap").iloc[0]
reg("gap_n", vg2["n_gaps"]); reg("gap_med", vg2["median_gap"]); reg("gap_gt365", vg2["pct_gap_gt365"], P)

# =====================================================================================================================
# RQ5: geography
# =====================================================================================================================
si = D("eng_served_rate_island").set_index("island")["rate_per100k"]
reg("isl_jawa", si["Jawa"]); reg("isl_sulawesi", si["Sulawesi"]); reg("isl_kalimantan", si["Kalimantan"])
reg("isl_sumatera", si["Sumatera"]); reg("isl_balinusra", si["Bali-Nusra"]); reg("isl_malukupapua", si["Maluku-Papua"])
reg("island_spread", si.max() / si.min(), F, 1)
cd = D("x_cirrhosis_death_by_island").set_index("island_member")["pct"]
reg("cirr_death_sumatera", cd["Sumatera"], P); reg("cirr_death_mp", cd["Maluku-Papua"], P)
pf = D("x_province_profile").sort_values("rate_per100k", ascending=False).reset_index(drop=True)
_NAMES = {"DI Yogyakarta": "Yogyakarta"}
def _nm(n): return _NAMES.get(n, n)
reg("prov_max_rate", pf.loc[0, "rate_per100k"]); num("prov_max_name", pf.loc[0, "prov_name"], _nm(pf.loc[0, "prov_name"]))
reg("prov_min_rate", pf.iloc[-1]["rate_per100k"]); num("prov_min_name", pf.iloc[-1]["prov_name"], _nm(pf.iloc[-1]["prov_name"]))
reg("prov_spread", pf.loc[0, "rate_per100k"] / pf.iloc[-1]["rate_per100k"], F, 1)
for _i in (1, 2, 3):
    num(f"prov_{_i + 1}_name", pf.loc[_i, "prov_name"], _nm(pf.loc[_i, "prov_name"])); reg(f"prov_{_i + 1}_rate", pf.loc[_i, "rate_per100k"])
reg("prov_max_cirr", pf.loc[0, "pct_cirr"], P)
reg("prov_jateng_cirr", pf.loc[pf["prov_name"] == "Jawa Tengah", "pct_cirr"].iloc[0], P)
pc = D("x_province_rate_comparison").copy(); pc["a"] = pc["pct_change"].abs(); pc = pc.sort_values("a", ascending=False).reset_index(drop=True)
for _i in (0, 1, 2):
    num(f"chg{_i + 1}_name", pc.loc[_i, "prov_name"], pc.loc[_i, "prov_name"]); reg(f"chg{_i + 1}_pct", pc.loc[_i, "pct_change"], P)
pr_ = D("x_papua_reassignment")
reg("papua_91to94", pr_[(pr_["prov"] == 91) & (pr_["prov_member"] == 94)]["patients"].iloc[0])
reg("papua_94to91", pr_[(pr_["prov"] == 94) & (pr_["prov_member"] == 91)]["patients"].iloc[0])
cr = D("eng_cirr_rate_prov").sort_values("rate_per100k", ascending=False).reset_index(drop=True)
for _i in range(4):
    num(f"cp{_i + 1}_name", cr.loc[_i, "prov_name"], {"Kep. Bangka Belitung": "Bangka Belitung"}.get(cr.loc[_i, "prov_name"], cr.loc[_i, "prov_name"])); reg(f"cp{_i + 1}_rate", cr.loc[_i, "rate_per100k"])
dp = D("eng_district_prev")
reg("n_dist", len(dp)); reg("dist_median", dp["raw_pts"].median()); reg("dist_lt100", (dp["raw_pts"] < 100).sum()); reg("dist_lt30", (dp["raw_pts"] < 30).sum())

# =====================================================================================================================
# RQ6: cost (the verified amount, FKL48)
# =====================================================================================================================
cy = D("eng_cost_year").set_index("yr")
cl = X.CLAIMED["eng_cost_year"].set_index("yr")
reg("spend_total_t", X.COST_TOTAL_BIL, T, 1)
reg("spend15_b", cy.loc[2015, "total_bil_idr"], B, 1); reg("spend20_b", cy.loc[2020, "total_bil_idr"], B, 1)
reg("spend21_b", cy.loc[2021, "total_bil_idr"], B, 1); reg("spend24_b", cy.loc[2024, "total_bil_idr"], B, 1)
reg("spend24_t", cy.loc[2024, "total_bil_idr"], T, 2)
reg("spend_vs19", 100 * (cy.loc[2024, "total_bil_idr"] / cy.loc[2019, "total_bil_idr"] - 1), P, 0)
reg("claimed_diff_max", float((100 * (cl["total_bil_idr"] - cy["total_bil_idr"]).abs() / cl["total_bil_idr"]).max()), P, 2)
cc2 = D("eng_cirr_cost_year").set_index("yr"); _sh = 100 * cc2["cirr_bil"] / cc2["all_liver_bil"]
reg("cirr_share_min", _sh.min(), P, 1); reg("cirr_share_max", _sh.max(), P, 1); reg("cirr_share15", _sh.loc[2015], P, 1); reg("cirr_share24", _sh.loc[2024], P, 1)
reg("cirr_total_b", X.CIRR_TOTAL_BIL, B, 1); reg("cirr_share_all", 100 * X.CIRR_TOTAL_BIL / X.COST_TOTAL_BIL, P, 1)
dd = D("x_cost_decomposition").set_index("yr")
reg("idx_total", dd.loc[2024, "idx_total"], F, 1); reg("idx_patients", dd.loc[2024, "idx_patients"], F, 1)
reg("idx_visits", dd.loc[2024, "idx_visits_pp"], F, 1); reg("idx_cpv", dd.loc[2024, "idx_cost_pv"], F, 1)
reg("cpv_fall", 100 - dd.loc[2024, "idx_cost_pv"], P, 0)
reg("vol_fold", dd.loc[2024, "idx_patients"] * dd.loc[2024, "idx_visits_pp"] / 1e4, F, 1)
reg("claim_mean15", cy.loc[2015, "mean_cost"] / 1e6, F, 2); reg("claim_mean24", cy.loc[2024, "mean_cost"] / 1e6, F, 2)
reg("claim_fall", 100 * (1 - cy.loc[2024, "mean_cost"] / cy.loc[2015, "mean_cost"]), P, 0)
cs = D("eng_cost_setting"); _inp = cs["kategori"].str.contains("Rawat Inap")
sp_all, sp_inp = cs["total_bil_idr"].sum(), cs.loc[_inp, "total_bil_idr"].sum()
reg("sp_all_b", sp_all, B, 0); reg("sp_inp_b", sp_inp, B, 0); reg("sp_out_b", sp_all - sp_inp, B, 0)
reg("inp_spend_share", 100 * sp_inp / sp_all, P, 1); reg("out_spend_share", 100 * (sp_all - sp_inp) / sp_all, P, 1)
reg("inp_claim_share", 100 * cs.loc[_inp, "n_claims"].sum() / cs["n_claims"].sum(), P, 1)
_mi = cs.loc[_inp, "mean_cost"] / 1e6
reg("mean_inp_lo", _mi.min(), F, 1); reg("mean_inp_hi", _mi.max(), F, 1); reg("mean_out", cs.loc[~_inp, "mean_cost"].iloc[0], I)
sg = D("x_cost_by_subgroup").set_index("grp")
_G = {"hep": "Hepatitis Virus (B15-B19)", "oth": "Penyakit Hati Lainnya (K71/K73/K75-K77)", "cirr": "Sirosis & Fibrosis Hati (K70/K74)", "fail": "Gagal Hati / Hepatic Failure (K72)"}
_SHORT = {_G["hep"]: "viral hepatitis", _G["oth"]: "other chronic liver disease", _G["cirr"]: "cirrhosis and fibrosis", _G["fail"]: "hepatic failure"}
reg("sg_hep_cost", sg.loc[_G["hep"], "pct_of_spend"], P); reg("sg_oth_cost", sg.loc[_G["oth"], "pct_of_spend"], P)
reg("sg_adv_cost", sg.loc[[_G["cirr"], _G["fail"]], "pct_of_spend"].sum(), P)
_lo, _hi = sg["mean_cost_juta"].idxmin(), sg["mean_cost_juta"].idxmax()
num("sg_lo_name", _lo, _SHORT[_lo]); num("sg_hi_name", _hi, _SHORT[_hi])
reg("sg_lo_mean", sg.loc[_lo, "mean_cost_juta"], F, 1); reg("sg_hi_mean", sg.loc[_hi, "mean_cost_juta"], F, 1)
pa = D("eng_pareto").set_index("top_pct")["spend_share"]
for _k in (1, 5, 10, 20):
    reg(f"pareto_{_k}", pa.loc[_k], P)
cb = D("eng_cbg_top").copy(); cb["name"] = cb["cbg"].str.replace(r"\s+", " ", regex=True).str.strip()
assert cb.sort_values("total_bil_idr", ascending=False).iloc[0]["name"] == "PENYAKIT KRONIS KECIL LAIN-LAIN"
_nt = cb[cb["name"].str.contains("GANGGUAN HATI SELAIN TUMOR")]
reg("nt_bil", _nt["total_bil_idr"].sum(), F, 0); reg("nt_claims", _nt["n_claims"].sum())
_v = cb[cb["name"] == "VENTILASI MEKANIKAL LONG TERM TANPA TRAKEOSTOMI BERAT"].iloc[0]
reg("vent_claims", _v["n_claims"]); reg("vent_mean", _v["mean_cost"] / 1e6, F, 1)
ad = D("eng_cirr_cost_per_adm").set_index("yr")["mean_cost_per_adm"]
reg("adm_mean15", ad.loc[2015] / 1e6, F, 2); reg("adm_mean24", ad.loc[2024] / 1e6, F, 2); reg("adm_rise", 100 * (ad.loc[2024] / ad.loc[2015] - 1), P, 0)

# =====================================================================================================================
# RQ7: inequality
# =====================================================================================================================
sg2 = D("eng_ses_gradient").set_index("segmen")["rate_per1000"]
reg("seg_pbpu", sg2["PBPU (Mandiri)"], F, 2); reg("seg_bp", sg2["Bukan Pekerja"], F, 2); reg("seg_ppu", sg2["PPU"], F, 2)
reg("seg_apbn", sg2["PBI APBN"], F, 2); reg("seg_apbd", sg2["PBI APBD"], F, 2); reg("seg_ratio", sg2.max() / sg2.min(), F, 1)
sc = D("eng_ses_gradient_cirr").set_index("segmen")["rate_per100k"]
reg("segc_pbpu", sc["PBPU (Mandiri)"], F, 1); reg("segc_apbd", sc["PBI APBD"], F, 1); reg("segc_ratio", sc.max() / sc.min(), F, 1)
_d = X.CI_FRAME[X.CI_FRAME["seg_lab"].isin(X.EQ.SEG_RANK)]
def _wm(col, seg): g = _d[_d["seg_lab"] == seg]; return 100 * float(np.average(g[col], weights=g["w"]))
for _k, _s in (("ppu", "PPU"), ("apbn", "PBI APBN"), ("bp", "Bukan Pekerja")):
    reg(f"ci_g_cirr_{_k}", _wm("cirr", _s), P)
reg("ci_g_inp_ppu", _wm("inp", "PPU"), P); reg("ci_g_inp_apbn", _wm("inp", "PBI APBN"), P)
reg("ci_g_died_ppu", _wm("died", "PPU"), P)
_dd = [_wm("died", s) for s in ("PBI APBN", "PBI APBD", "Bukan Pekerja", "PBPU (Mandiri)")]
reg("ci_g_died_lo", min(_dd), P); reg("ci_g_died_hi", max(_dd), P)
ci_ = D("x_concentration_index").set_index("indicator")["concentration_index"]
reg("ci_cirr", ci_["Any cirrhosis or hepatic failure"], S); reg("ci_inp", ci_["Any inpatient admission"], S)
reg("ci_mon", ci_["Three or more specialist visits"], S); reg("ci_cost", ci_["Spending per patient"], S); reg("ci_died", ci_["Died during follow-up"], S)
reg("ci_multi_lo", X.CI_MULTI[0], S); reg("ci_multi_hi", X.CI_MULTI[1], S)
ms = D("x_monitoring_by_segment").set_index("seg_lab")
reg("mon_n", ms["n"].sum())
reg("monseg_pbpu", ms.loc["PBPU (Mandiri)", "pct"], P); reg("monseg_ppu", ms.loc["PPU", "pct"], P); reg("monseg_bp", ms.loc["Bukan Pekerja", "pct"], P)
reg("monseg_apbd", ms.loc["PBI APBD", "pct"], P); reg("monseg_apbn", ms.loc["PBI APBN", "pct"], P)
mmod = D("x_model_monitoring").set_index("term")
reg("or_mon_pbpu", mmod.loc["seg_labPBPU (Mandiri)", "or"], F, 2); reg("or_mon_ppu", mmod.loc["seg_labPPU", "or"], F, 2); reg("or_mon_apbd", mmod.loc["seg_labPBI APBD", "or"], F, 2)
cu = D("x_concentration_curve_monitoring").set_index("seg_lab")
reg("cc_apbn_pop", 100 * cu.loc["PBI APBN", "cum_pop"], P); reg("cc_apbn_ind", 100 * cu.loc["PBI APBN", "cum_ind"], P)
reg("cc_apbd_pop", 100 * cu.loc["PBI APBD", "cum_pop"], P); reg("cc_apbd_ind", 100 * cu.loc["PBI APBD", "cum_ind"], P)
ds = D("x_cirrhosis_death_by_segment").set_index("seg_lab")["pct"]
reg("dth_pbpu", ds["PBPU (Mandiri)"], P); reg("dth_bp", ds["Bukan Pekerja"], P); reg("dth_apbd", ds["PBI APBD"], P); reg("dth_ppu", ds["PPU"], P); reg("dth_apbn", ds["PBI APBN"], P)
dm_ = D("x_model_cirrhosis_death").set_index("term").loc["seg_labPBPU (Mandiri)"]
reg("or_dth_pbpu", dm_["or"], F, 2); reg("or_dth_pbpu_lo", dm_["lo"], F, 2); reg("or_dth_pbpu_hi", dm_["hi"], F, 2)
am = D("x_model_admission").set_index("term")["or"]
reg("or_adm_ppu", am["seg_labPPU"], F, 2); reg("or_adm_pbpu", am["seg_labPBPU (Mandiri)"], F, 2); reg("or_adm_apbd", am["seg_labPBI APBD"], F, 2)


def run_info():
    """Run information printed under the title: who did the analysis, when this render ran (Western Indonesian Time), the Python
    version and the versions of the packages that draw the paper."""
    import platform
    from datetime import datetime
    from importlib import metadata
    from zoneinfo import ZoneInfo
    pk = ", ".join(f"{p} {metadata.version(p)}" for p in ("matplotlib", "numpy", "openpyxl", "pandas"))
    when = datetime.now(ZoneInfo("Asia/Jakarta")).strftime("%d %B %Y, %H:%M")
    return (f"**Author and analysis:** ARC Research Center, Non-Communicable Diseases. **Run:** {when} Western Indonesian Time, "
            f"Python {platform.python_version()}. **Packages:** {pk}.")

ex_ = D("eng_excluded_codes").iloc[0]
reg("z225", ex_["z225_carrier_pts"]); reg("z861", ex_["z861_history_pts"])
reg("anchor_frame", an.loc[an["anchor_id"] == "A01", "published_n"].iloc[0])
