# Liver Disease in Indonesia’s National Health Insurance, 2015-2024

ARC Working Paper No. 32, version 1 (29 November 2026). ARC Research Center, Non-Communicable Diseases. ARC Working Papers, Volume 1, Issue 2 (Disease in JKN claims, 2015 to 2024).

- Paper page: https://arcinstitute.or.id/working-papers/32/
- Version 1 PDF: attached to the release [v1](https://github.com/arc-idn/wp-032-liver-hepatitis-jkn/releases/tag/v1) (ARC-WP-032-v1.pdf)
- Licences: paper text and tables CC BY 4.0 (`LICENSE-text`), code MIT (`LICENSE`)

## The question

Liver disease causes about 2 million deaths a year worldwide. Together, ten countries including Indonesia carry nearly two thirds of the global burden of hepatitis B and C. Jaminan Kesehatan Nasional (JKN), the national health insurance scheme, pays for hospital care for most of the population. Little is known from JKN claims about how many people with liver disease the scheme serves, the stage at first record, subsequent care and outcomes, care costs or members left out. The analysis used JKN claims from 2015 to 2024 to describe liver disease and viral hepatitis. Seven research questions covered the size and composition of the served population, patient profile, care pathway, stage and outcomes, geography, cost and inequality between membership segments.

<details><summary>Abstract</summary>

Background. Liver disease causes about 2 million deaths a year worldwide. Together, ten countries including Indonesia carry nearly two thirds of the global burden of hepatitis B and C. Jaminan Kesehatan Nasional (JKN), the national health insurance scheme, pays for hospital care for most of the population. Little is known from JKN claims about how many people with liver disease the scheme serves, the stage at first record, subsequent care and outcomes, care costs or members left out. The analysis used JKN claims from 2015 to 2024 to describe liver disease and viral hepatitis. Seven research questions covered the size and composition of the served population, patient profile, care pathway, stage and outcomes, geography, cost and inequality between membership segments.

Methods. For national projections, the analysis weighted the regular sample of the BPJS Kesehatan Sample Data, about one per cent of households. A case was a member with at least one claim coded ICD-10 B15 to B19 or K70 to K77 in primary care or hospital records. The case definition identified 27,191 patients among 2,590,751 sampled members. The analysis described patients served, the served rate per 100,000 members and burden composition by disease group, age, sex and membership segment. The analysis also described level of care and referral links, disease stage at first record by decompensation markers, case fatality and mortality, and specialist outpatient visits as a proxy for treatment. Hospital spending was measured using the verified amount. The analysis assessed inequality across five membership segments with a representation index, a served rate per member, logistic models and a concentration index. The descriptive analysis compared the exhibits with seven hypotheses stated in the framework.

Findings. JKN served 416,935 patients in 2024, 2.2 times the number in 2015, and the served rate rose from 100.2 to 138.0 per 100,000 members on the moving membership base. The 2024 count of patients with a viral hepatitis code was 2.5 times the 2015 count, while the number of patients with cirrhosis rose by 14%. Of the patients, 68.1% appear only in referral records. Of the patients with a cirrhosis or hepatic failure code, 52.3% carry a decompensation marker, and 13.75% of admissions for decompensated disease ended in death. Of the hepatitis patient-years, 35.1% contain no specialist outpatient visit. Spending on the verified amount totalled IDR 1.73 trillion in 2024 and IDR 10.1 trillion over ten years, with 84.9% for admissions and 47.6% in the top tenth of patients. The served rate was 14.46 per 1,000 members among self-paying informal members and 4.55 among nationally subsidised members. The weighted share of patients with a cirrhosis or hepatic failure code was 12.5% among formal-sector workers and 25.8% among nationally subsidised members (concentration index -0.137). Specialist monitoring was mildly concentrated among the higher-ranked segments (concentration index +0.070).

Interpretation. JKN claims show a growing system that records liver disease late, in hospital and often at the stage of decompensation, and that reaches the subsidised segments less than the contributory segments. The served rate is a floor under the disease. JKN claims cannot show whether treatment was taken: no medicine or laboratory result is recorded, and recorded deaths are crude. Treatment, stage and access could be tracked by linking claims to dispensing, laboratory and death records and monitoring the served rate by membership segment and province.

Keywords: liver diseases; viral hepatitis; liver cirrhosis; national health insurance; claims data; health care costs; health inequality; Indonesia; JKN

</details>

## This repository is the paper

This working paper is published as an open repository. Its text, the code that produces every number in it, and the aggregate tables that passed a disclosure check are here, so anyone can read, rerun, question and improve the analysis. Contributions take the place of peer review: open an issue to report an error or ask a question, or open a pull request with a correction. An ARC editor reviews and merges, and a merged contribution makes its author a co-author of the next version. Each tagged release `vK` is version K of the paper on the ARC website. See `CONTRIBUTING.md`.

## What is in the repository

| Folder | Contents |
|---|---|
| `paper/` | The Quarto source of the paper: `report_liver_hepatitis_EN.qmd` with its chapters in `paper/sections/`, `_quarto.yml` and the reference list. The links `paper/R`, `paper/outputs`, `paper/py` point to the code it runs. |
| `code/` | The analysis code (13 scripts in R, Python, with the style files of the render; 19 files in all). |
| `outputs/` | 7 aggregate tables behind the paper's exhibits that passed the disclosure check below. |
| `.env.example` | The names of the environment variables the code reads (paths and database settings). |

Paths to local folders and names of ARC machines in comments of the code and of the Quarto source were replaced by placeholders or environment variables; the analysis itself is unchanged.

**Not in the repository:** the restricted microdata and every file derived from individual records; 194 tables that did not pass the disclosure check (listed below); figure images, which the render draws again; workbooks that combine many tables; map boundary files; and internal working notes.

## Data access

**BPJS Kesehatan Sample Data (restricted).** The claims come from the BPJS Kesehatan Sample Data (Data Sampel BPJS Kesehatan), a sample of members of Indonesia's national health insurance scheme (JKN) with their primary care (FKTP) and hospital (FKRTL) claims, released by BPJS Kesehatan to registered researchers. Researchers apply to BPJS Kesehatan through its JKN data portal (linked from https://www.bpjs-kesehatan.go.id) or by a written request with a research proposal to the agency's public information office (PPID). The data are released under BPJS Kesehatan's terms of use, so ARC cannot share the files, and no row of them is in this repository.

## How to reproduce the paper

1. Obtain the data through the route above. Keep the files outside this repository, or under `data/`, which git ignores.
2. Install Quarto (1.4 or later); R (4.3 or later) with the packages the code loads (`DBI`, `RPostgres`, `bit64`, `dplyr`, `lubridate`, `readr`, `tibble`, `tidyr`); Python 3 with the modules the scripts import (`IPython`, `cycler`, `matplotlib`, `nationally`, `numpy`, `pandas`); `requirements.txt` lists the versions.
3. Copy `.env.example` to `.Renviron` in the repository folder (or export the variables) and fill in the values.
4. If you work from a PostgreSQL copy of the sample, run the extraction scripts first; they read the connection settings from the `BPJS_DB_*` variables: `code/R/00_extract.R`, `code/R/sql_engine/01_engine_liver_hepatitis.R`, `code/R/sql_engine/02_analysis_extras.R`, `code/R/sql_engine/03_anchor_check.R`.
5. The render reads intermediate files written by the analysis steps (`liver_hepatitis_jkn_aggregates.rds`); these hold results computed from individual records and are not in the repository, so they are rebuilt from the data by the code.
6. Render the paper from the `paper/` folder: `cd paper && quarto render report_liver_hepatitis_EN.qmd`. The header comment of `report_liver_hepatitis_EN.qmd` describes the order of the steps. The render writes the tables behind the exhibits to `paper/outputs/`, which git ignores.
7. Compare the result with the version 1 PDF and with the tables in `outputs/`. If a number differs, open an issue.

On Windows, git may check out the folder links in `paper/` (`paper/R`, `paper/outputs`, `paper/py`) as small text files; copy the folders of the same name from `code/` into `paper/` instead.

**Round 3 suppression.** The published edition carries further suppression from the third independent disclosure review (29 November 2026) that the paper source does not make by itself: cells withheld so that a small cell cannot be recovered by subtraction, groups merged, sentences reworded, and figure bars and labels removed. After every render, `paper/disclosure/round3/apply_round3.py` applies these edits to the rendered page, before the disclosure gate (`paper/_quarto.yml`). A rerun reproduces the published exhibits only through these steps. The step fails closed: if the rerun's page no longer matches the page the suppression was written for, the render stops and the page is renamed `<name>.NOT-FOR-PUBLICATION.html`. Nothing from a rerun is republished without that review: compare the page with the published version at https://arcinstitute.or.id/working-papers/32/ and update the suppression first.

## Disclosure control in the code

No count of people, claims, episodes or deaths under 10 may reach the paper, and the code enforces the rule each time
the paper is rendered, not only in this version:

- the number register (`code/py/number_register.py`) prints a registered count of 1 to 9 as "fewer than 10" in the text
  (numbers that are not counts of people, such as medians of days, are listed in `SDC_KEEP`);
- `paper/disclosure/gate.py` runs after every render (post-render step in `paper/_quarto.yml`). In every table it
  writes a count under 10 as `<10`, a value computed from it as `n<10`, and a further cell as `withheld` where a total
  or another printed number would reveal the hidden count by subtraction; it then stops the render with an error when a
  count under 10 is still written in the text or in a figure label. The phrases it accepts (proportions, category labels,
  definitions) are listed in `paper/disclosure/allow.json`;
- `.github/workflows/disclosure.yml` runs the same gate on every push and pull request (`gate.py --tree .`).

The gate needs Python 3 with `beautifulsoup4` (`pip install -r paper/disclosure/requirements.txt`).

## Disclosure check of the tables

Every table of the analysis was checked before it entered `outputs/`, and anything the check could not verify was left out. A table is kept only when it holds aggregates, with no row-level or person-level column; when every row that carries a number also carries the raw number of people it describes and that number is 10 or more; when every count cell is 10 or more; when no share implies a group of fewer than 10 people; and when no cell can be recovered by subtracting it from a total or from another published number of the paper or of another table.

<details><summary>Tables in outputs/ (7)</summary>

- `outputs/eng_cfr_inp.csv`
- `outputs/tables/t-assumptions.csv`
- `outputs/tables/t-blind.csv`
- `outputs/tables/t-codemap.csv`
- `outputs/tables/t-hypotheses.csv`
- `outputs/tables/t-software.csv`
- `outputs/tables/t-vars.csv`

</details>

<details><summary>Tables available on request under the data owner's terms (194)</summary>

These tables were withheld because the check could not verify them; they are available on request under the data owner's terms (partnership@arcinstitute.or.id).

- `geo/provinces.csv`
- `_numbers.csv`
- `eng_cbg_top.csv`
- `eng_cfr_decomp.csv`
- `eng_cirr_cost_per_adm.csv`
- `eng_cirr_cost_year.csv`
- `eng_cirr_rate_prov.csv`
- `eng_cirrhosis_prev_year.csv`
- `eng_cohort_flow.csv`
- `eng_comorbid.csv`
- `eng_comorbid_count.csv`
- `eng_cost_setting.csv`
- `eng_cost_year.csv`
- `eng_coverage.csv`
- `eng_decomp_cohort.csv`
- `eng_decomp_los.csv`
- `eng_decomp_markers.csv`
- `eng_decomp_year.csv`
- `eng_district_prev.csv`
- `eng_emergency_year.csv`
- `eng_excluded_codes.csv`
- `eng_fktp_dx.csv`
- `eng_fktp_year.csv`
- `eng_genpop_dist.csv`
- `eng_genpop_prov.csv`
- `eng_genpop_seg.csv`
- `eng_geo_island.csv`
- `eng_geo_prov.csv`
- `eng_hbv_hcv_year.csv`
- `eng_hcc_link.csv`
- `eng_hep_prev_year.csv`
- `eng_hep_visits_band.csv`
- `eng_hep_visits_summary.csv`
- `eng_incidence.csv`
- `eng_los.csv`
- `eng_los_class.csv`
- `eng_mf_geo.csv`
- `eng_mf_geo_prov.csv`
- `eng_mort_by_grp.csv`
- `eng_mort_inhosp.csv`
- `eng_mort_pstv18.csv`
- `eng_ownership.csv`
- `eng_pareto.csv`
- `eng_prev_year.csv`
- `eng_prev_year_total.csv`
- `eng_progression.csv`
- `eng_prov_suppressed.csv`
- `eng_referral_geo.csv`
- `eng_referral_rate_year.csv`
- `eng_referrer_type.csv`
- `eng_repr_index.csv`
- `eng_served_rate_island.csv`
- `eng_served_rate_prov.csv`
- `eng_ses_gradient.csv`
- `eng_ses_gradient_cirr.csv`
- `eng_setting_split.csv`
- `eng_stable_prev.csv`
- `eng_strata_patient.csv`
- `eng_table1.csv`
- `eng_table1_n.csv`
- `eng_util_year.csv`
- `eng_viral_split.csv`
- `eng_visit_gap.csv`
- `fkl48/coverage_fkl47_vs_fkl48.csv`
- `fkl48/eng_cbg_top.csv`
- `fkl48/eng_cirr_cost_per_adm.csv`
- `fkl48/eng_cirr_cost_year.csv`
- `fkl48/eng_cost_setting.csv`
- `fkl48/eng_cost_year.csv`
- `fkl48/eng_pareto.csv`
- `fkl48/means_fkl47_vs_fkl48.csv`
- `fkl48/x_age_profile.csv`
- `fkl48/x_concentration_index.csv`
- `fkl48/x_cost_by_subgroup.csv`
- `fkl48/x_cost_decomposition.csv`
- `fkl48/x_island_profile.csv`
- `fkl48/x_lorenz_cost.csv`
- `fkl48/x_province_profile.csv`
- `province_code_integrity_claims.csv`
- `province_code_integrity_member.csv`
- `tables/t-admmodel.csv`
- `tables/t-ageprofile.csv`
- `tables/t-agerate.csv`
- `tables/t-agesex.csv`
- `tables/t-artefacts.csv`
- `tables/t-band.csv`
- `tables/t-carelevel.csv`
- `tables/t-cbg.csv`
- `tables/t-cccurve.csv`
- `tables/t-cfr.csv`
- `tables/t-ci.csv`
- `tables/t-cigroups.csv`
- `tables/t-cirradm.csv`
- `tables/t-cirrcost.csv`
- `tables/t-cirrprov.csv`
- `tables/t-comorb.csv`
- `tables/t-comorbcount.csv`
- `tables/t-corrections.csv`
- `tables/t-costclaimed.csv`
- `tables/t-costgrp.csv`
- `tables/t-costsetting.csv`
- `tables/t-costyear.csv`
- `tables/t-coverage.csv`
- `tables/t-deathisland.csv`
- `tables/t-deathmodel.csv`
- `tables/t-deathseg.csv`
- `tables/t-decomp.csv`
- `tables/t-decomp2.csv`
- `tables/t-decomplos.csv`
- `tables/t-decompmark.csv`
- `tables/t-decompyear.csv`
- `tables/t-deff.csv`
- `tables/t-district.csv`
- `tables/t-emerg.csv`
- `tables/t-excluded.csv`
- `tables/t-exhibitmap.csv`
- `tables/t-fkl48-changes.csv`
- `tables/t-fktpdx.csv`
- `tables/t-fktpyear.csv`
- `tables/t-flow.csv`
- `tables/t-fmratio.csv`
- `tables/t-gap.csv`
- `tables/t-hbvhcv.csv`
- `tables/t-hcc.csv`
- `tables/t-hepcirr.csv`
- `tables/t-inc.csv`
- `tables/t-island.csv`
- `tables/t-islandprofile.csv`
- `tables/t-losclass.csv`
- `tables/t-losgrp.csv`
- `tables/t-mfgeo.csv`
- `tables/t-mfprov.csv`
- `tables/t-monitor.csv`
- `tables/t-monitorband.csv`
- `tables/t-monmodel.csv`
- `tables/t-monseg.csv`
- `tables/t-mortgrp.csv`
- `tables/t-mortmember.csv`
- `tables/t-mortyear.csv`
- `tables/t-ownership.csv`
- `tables/t-papua-claims.csv`
- `tables/t-papua-member.csv`
- `tables/t-papuareassign.csv`
- `tables/t-pareto.csv`
- `tables/t-prev.csv`
- `tables/t-progression.csv`
- `tables/t-provagree.csv`
- `tables/t-provcmp.csv`
- `tables/t-provfix.csv`
- `tables/t-provrate.csv`
- `tables/t-referrer.csv`
- `tables/t-refgeo.csv`
- `tables/t-refrate.csv`
- `tables/t-repr.csv`
- `tables/t-revisions.csv`
- `tables/t-segcirr.csv`
- `tables/t-segrate.csv`
- `tables/t-setting.csv`
- `tables/t-small.csv`
- `tables/t-stable.csv`
- `tables/t-strata.csv`
- `tables/t-table1.csv`
- `tables/t-table1n.csv`
- `tables/t-util.csv`
- `tables/t-viral.csv`
- `tables/t-visits.csv`
- `tables/t-visitsgrp.csv`
- `x_age_by_subgroup.csv`
- `x_age_profile.csv`
- `x_age_sex.csv`
- `x_age_sex_ratio.csv`
- `x_cirrhosis_death_by_island.csv`
- `x_cirrhosis_death_by_segment.csv`
- `x_concentration_curve_monitoring.csv`
- `x_concentration_index.csv`
- `x_cost_by_subgroup.csv`
- `x_cost_decomposition.csv`
- `x_design_effect.csv`
- `x_field_coverage_year.csv`
- `x_frame_by_edition.csv`
- `x_island_profile.csv`
- `x_lorenz_cost.csv`
- `x_model_admission.csv`
- `x_model_cirrhosis_death.csv`
- `x_model_monitoring.csv`
- `x_monitoring_by_segment.csv`
- `x_papua_reassignment.csv`
- `x_province_profile.csv`
- `x_province_source_agreement.csv`
- `x_served_rate_by_age.csv`
- `x_served_rate_year.csv`
- `x_specification_band.csv`
- `x_visits_by_subgroup.csv`
- `x_visits_per_patient.csv`

</details>

## How to cite

ARC Research Center, Non-Communicable Diseases (2026). *Liver Disease in Indonesia’s National Health Insurance, 2015-2024* (ARC Working Paper No. 32, version 1). ARC Institute. https://arcinstitute.or.id/working-papers/32/

`CITATION.cff` holds the same reference in a form GitHub and reference managers read.

## Licences

The code in `code/` is released under the MIT licence (`LICENSE`). The paper text in `paper/` and the tables in `outputs/` are released under the Creative Commons Attribution 4.0 International licence (`LICENSE-text`). The data themselves belong to their owners and are not covered by either licence.
