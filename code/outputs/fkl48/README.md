# NCD-T-04 cost tables on the verified amount (FKL48), 24 November 2026

For the hepatitis flagship NCD-FL-04 (DIR-FLAGSHIP ask, PI decision 24 Nov 2026: every JKN flagship prints FKL48).
Aggregates only. Written by `analysis/py/export_fkl48_tables.py` with the report's own rebuild (`py/cost_fkl48.py`):
first on FKL47, which reproduces the engine's frozen tables (all 17 parity checks pass, 80,878 claims in the universe),
then on FKL48. These are the cost tables the report itself has shown since 7 Nov 2026; the files under `outputs/*.csv`
and `data/frozen/` are the engine's FKL47 tables and are not changed.

- FKL48 is complete: 80,878 of 80,878 claims carry an amount above zero (`coverage_fkl47_vs_fkl48.csv`).
- 2024: total Rp 1,730.5 billion (FKL47: 1,730.8), cost per patient Rp 4.151 million (same), mean per cirrhosis or hepatic
  failure admission Rp 6,911,968 (FKL47: 6,912,480). All years: `means_fkl47_vs_fkl48.csv`.
- Tables: eng_cost_year, eng_cirr_cost_year, eng_cost_setting, eng_cbg_top, eng_cirr_cost_per_adm, eng_pareto,
  x_cost_by_subgroup, x_lorenz_cost, x_concentration_index, x_age_profile, x_island_profile, x_province_profile,
  x_cost_decomposition.
