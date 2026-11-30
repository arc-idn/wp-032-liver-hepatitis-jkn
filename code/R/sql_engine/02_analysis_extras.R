## ==========================================================================
## NCD-T-04 - EXTRA AGGREGATES for the depth rebuild
## Adds to the engine bundle: a case-definition specification band, household
## cluster-robust intervals, age and sex structure, a spending decomposition,
## equity curves, access and outcome models, a moving-frame served rate, and a
## province table rebuilt on the participant record because the claims record
## transposes Papua and Papua Barat in 2017 and 2018.
## Reads the engine bundle and the database; writes only aggregates.
## ==========================================================================
suppressPackageStartupMessages({
  library(DBI); library(RPostgres); library(bit64); library(dplyr); library(tidyr); library(readr)
})

## ---- project root (relative paths only): the folder that holds NCD-T-04.Rproj ----
PROJ <- local({
  d <- normalizePath(getwd())
  while (!file.exists(file.path(d, "NCD-T-04.Rproj"))) {
    p <- dirname(d); if (p == d) stop("Run this script from inside the NCD-T-04 project folder.")
    d <- p
  }
  d
})
## ---- database login: PGPASSWORD or ~/.pgpass only, never a password in a file ----
if (!nzchar(Sys.getenv("BPJS_DB_PASSWORD")) && !file.exists(file.path(Sys.getenv("HOME"), ".pgpass")))
  stop("Set PGPASSWORD (or provide ~/.pgpass) before running a database step.")
AN <- file.path(PROJ, "analysis"); OUT <- file.path(AN, "outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
W <- function(d, n) { readr::write_csv(as.data.frame(d), file.path(OUT, paste0(n, ".csv"))); invisible(d) }

A  <- readRDS(file.path(AN, "liver_hepatitis_jkn_aggregates.rds"))
pt <- A$pt
cat("patients:", nrow(pt), "\n")

for (n in names(A)) { x <- A[[n]]; if (is.data.frame(x) && n != "pt") W(x, paste0("eng_", n)) }

con <- dbConnect(RPostgres::Postgres(), dbname = Sys.getenv("BPJS_DB_NAME"), host = Sys.getenv("BPJS_DB_HOST"), port = as.integer(Sys.getenv("BPJS_DB_PORT")),
                 user = Sys.getenv("BPJS_DB_USER"), password = if (nzchar(Sys.getenv("BPJS_DB_PASSWORD"))) Sys.getenv("BPJS_DB_PASSWORD") else NULL)
q <- function(s) dbGetQuery(con, s)

## ---- 1. participant record: province, household, latest edition ------------
mem <- q('SELECT DISTINCT ON (("PSTV01"::bigint)::text) ("PSTV01"::bigint)::text pid,
            ("PSTV02"::bigint)::text hh, ("PSTV09")::int prov_member
          FROM reguler.member ORDER BY ("PSTV01"::bigint)::text, member_year DESC')
pt <- pt |> mutate(pid = as.character(pid)) |> left_join(mem, by = "pid")
cat("participant record matched:", round(100 * mean(!is.na(pt$prov_member)), 2), "per cent\n")

prov_lu <- A$geo_prov |> select(prov, prov_name, island) |> distinct()
pt <- pt |> left_join(prov_lu |> rename(prov_member_name = prov_name, island_member = island),
                      by = c("prov_member" = "prov"))
pt$island_member <- coalesce(pt$island_member, "Tidak diketahui")

## How much the transposition moves, province by province.
cmp <- pt |> filter(!is.na(prov), !is.na(prov_member)) |>
  summarise(agree = sum(prov == prov_member), n = n()) |>
  mutate(pct_agree = round(100 * agree / n, 2))
W(cmp, "x_province_source_agreement")

pap <- pt |> filter(prov %in% c(91, 94) | prov_member %in% c(91, 94)) |>
  count(prov, prov_member, name = "patients") |> arrange(desc(patients))
W(pap, "x_papua_reassignment")

## ---- 2. age and sex --------------------------------------------------------
BR <- c(-1, 14, 24, 34, 44, 54, 64, 74, Inf)
LB <- c("0-14", "15-24", "25-34", "35-44", "45-54", "55-64", "65-74", "75+")
pt <- pt |> mutate(age_band = cut(age, BR, LB))
W(pt |> filter(!is.na(age_band), sex_lab %in% c("Laki-laki", "Perempuan")) |>
    count(age_band, sex_lab, wt = w, name = "wt_pts") |>
    group_by(age_band) |> mutate(pct_within_band = round(100 * wt_pts / sum(wt_pts), 1)) |> ungroup() |>
    mutate(pct_all = round(100 * wt_pts / sum(wt_pts), 2)), "x_age_sex")
W(pt |> filter(!is.na(age_band), sex_lab %in% c("Laki-laki", "Perempuan")) |>
    count(age_band, sex_lab, wt = w, name = "wt") |>
    pivot_wider(names_from = sex_lab, values_from = wt) |>
    mutate(fm_ratio = round(Perempuan / `Laki-laki`, 2)), "x_age_sex_ratio")
W(pt |> filter(!is.na(age_band)) |> count(age_band, grp, wt = w, name = "wt_pts") |>
    group_by(grp) |> mutate(pct_within_grp = round(100 * wt_pts / sum(wt_pts), 1)) |> ungroup(),
  "x_age_by_subgroup")
W(pt |> filter(!is.na(age_band)) |> group_by(age_band) |> summarise(
    wt_pts = sum(w), pct_cirr = round(100 * weighted.mean(any_cirr, w), 2),
    pct_inp = round(100 * weighted.mean(any_inp, w), 2),
    pct_died = round(100 * weighted.mean(!is.na(dyear), w), 2),
    cost_per_pt_juta = round(weighted.mean(total_cost, w, na.rm = TRUE) / 1e6, 3), .groups = "drop"),
  "x_age_profile")

gp_wt <- A$table1_n$wt[A$table1_n$kolom == "GeneralPop"]
gp_age <- A$genpop_dist |> filter(char == "Kelompok Usia") |> mutate(gp_wt = pct / 100 * gp_wt)
W(pt |> mutate(band4 = case_when(age < 18 ~ "<18", age < 40 ~ "18-39", age < 60 ~ "40-59", TRUE ~ ">=60")) |>
    filter(!is.na(age)) |> count(band4, wt = w, name = "liver_wt") |>
    left_join(gp_age |> select(band4 = level, gp_wt), by = "band4") |>
    mutate(rate_per100k = round(liver_wt / gp_wt * 1e5, 1)), "x_served_rate_by_age")

## ---- 3. visits and care intensity -----------------------------------------
W(pt |> mutate(vt = as.numeric(visits_total),
               vb = cut(vt, c(-1, 0, 1, 2, 4, 9, 19, Inf),
                        c("0", "1", "2", "3-4", "5-9", "10-19", "20+"))) |>
    count(vb, wt = w, name = "wt_pts") |> mutate(pct = round(100 * wt_pts / sum(wt_pts), 1)),
  "x_visits_per_patient")
W(pt |> mutate(vt = as.numeric(visits_total)) |> group_by(grp) |> summarise(
    n_pts = n(), mean_visits = round(weighted.mean(vt, w), 2), median_visits = median(vt),
    p90_visits = as.numeric(quantile(vt, .9)), .groups = "drop"), "x_visits_by_subgroup")

## ---- 4. spending decomposition --------------------------------------------
cy <- A$cost_year |> mutate(across(everything(), as.numeric))
py <- A$prev_year_total |> mutate(across(everything(), as.numeric))
uy <- A$util_year |> group_by(yr) |> summarise(wt_visits = sum(as.numeric(wt_visits)), .groups = "drop")
dec <- cy |> select(yr, total_bil_idr, mean_cost) |>
  left_join(py |> select(yr, wt_pts), by = "yr") |> left_join(uy, by = "yr") |>
  mutate(visits_per_patient = round(wt_visits / wt_pts, 2),
         cost_per_visit_juta = round(total_bil_idr * 1e9 / wt_visits / 1e6, 3),
         cost_per_patient_juta = round(total_bil_idr * 1e9 / wt_pts / 1e6, 3))
b <- dec |> filter(yr == 2015)
W(dec |> mutate(idx_patients = round(100 * wt_pts / b$wt_pts, 1),
                idx_visits_pp = round(100 * visits_per_patient / b$visits_per_patient, 1),
                idx_cost_pv = round(100 * cost_per_visit_juta / b$cost_per_visit_juta, 1),
                idx_total = round(100 * total_bil_idr / b$total_bil_idr, 1)), "x_cost_decomposition")

W(pt |> group_by(grp) |> summarise(
    wt_pts = sum(w), cost_bil = round(sum(total_cost * w, na.rm = TRUE) / 1e9, 1),
    mean_cost_juta = round(weighted.mean(total_cost, w, na.rm = TRUE) / 1e6, 3),
    median_cost_juta = round(median(total_cost, na.rm = TRUE) / 1e6, 3), .groups = "drop") |>
    mutate(pct_of_spend = round(100 * cost_bil / sum(cost_bil), 1)) |> arrange(desc(cost_bil)),
  "x_cost_by_subgroup")

lor <- pt |> filter(!is.na(total_cost), total_cost > 0) |> arrange(total_cost) |>
  mutate(cw = cumsum(w) / sum(w), cc = cumsum(total_cost * w) / sum(total_cost * w))
ii <- findInterval(seq(0, 1, by = .02), lor$cw); ii[ii == 0] <- 1
W(data.frame(pop_share = round(seq(0, 1, by = .02), 2), cost_share = round(lor$cc[ii], 4)), "x_lorenz_cost")

## ---- 5. equity ------------------------------------------------------------
seg_rank <- c("PBI APBN" = 1, "PBI APBD" = 2, "Bukan Pekerja" = 3, "PBPU (Mandiri)" = 4, "PPU" = 5)
ci_of <- function(d, num) {
  d <- d |> filter(seg_lab %in% names(seg_rank)) |> mutate(r = seg_rank[as.character(seg_lab)]) |>
    group_by(r) |> summarise(w = sum(w), y = sum(.data[[num]] * w) / sum(w), .groups = "drop") |>
    arrange(r) |> mutate(p = w / sum(w), cw = cumsum(p) - p / 2)
  round(2 * sum(d$p * (d$cw - 0.5) * d$y) / sum(d$p * d$y), 4)
}
pt2 <- pt |> mutate(cirr = as.numeric(any_cirr), inp = as.numeric(any_inp),
                    hepfail = as.numeric(any_hepfail), died = as.numeric(!is.na(dyear)),
                    cost = ifelse(is.na(total_cost), 0, total_cost),
                    multi = as.numeric(last_yr > first_yr),
                    monitored = as.numeric(as.numeric(n_rjtl) >= 3))
W(data.frame(
  indicator = c("Any cirrhosis or hepatic failure", "Any inpatient admission",
                "Three or more specialist visits", "Care in two or more years",
                "Spending per patient", "Died during follow-up"),
  concentration_index = c(ci_of(pt2, "cirr"), ci_of(pt2, "inp"), ci_of(pt2, "monitored"),
                          ci_of(pt2, "multi"), ci_of(pt2, "cost"), ci_of(pt2, "died"))),
  "x_concentration_index")

cc <- pt2 |> filter(seg_lab %in% names(seg_rank)) |> mutate(r = seg_rank[as.character(seg_lab)]) |>
  group_by(r, seg_lab) |> summarise(w = sum(w), a = sum(monitored * w), .groups = "drop") |> arrange(r) |>
  mutate(cum_pop = round(cumsum(w) / sum(w), 4), cum_ind = round(cumsum(a) / sum(a), 4))
W(cc, "x_concentration_curve_monitoring")

## ---- 6. models -------------------------------------------------------------
mk <- function(d, form, name) {
  d <- d |> mutate(sex_lab = factor(sex_lab), island = factor(island_member),
                   seg_lab = relevel(factor(seg_lab), ref = "PBI APBN"), age_c = (age - 50) / 10) |>
    filter(seg_lab %in% names(seg_rank), !is.na(age))
  if (nrow(d) < 400) return(invisible(NULL))
  m <- glm(as.formula(form), data = d, family = binomial())
  s <- summary(m)$coefficients
  W(data.frame(term = rownames(s), or = round(exp(s[, 1]), 3),
               lo = round(exp(s[, 1] - 1.96 * s[, 2]), 3), hi = round(exp(s[, 1] + 1.96 * s[, 2]), 3),
               p = signif(s[, 4], 3), n = nrow(d)), name)
}
viral <- pt2 |> filter(any_viral)
mk(viral, "monitored ~ age_c + sex_lab + seg_lab + island", "x_model_monitoring")
cirr <- pt2 |> filter(any_cirr)
mk(cirr, "died ~ age_c + sex_lab + seg_lab + island", "x_model_cirrhosis_death")
mk(pt2, "inp ~ age_c + sex_lab + seg_lab + island", "x_model_admission")

## The ratio is computed BEFORE any column of the same name is reassigned, because
## summarise() evaluates left to right and `monitored = sum(monitored)` would make the
## later mean() operate on the scalar count.
W(viral |> filter(seg_lab %in% names(seg_rank)) |> group_by(seg_lab) |> summarise(
    n = n(), pct = round(100 * mean(monitored), 2), n_monitored = sum(monitored), .groups = "drop") |>
    arrange(desc(pct)), "x_monitoring_by_segment")
W(cirr |> filter(seg_lab %in% names(seg_rank)) |> group_by(seg_lab) |> summarise(
    n = n(), pct = round(100 * mean(died), 2), n_died = sum(died), .groups = "drop") |>
    arrange(desc(pct)), "x_cirrhosis_death_by_segment")
W(cirr |> group_by(island_member) |> summarise(
    n = n(), pct = round(100 * mean(died), 2), n_died = sum(died), .groups = "drop") |>
    arrange(desc(pct)), "x_cirrhosis_death_by_island")

## ---- 7. geography rebuilt on the participant record -----------------------
gp_prov <- A$genpop_prov |> select(prov, genpop_wt = wt)
prov_new <- pt |> filter(!is.na(prov_member)) |> group_by(prov = prov_member) |>
  summarise(raw_pts = n(), liver_wt = sum(w),
            pct_cirr = round(100 * weighted.mean(any_cirr, w), 2),
            pct_inp = round(100 * weighted.mean(any_inp, w), 2),
            pct_died = round(100 * weighted.mean(!is.na(dyear), w), 2),
            cost_per_pt_juta = round(weighted.mean(total_cost, w, na.rm = TRUE) / 1e6, 3), .groups = "drop") |>
  left_join(prov_lu, by = "prov") |> left_join(gp_prov, by = "prov") |>
  filter(!is.na(genpop_wt), genpop_wt > 0, !is.na(prov_name), prov_name != "Tidak diketahui", raw_pts >= 30) |>
  mutate(rate_per100k = round(liver_wt / genpop_wt * 1e5, 0)) |> arrange(desc(rate_per100k))
W(prov_new, "x_province_profile")

W(A$served_rate_prov |> select(prov, prov_name, claims_based_rate = rate_per100k) |>
    full_join(prov_new |> select(prov, prov_name, member_based_rate = rate_per100k),
              by = c("prov", "prov_name")) |>
    mutate(difference = member_based_rate - claims_based_rate,
           pct_change = round(100 * (member_based_rate - claims_based_rate) / claims_based_rate, 1)) |>
    arrange(desc(abs(pct_change))), "x_province_rate_comparison")

W(pt |> group_by(island = island_member) |> summarise(
    wt_pts = sum(w), pct_cirr = round(100 * weighted.mean(any_cirr, w), 2),
    pct_inp = round(100 * weighted.mean(any_inp, w), 2),
    pct_died = round(100 * weighted.mean(!is.na(dyear), w), 2),
    cost_per_pt_juta = round(weighted.mean(total_cost, w, na.rm = TRUE) / 1e6, 3), .groups = "drop"),
  "x_island_profile")

## ---- 8. served rate against a moving membership frame ---------------------
ed <- q('SELECT member_year, count(*) participants, round(sum("PSTV15")) projected_members
         FROM reguler.member GROUP BY 1 ORDER BY 1')
W(ed, "x_frame_by_edition")
map <- data.frame(yr = 2015:2024, member_year = c("2015-2016", "2015-2016", "2017-2018", "2017-2018",
  "2019-2020", "2019-2020", "2021", "2022", "2023", "2024"))
fixed <- as.numeric(ed$projected_members[ed$member_year == "2024"])
W(A$prev_year_total |> mutate(across(everything(), as.numeric)) |> left_join(map, by = "yr") |>
    left_join(ed |> select(member_year, projected_members), by = "member_year") |>
    mutate(rate_fixed_frame = round(wt_pts / fixed * 1e5, 1),
           rate_moving_frame = round(wt_pts / as.numeric(projected_members) * 1e5, 1)),
  "x_served_rate_year")

## ---- 9. case-definition specification band --------------------------------
LIV <- "^(B1[5-9]|K7[0-7])"
fld <- function(f) sprintf("upper(left(trim(\"%s\"),3)) ~ '%s'", f, LIV)
sdxm <- "upper(\"SDX\") ~ '(^|[^A-Z])(B1[5-9]|K7[0-7])'"
spec <- function(where, label) {
  r <- q(sprintf("SELECT count(DISTINCT (\"PSTV01\"::bigint)::text) pts, count(*) claims
                  FROM reguler.fkrtl WHERE %s", where))
  data.frame(specification = label, patients = as.numeric(r$pts), claims = as.numeric(r$claims))
}
band <- bind_rows(
  spec(fld("FKL15A"), "Entry diagnosis only"),
  spec(fld("FKL16"), "Admission diagnosis only"),
  spec(fld("FKL17A"), "Primary diagnosis only"),
  spec(sprintf("%s OR %s", fld("FKL15A"), fld("FKL16")), "Entry or admission diagnosis"),
  spec(sprintf("%s OR %s OR %s OR %s", fld("FKL15A"), fld("FKL16"), fld("FKL17A"), fld("FKL18")),
       "Any of the four diagnosis fields"),
  spec(sprintf("%s OR %s OR %s OR %s OR %s", fld("FKL15A"), fld("FKL16"), fld("FKL17A"), fld("FKL18"), sdxm),
       "Any diagnosis field or a secondary diagnosis (adopted)"))
W(band |> mutate(pct_of_adopted = round(100 * patients / max(patients), 1)), "x_specification_band")

W(q("SELECT (\"year\")::int yr,
      round(100.0*avg((\"FKL15A\" IS NOT NULL)::int),1) pct_fkl15a,
      round(100.0*avg((\"FKL16\"  IS NOT NULL)::int),1) pct_fkl16,
      round(100.0*avg((\"FKL17A\" IS NOT NULL)::int),1) pct_fkl17a,
      round(100.0*avg((\"FKL18\"  IS NOT NULL)::int),1) pct_fkl18,
      round(100.0*avg((\"SDX\"    IS NOT NULL)::int),1) pct_sdx
    FROM reguler.fkrtl GROUP BY 1 ORDER BY 1"), "x_field_coverage_year")

## ---- 10. household design effect ------------------------------------------
cluster_ci <- function(d, y) {
  d <- d |> filter(!is.na(hh)) |> mutate(yy = as.numeric(.data[[y]]))
  p <- weighted.mean(d$yy, d$w)
  g <- d |> group_by(hh) |> summarise(sw = sum(w), sy = sum(w * yy), .groups = "drop")
  n <- nrow(g); Wt <- sum(g$sw)
  u <- (g$sy - p * g$sw) / Wt
  se <- sqrt(n / (n - 1) * sum((u - mean(u))^2))
  se_srs <- sqrt(p * (1 - p) / sum(d$w) * sum(d$w^2) / sum(d$w))
  data.frame(indicator = y, estimate_pct = round(100 * p, 3),
             lo_pct = round(100 * (p - 1.96 * se), 3), hi_pct = round(100 * (p + 1.96 * se), 3),
             se_cluster = signif(se, 3), se_weight_only = signif(se_srs, 3),
             deff = round((se / se_srs)^2, 2), n_clusters = n)
}
W(bind_rows(lapply(c("any_cirr", "any_hepfail", "any_inp", "any_fktp", "any_viral"),
                   \(v) cluster_ci(pt, v))), "x_design_effect")

dbDisconnect(con)
cat("EXTRAS DONE. files:", length(list.files(OUT, "\\.csv$")), "\n")
