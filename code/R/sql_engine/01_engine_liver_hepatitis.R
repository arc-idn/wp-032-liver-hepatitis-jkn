## ==========================================================================
## Liver Disease & Viral Hepatitis in Indonesia's National Health Insurance (JKN)
## ENGINE: build on schema `reguler` (true 1% household sample -> unbiased trends
## + population rates). Case universe = chronic viral hepatitis B15-B19 + cirrhosis
## & chronic liver disease K70-K77 (any dx field + SDX), 2015-2024. Liver cancer
## (C22) is EXCLUDED from the active set (covered by the Cancer report) and only
## cross-referenced as the HBV/HCV -> cirrhosis -> HCC pathway endpoint. Weighted
## by PSTV15. Codebook-correct PSTV/FKL. dev/render done in the RMD. Cloned from
## the Cataract Eye engine (surgery layer -> viral-hepatitis / cirrhosis-
## decompensation layer). Carrier/history codes are excluded and reported separately.
## Read references/bpjs_codebook.md for field gotchas (FKL15A vs FKL17A, casts,
##   comorbidity=FKL15A+SDX, integer64+bit64, na.rm, save A$pt last).
## GOTCHA: FKL15A is ENTIRELY NULL in 2015-2016 (verified) -> the dx there lives in
##   FKL16; the COALESCE scan below covers FKL16 so both years are captured.
## ==========================================================================
suppressPackageStartupMessages({
  library(DBI); library(RPostgres); library(bit64); library(dplyr); library(tidyr); library(lubridate)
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
OUT <- file.path(PROJ, "analysis")   # the bundle is written at the analysis root, where other scripts read it
dir.create(file.path(OUT, "outputs"), showWarnings = FALSE)
LOG <- file.path(OUT, "outputs", "engine.log")
lg <- function(...) cat(sprintf("[%s] ", format(Sys.time(),"%H:%M:%S")), ..., "\n", file=LOG, append=TRUE)
cat("", file=LOG)
con <- dbConnect(RPostgres::Postgres(),
  dbname=Sys.getenv("BPJS_DB_NAME"), host=Sys.getenv("BPJS_DB_HOST"),
  port=as.integer(Sys.getenv("BPJS_DB_PORT")), user=Sys.getenv("BPJS_DB_USER"),
  password = if (nzchar(Sys.getenv("BPJS_DB_PASSWORD"))) Sys.getenv("BPJS_DB_PASSWORD") else NULL)
q  <- function(sql) dbGetQuery(con, sql); ex <- function(sql) dbExecute(con, sql)
lg("connected")

## ---- COST COLUMN (8 Nov 2026, edition 5) ---------------------------------------------------------------
## Every cost figure sums FKL48, the VERIFIED amount (PI decision, 7 Nov 2026). Editions 1 to 4 summed FKL47, the CLAIMED
## amount; the aggregate tables in data/frozen/ are from that run. The report recomputes them on FKL48 from raw rows
## (R/00_extract.R, py/cost_fkl48.py) and shows both amounts side by side in Table H.1b. This edit changes the SQL only; the
## engine was not run again.
## ---- SQL fragments (SWAP POINTS) -------------------------------------------
## Liver active set = viral hepatitis B15-B19 (^B1[5-9]) + chronic liver / cirrhosis
## K70-K77 (^K7[0-7]). 3-char on any dx field, 4-char-prefix on SDX. Liver cancer
## C22 is NOT part of the case def (Cancer report); only cross-referenced (A$hcc_link).
LIV3 <- "'^(B1[5-9]|K7[0-7])'"
nc <- function(col) sprintf("CASE WHEN upper(left(trim(%s),3)) ~ %s THEN upper(left(trim(%s),3)) END", col, LIV3, col)
LIV_DX_FKRTL <- sprintf("COALESCE(%s,%s,%s,%s, substring(upper(\"SDX\") from '(B1[5-9]|K7[0-7])'))",
                        nc('"FKL15A"'), nc('"FKL17A"'), nc('"FKL16"'), nc('"FKL18"'))
LIV_DX_BOOL  <- paste0("(upper(\"FKL15A\") ~ ",LIV3," OR upper(\"FKL16\") ~ ",LIV3,
  " OR upper(\"FKL17A\") ~ ",LIV3," OR upper(\"FKL18\") ~ ",LIV3,
  " OR upper(\"SDX\") ~ '(^|[^A-Z])(B1[5-9]|K7[0-7])')")
## Decompensation markers (cirrhosis complications), scanned on the FULL dx fields
## + SDX in the per-case materialized table, NOT on the coalesced mh code.
##   ascites R18 | oesophageal varices (bleeding) I85 | GI haemorrhage / haematemesis
##   / melaena K92 | hepatic failure / encephalopathy K72 | hepatorenal syndrome K76.7
DECOMP_BOOL <- "(upper(\"FKL15A\") ~ '^(R18|I85|K92|K72|K767)' OR upper(\"FKL16\") ~ '^(R18|I85|K92|K72|K767)' OR upper(\"SDX\") ~ '(^|[^A-Z])(R18|I85|K92|K72|K767)')"
## HBV vs HCV etiology (FKL16 4-char, proxy, much is unspecified B18/B19)
HBV_BOOL <- "(upper(\"FKL15A\") ~ '^(B16|B180|B181)' OR upper(\"FKL16\") ~ '^(B16|B180|B181)' OR upper(\"SDX\") ~ '(^|[^A-Z])(B16|B180|B181)')"
HCV_BOOL <- "(upper(\"FKL15A\") ~ '^(B171|B182)' OR upper(\"FKL16\") ~ '^(B171|B182)' OR upper(\"SDX\") ~ '(^|[^A-Z])(B171|B182)')"

## diagnostic subgroup (REPORT-PRIORITY rank, mirrors the clone: the report focus =
## viral hepatitis first, given Indonesia's high HBV endemicity; then cirrhosis &
## fibrosis, hepatic failure, and other liver disease). min(grank) => primary group.
grank <- function(code) sprintf("CASE WHEN %1$s ~ '^B1[5-9]' THEN 1 WHEN %1$s IN ('K70','K74') THEN 2
   WHEN %1$s='K72' THEN 3 WHEN %1$s ~ '^(B1[5-9]|K7[0-7])' THEN 4 ELSE 9 END", code)
RANK_LAB <- c("Hepatitis Virus (B15-B19)","Sirosis & Fibrosis Hati (K70/K74)",
              "Gagal Hati / Hepatic Failure (K72)","Penyakit Hati Lainnya (K71/K73/K75-K77)")
glab <- function(r) ifelse(!is.na(r) & r>=1 & r<=4, RANK_LAB[r], "Penyakit Hati Lainnya (K71/K73/K75-K77)")

## visit typology
VTYPE <- sprintf("CASE
   WHEN %s AND \"FKL10\"=2 THEN 'Rawat inap penyakit hati'
   WHEN %s THEN 'Rawat jalan penyakit hati'
   ELSE 'Lainnya (kontak peserta hati)' END", LIV_DX_BOOL, LIV_DX_BOOL)
## "strict" liver encounter (seen FOR a liver disease) for LOS/quality
LIV_STRICT <- LIV_DX_BOOL

prov_lu <- tibble::tribble(~prov,~prov_name,~island,
 11,"Aceh","Sumatera",12,"Sumatera Utara","Sumatera",13,"Sumatera Barat","Sumatera",14,"Riau","Sumatera",
 15,"Jambi","Sumatera",16,"Sumatera Selatan","Sumatera",17,"Bengkulu","Sumatera",18,"Lampung","Sumatera",
 19,"Kep. Bangka Belitung","Sumatera",21,"Kepulauan Riau","Sumatera",31,"DKI Jakarta","Jawa",
 32,"Jawa Barat","Jawa",33,"Jawa Tengah","Jawa",34,"DI Yogyakarta","Jawa",35,"Jawa Timur","Jawa",36,"Banten","Jawa",
 51,"Bali","Bali-Nusra",52,"Nusa Tenggara Barat","Bali-Nusra",53,"Nusa Tenggara Timur","Bali-Nusra",
 61,"Kalimantan Barat","Kalimantan",62,"Kalimantan Tengah","Kalimantan",63,"Kalimantan Selatan","Kalimantan",
 64,"Kalimantan Timur","Kalimantan",65,"Kalimantan Utara","Kalimantan",71,"Sulawesi Utara","Sulawesi",
 72,"Sulawesi Tengah","Sulawesi",73,"Sulawesi Selatan","Sulawesi",74,"Sulawesi Tenggara","Sulawesi",
 75,"Gorontalo","Sulawesi",76,"Sulawesi Barat","Sulawesi",81,"Maluku","Maluku-Papua",82,"Maluku Utara","Maluku-Papua",
 91,"Papua Barat","Maluku-Papua",94,"Papua","Maluku-Papua",95,"Papua Barat Daya","Maluku-Papua",
 96,"Papua Selatan","Maluku-Papua",97,"Papua Tengah","Maluku-Papua",98,"Papua Pegunungan","Maluku-Papua")

## ===========================================================================
## Define case pids: scan reguler.fkrtl once, materialize the liver-disease visit
## universe into a TEMP table `mh` (restricted to the case pid set).
## ===========================================================================
lg("define case pids (reguler.fkrtl scan)")
ex("DROP TABLE IF EXISTS livpid")
ex(sprintf("CREATE TEMP TABLE livpid AS
  SELECT DISTINCT (\"PSTV01\"::bigint)::text pid
  FROM reguler.fkrtl WHERE year BETWEEN 2015 AND 2024 AND %s", LIV_DX_BOOL))
ex("CREATE INDEX ON livpid(pid)"); ex("ANALYZE livpid")
ncase <- as.numeric(q("SELECT count(*) n FROM livpid")$n); lg("case pids:", ncase)

## materialize all FKRTL claims of case pids (fast per-patient pillars)
lg("materialize livrtl (all fkrtl claims of cases)")
ex("DROP TABLE IF EXISTS livrtl")
ex("CREATE TEMP TABLE livrtl AS SELECT f.* FROM reguler.fkrtl f JOIN livpid p ON (f.\"PSTV01\"::bigint)::text=p.pid
    WHERE f.year BETWEEN 2015 AND 2024")
ex("CREATE INDEX ON livrtl((\"PSTV01\"::bigint))"); ex("ANALYZE livrtl")

## discover FKTP partitions for reguler (7)
fktp_tabs <- q("SELECT table_name FROM information_schema.tables
  WHERE table_schema='reguler' AND table_name LIKE 'fktp%' ORDER BY table_name")$table_name
lg("fktp tables:", paste(fktp_tabs, collapse=","))
## FKTP liver case rows (FKP15 dx B15-B19 / K70-K77) for case pids
fktp_union <- paste(sprintf(
 "SELECT (\"PSTV01\"::bigint)::text pid, \"PSTV15\"::numeric w, \"PSTV05\"::int sex, \"PSTV03\"::date birth,
    \"PSTV08\"::int seg, \"PSTV07\"::int kelas, \"PSTV09\"::int prov, \"PSTV10\"::int kab, NULL::int dyear,
    EXTRACT(YEAR FROM date_kap)::int yr, 'FKTP' src, 'fktp' lvl, date_kap::date d, date_kap::date dis,
    NULL::numeric cost, NULL::int fkl14, NULL::int own, NULL::int htype, NULL::int poli, NULL::text cbg,
    upper(left(trim(\"FKP15\"),3)) code, 'FKTP: layanan primer' vtype, true liver_strict
  FROM reguler.%s WHERE EXTRACT(YEAR FROM date_kap) BETWEEN 2015 AND 2024
    AND upper(left(trim(\"FKP15\"),3)) ~ '^(B1[5-9]|K7[0-7])'", fktp_tabs), collapse="\n  UNION ALL\n  ")

lg("build temp mh")
ex("DROP TABLE IF EXISTS mh")
ex(sprintf("CREATE TEMP TABLE mh AS
WITH u AS (
  SELECT (\"PSTV01\"::bigint)::text pid, \"PSTV15\"::numeric w, \"PSTV05\"::int sex, \"PSTV03\"::date birth,
    \"PSTV08\"::int seg, \"PSTV07\"::int kelas, \"PSTV09\"::int prov, \"PSTV10\"::int kab, \"PSTV18\"::int dyear,
    year::int yr, 'FKRTL' src,
    CASE WHEN \"FKL10\"=2 THEN 'fkrtl_inp' ELSE 'fkrtl_out' END lvl,
    \"FKL03\"::date d, \"FKL04\"::date dis,
    CASE WHEN \"FKL48\">0 THEN \"FKL48\"::numeric END cost, \"FKL14\"::int fkl14,
    \"FKL07\"::int own, \"FKL09\"::int htype, \"FKL11\"::int poli, upper(trim(\"FKL19A\")) cbg,
    %s code, %s vtype, %s liver_strict
  FROM livrtl WHERE %s
  UNION ALL
  %s
)
SELECT u.*, %s grank FROM u",
  LIV_DX_FKRTL, VTYPE, LIV_STRICT, LIV_DX_BOOL, fktp_union, grank("code")))
ex("CREATE INDEX ON mh(pid)"); ex("CREATE INDEX ON mh(pid,d)"); ex("ANALYZE mh")
nmh <- q("SELECT count(*) n, count(DISTINCT pid) p FROM mh")
lg("mh rows:", nmh$n, " distinct pid:", nmh$p)
ex("DROP TABLE IF EXISTS mhpid"); ex("CREATE TEMP TABLE mhpid AS SELECT DISTINCT pid FROM mh")
ex("CREATE INDEX ON mhpid(pid)"); ex("ANALYZE mhpid")

A <- list()
A$meta <- list(built=as.character(Sys.time()),
  source="the BPJS Kesehatan sample database (BPJS_DB_NAME) schema reguler (sampel rumah tangga 1% - frame tak bias untuk tren & rate populasi)",
  case_def="Pasien penyakit hati = >=1 klaim ICD-10 hepatitis virus B15-B19 ATAU sirosis/penyakit hati kronik K70-K77 (FKL15A/16/17A/18/SDX), 2015-2024. FKTP: FKP15 B15-B19/K70-K77. Kanker hati (C22) DIKELUARKAN dari set aktif (laporan Kanker) dan hanya dirujuk-silang sebagai endpoint jalur HBV/HCV->sirosis->HCC.",
  subgroup_def="Subgrup (prioritas laporan): 1 Hepatitis virus (B15-B19); 2 Sirosis & fibrosis hati (K70 alkoholik, K74 fibrosis/sirosis); 3 Gagal hati (K72); 4 Penyakit hati lain (K71/K73/K75/K76/K77).",
  decomp_def="Dekompensasi sirosis (penanda komplikasi): asites R18, varises esofagus/perdarahan I85, perdarahan GI/hematemesis-melena K92, gagal hati/ensefalopati K72, sindrom hepatorenal K76.7 (di FKL15A/16/SDX).",
  hbv_hcv_def="Etiologi HBV (B16/B18.0/B18.1) vs HCV (B17.1/B18.2) via kode 4-karakter FKL16 (PROXY; sebagian besar B18/B19 tak dispesifikasi). Klaim tidak memuat nama obat -> terapi antivirus diproksikan lewat kunjungan berulang.",
  excl_def="Karier hepatitis (Z22.5) & riwayat hepatitis (Z86.1) DIKELUARKAN dari denominator aktif; dilaporkan terpisah.",
  years="2015-2024", weight="PSTV15 (proyeksi nasional)", rank_lab=RANK_LAB,
  mh_rows=as.numeric(nmh$n), mh_pids=as.numeric(nmh$p), case_pids=ncase, fktp_tabs=fktp_tabs)

## ---- LAYER 0 cohort flow (STROBE) ------------------------------------------
lg("L0 cohort flow")
A$cohort_flow <- q(sprintf("SELECT
  (SELECT count(DISTINCT (\"PSTV01\"::bigint)::text) FROM reguler.member) member_cohort,
  (SELECT count(DISTINCT (\"PSTV01\"::bigint)::text) FROM reguler.fkrtl) any_fkrtl_claim,
  (SELECT count(DISTINCT pid) FROM mh WHERE %s) liver_dx_pts,
  (SELECT count(DISTINCT pid) FROM mh WHERE grank IN (2,3)) cirr_pts,
  (SELECT count(DISTINCT pid) FROM mh WHERE src='FKTP') fktp_liver_pts,
  (SELECT count(*) FROM mhpid) analytic_cohort",
  "liver_strict AND src='FKRTL' AND code IS NOT NULL"))
## excluded carrier/history codes (separate, NOT in active denominator)
A$excluded_codes <- q("SELECT
  count(DISTINCT (\"PSTV01\"::bigint)::text) FILTER (WHERE upper(\"FKL15A\") ~ '^Z225' OR upper(\"FKL16\") ~ '^Z225' OR upper(\"SDX\") ~ 'Z225') z225_carrier_pts,
  count(DISTINCT (\"PSTV01\"::bigint)::text) FILTER (WHERE upper(\"FKL15A\") ~ '^Z861' OR upper(\"FKL16\") ~ '^Z861' OR upper(\"SDX\") ~ 'Z861') z861_history_pts
  FROM reguler.fkrtl WHERE year BETWEEN 2015 AND 2024")

## ---- PATIENT-LEVEL backbone ------------------------------------------------
lg("patient backbone")
pt <- q("SELECT pid, max(w) w, max(sex) sex, min(birth) birth, max(seg) seg, max(kelas) kelas,
  max(prov) prov, max(kab) kab, max(dyear) dyear, min(yr) first_yr, max(yr) last_yr,
  count(*) FILTER (WHERE lvl='fktp') n_fktp,
  count(*) FILTER (WHERE lvl='fkrtl_out') n_rjtl,
  count(*) FILTER (WHERE lvl='fkrtl_inp') n_ritl,
  bool_or(grank=1) any_viral, bool_or(grank IN (2,3)) any_cirr, bool_or(grank=3) any_hepfail,
  sum(cost) total_cost, sum(cost) FILTER (WHERE grank IN (2,3)) cirr_cost, min(grank) primary_rank
  FROM mh GROUP BY pid")
lg("patients:", nrow(pt))
## bool_or() returns NULL when all rows are NULL -> coalesce flags to FALSE.
pt <- pt |> mutate(across(c(any_viral,any_cirr,any_hepfail), ~coalesce(.x, FALSE)))
pt <- pt |> mutate(grp=factor(glab(primary_rank),levels=RANK_LAB),
  age=first_yr-year(birth), age=ifelse(age<0|age>110,NA,age),
  age_kat=cut(age,c(-Inf,17,39,59,Inf),labels=c("<18","18-39","40-59",">=60")),
  sex_lab=recode(sex,`1`="Laki-laki",`2`="Perempuan",.default="Tidak diketahui"),
  seg_lab=recode(seg,`1`="Bukan Pekerja",`2`="PBI APBN",`3`="PBI APBD",`4`="PBPU (Mandiri)",`5`="PPU",.default="Missing"),
  pbi=case_when(seg %in% c(2,3)~"PBI (Disubsidi)", seg %in% c(1,4,5)~"Non-PBI", TRUE~"Missing"),
  kelas_lab=recode(kelas,`1`="Kelas I",`2`="Kelas II",`3`="Kelas III",.default="Missing"),
  visits_total=coalesce(n_fktp,0L)+coalesce(n_rjtl,0L)+coalesce(n_ritl,0L),
  any_inp=n_ritl>0, any_fktp=n_fktp>0, any_fkrtl=(n_rjtl+n_ritl)>0)
A$strata_patient <- pt |> count(grp,wt=w,name="weighted") |>
  left_join(count(pt,grp,name="raw"),by="grp") |>
  mutate(pct_w=round(100*weighted/sum(weighted),1)) |> arrange(desc(weighted))

## ---- PILLAR A: prevalence / incidence / geo --------------------------------
lg("A prev/inc/geo")
A$prev_year <- q("WITH vr AS (SELECT pid, max(w) w, yr, min(grank) grank FROM mh GROUP BY pid, yr)
  SELECT yr, grank, count(*) raw_pts, round(sum(w)) wt_pts FROM vr GROUP BY yr,grank ORDER BY yr,grank") |>
  mutate(grp=factor(glab(grank),levels=RANK_LAB))
A$prev_year_total <- A$prev_year |> group_by(yr) |>
  summarise(raw_pts=sum(raw_pts), wt_pts=sum(wt_pts), .groups="drop")
A$incidence <- pt |> filter(first_yr>=2016) |> count(first_yr,wt=w,name="wt_new") |>
  left_join(count(filter(pt,first_yr>=2016),first_yr,name="raw_new"),by="first_yr") |> rename(yr=first_yr)
## viral-hepatitis prevalence (core focus) per year
A$hep_prev_year <- q("WITH vr AS (SELECT pid, max(w) w, yr FROM mh WHERE grank=1 GROUP BY pid, yr)
  SELECT yr, count(*) raw_pts, round(sum(w)) wt_pts FROM vr GROUP BY yr ORDER BY yr")
## cirrhosis + hepatic-failure prevalence per year
A$cirrhosis_prev_year <- q("WITH vr AS (SELECT pid, max(w) w, yr FROM mh WHERE grank IN (2,3) GROUP BY pid, yr)
  SELECT yr, count(*) raw_pts, round(sum(w)) wt_pts FROM vr GROUP BY yr ORDER BY yr")
A$geo_prov <- pt |> count(prov,wt=w,name="wt_pts") |> left_join(count(pt,prov,name="raw_pts"),by="prov") |>
  left_join(prov_lu,by="prov") |> mutate(prov_name=coalesce(prov_name,"Tidak diketahui"),
  island=coalesce(island,"Tidak diketahui"), pct=round(100*wt_pts/sum(wt_pts),1)) |> arrange(desc(wt_pts))
A$geo_island <- A$geo_prov |> filter(island!="Tidak diketahui") |> group_by(island) |>
  summarise(wt_pts=sum(wt_pts),raw_pts=sum(raw_pts),.groups="drop") |>
  mutate(pct=round(100*wt_pts/sum(wt_pts),1)) |> arrange(desc(wt_pts))
A$district_prev <- pt |> filter(!is.na(kab)) |> count(kab, wt=w, name="wt_pts") |>
  left_join(count(filter(pt,!is.na(kab)),kab,name="raw_pts"),by="kab") |> arrange(desc(wt_pts))
## stable cohort (debias accrual)
A$stable_prev <- q("WITH fl AS (SELECT pid,min(yr) fy,max(yr) ly FROM mh GROUP BY pid),
  st AS (SELECT pid FROM fl WHERE fy<=2016 AND ly>=2023),
  py AS (SELECT m.pid,m.yr,max(m.w) w FROM mh m JOIN st USING(pid) GROUP BY m.pid,m.yr)
  SELECT yr, count(*) raw_pts, round(sum(w)) wt_pts FROM py GROUP BY yr ORDER BY yr")
A$stable_n <- as.numeric(q("WITH fl AS (SELECT pid,min(yr) fy,max(yr) ly FROM mh GROUP BY pid)
  SELECT count(*) n FROM fl WHERE fy<=2016 AND ly>=2023")$n)

## ===========================================================================
## THEME-SPECIFIC: viral hepatitis (HBV/HCV), cirrhosis decompensation, HCC path
## ===========================================================================
lg("Theme: viral hepatitis + cirrhosis decompensation")
## HBV vs HCV etiology among viral-hepatitis patients (FKL16 4-char proxy).
A$viral_split <- q(sprintf("WITH v AS (
  SELECT (\"PSTV01\"::bigint)::text pid, max(\"PSTV15\") w,
    bool_or(%s) hbv, bool_or(%s) hcv,
    bool_or(upper(\"FKL15A\") ~ '^B15' OR upper(\"FKL16\") ~ '^B15' OR upper(\"SDX\") ~ '(^|[^A-Z])B15') hepa
  FROM livrtl WHERE year BETWEEN 2015 AND 2024
    AND (upper(\"FKL15A\") ~ '^B1[5-9]' OR upper(\"FKL16\") ~ '^B1[5-9]' OR upper(\"SDX\") ~ '(^|[^A-Z])B1[5-9]')
  GROUP BY 1)
  SELECT CASE WHEN hbv AND hcv THEN 'HBV + HCV' WHEN hbv THEN 'Hepatitis B (HBV)'
    WHEN hcv THEN 'Hepatitis C (HCV)' WHEN hepa THEN 'Hepatitis A (akut)'
    ELSE 'Virus tak dispesifikasi (B18/B19)' END etiologi,
    count(*) raw_pts, round(sum(w)) wt_pts FROM v GROUP BY 1 ORDER BY raw_pts DESC", HBV_BOOL, HCV_BOOL)) |>
  mutate(pct=round(100*raw_pts/sum(raw_pts),1))
## HBV vs HCV chronic-hepatitis served patients per year (endemicity trend)
A$hbv_hcv_year <- q(sprintf("SELECT year::int yr,
  count(DISTINCT (\"PSTV01\"::bigint)::text) FILTER (WHERE %s) raw_hbv,
  count(DISTINCT (\"PSTV01\"::bigint)::text) FILTER (WHERE %s) raw_hcv
  FROM livrtl WHERE year BETWEEN 2015 AND 2024 GROUP BY 1 ORDER BY 1", HBV_BOOL, HCV_BOOL))

## Decompensation markers among liver patients (patient-level, on full dx + SDX)
A$decomp_markers <- q("SELECT
  count(DISTINCT (\"PSTV01\"::bigint)::text) FILTER (WHERE upper(\"FKL15A\") ~ '^R18' OR upper(\"FKL16\") ~ '^R18' OR upper(\"SDX\") ~ '(^|[^A-Z])R18') ascites,
  count(DISTINCT (\"PSTV01\"::bigint)::text) FILTER (WHERE upper(\"FKL15A\") ~ '^I85' OR upper(\"FKL16\") ~ '^I85' OR upper(\"SDX\") ~ '(^|[^A-Z])I85') varices,
  count(DISTINCT (\"PSTV01\"::bigint)::text) FILTER (WHERE upper(\"FKL15A\") ~ '^K92' OR upper(\"FKL16\") ~ '^K92' OR upper(\"SDX\") ~ '(^|[^A-Z])K92') gibleed,
  count(DISTINCT (\"PSTV01\"::bigint)::text) FILTER (WHERE upper(\"FKL15A\") ~ '^K72' OR upper(\"FKL16\") ~ '^K72' OR upper(\"SDX\") ~ '(^|[^A-Z])K72') hepfail,
  count(DISTINCT (\"PSTV01\"::bigint)::text) FILTER (WHERE upper(\"FKL15A\") ~ '^K767' OR upper(\"FKL16\") ~ '^K767' OR upper(\"SDX\") ~ '(^|[^A-Z])K767') hepatorenal
  FROM livrtl WHERE year BETWEEN 2015 AND 2024")
## Decompensated-cirrhosis cohort: cirrhosis/hepatic-failure patients with any decomp marker
A$decomp_cohort <- q(sprintf("WITH cir AS (SELECT DISTINCT pid FROM mh WHERE grank IN (2,3)),
  dec AS (SELECT DISTINCT (\"PSTV01\"::bigint)::text pid FROM livrtl WHERE year BETWEEN 2015 AND 2024 AND %s)
  SELECT (SELECT count(*) FROM cir) n_cirrhosis,
    (SELECT count(*) FROM cir JOIN dec USING(pid)) n_decompensated,
    round(100.0*(SELECT count(*) FROM cir JOIN dec USING(pid))/NULLIF((SELECT count(*) FROM cir),0),1) pct_decompensated", DECOMP_BOOL))
## Decompensated INPATIENT admissions per year (a liver-crisis / catastrophic marker)
A$decomp_year <- q(sprintf("SELECT year::int yr,
   count(*) FILTER (WHERE \"FKL10\"=2 AND %s) raw_decomp_adm,
   count(DISTINCT (\"PSTV01\"::bigint)::text) FILTER (WHERE \"FKL10\"=2 AND %s) raw_decomp_pts
   FROM livrtl WHERE year BETWEEN 2015 AND 2024 GROUP BY 1 ORDER BY 1", DECOMP_BOOL, DECOMP_BOOL))
## CFR of decompensated-cirrhosis / hepatic-failure INPATIENT admissions (severe endpoint)
A$cfr_decomp <- q(sprintf("SELECT count(*) n_adm, count(*) FILTER (WHERE \"FKL14\"=3) n_death,
   round(100.0*count(*) FILTER (WHERE \"FKL14\"=3)/NULLIF(count(*),0),2) cfr_pct
   FROM livrtl WHERE year BETWEEN 2015 AND 2024 AND \"FKL10\"=2 AND %s", DECOMP_BOOL))
## LOS for decompensated-cirrhosis inpatient admissions
A$decomp_los <- q(sprintf("SELECT count(*) n_inp, round(avg(los)::numeric,1) mean_los,
   percentile_cont(0.5) WITHIN GROUP (ORDER BY los) median_los,
   percentile_cont(0.9) WITHIN GROUP (ORDER BY los) p90_los
   FROM (SELECT (\"FKL04\"::date - \"FKL03\"::date) los FROM livrtl
     WHERE year BETWEEN 2015 AND 2024 AND \"FKL10\"=2 AND %s
     AND \"FKL04\" IS NOT NULL AND \"FKL03\" IS NOT NULL AND (\"FKL04\"::date-\"FKL03\"::date) BETWEEN 0 AND 120) z", DECOMP_BOOL))
## Hepatitis -> cirrhosis progression: of viral-hep patients, share reaching cirrhosis + time
A$progression <- q("WITH hep AS (SELECT pid, min(d) FILTER (WHERE grank=1) hep_first FROM mh GROUP BY pid),
   cir AS (SELECT pid, min(d) FILTER (WHERE grank IN (2,3)) cir_first FROM mh GROUP BY pid)
   SELECT count(*) n_viral, count(*) FILTER (WHERE cir_first IS NOT NULL) n_progressed,
     round(100.0*count(*) FILTER (WHERE cir_first IS NOT NULL)/count(*),1) pct_progressed,
     round(percentile_cont(0.5) WITHIN GROUP (ORDER BY (cir_first-hep_first))
        FILTER (WHERE cir_first IS NOT NULL AND cir_first>=hep_first)) median_days_hep_to_cirr
   FROM hep LEFT JOIN cir USING(pid) WHERE hep_first IS NOT NULL")
## HCC (C22) cross-reference: liver-disease patients who also carry a liver-cancer claim
## (C22 EXCLUDED from the active set; this is the HBV/HCV->cirrhosis->HCC pathway endpoint)
A$hcc_link <- q("WITH hcc AS (SELECT DISTINCT (\"PSTV01\"::bigint)::text pid FROM reguler.fkrtl
   WHERE year BETWEEN 2015 AND 2024 AND (upper(\"FKL15A\") ~ '^C22' OR upper(\"FKL16\") ~ '^C22' OR upper(\"SDX\") ~ '(^|[^A-Z])C22'))
  SELECT (SELECT count(*) FROM mhpid) n_liver_pts,
    (SELECT count(*) FROM mhpid p JOIN hcc USING(pid)) n_with_hcc,
    round(100.0*(SELECT count(*) FROM mhpid p JOIN hcc USING(pid))/NULLIF((SELECT count(*) FROM mhpid),0),1) pct_hcc")
## Antiviral-treatment / monitoring PROXY: among viral-hepatitis patients, distribution
## of FKRTL outpatient visits per patient-year (regular monitoring = on-treatment proxy;
## claims carry NO drug names, so this is a repeat-visit proxy only).
A$hep_visits_band <- q("WITH sy AS (SELECT pid, yr, count(*) FILTER (WHERE lvl='fkrtl_out') nv
   FROM mh WHERE grank=1 GROUP BY pid,yr)
  SELECT CASE WHEN nv=0 THEN '0 (tak ada rawat jalan)' WHEN nv BETWEEN 1 AND 2 THEN '1-2 (sporadis)'
    WHEN nv BETWEEN 3 AND 5 THEN '3-5 (rutin)' WHEN nv BETWEEN 6 AND 11 THEN '6-11 (intensif)'
    ELSE '12+ (sangat intensif)' END band, count(*) n_ptyr FROM sy GROUP BY 1 ORDER BY 1")
A$hep_visits_summary <- q("WITH sy AS (SELECT pid, yr, count(*) FILTER (WHERE lvl='fkrtl_out') nv
   FROM mh WHERE grank=1 GROUP BY pid,yr)
  SELECT round(avg(nv)::numeric,1) mean_visits,
   percentile_cont(0.5) WITHIN GROUP (ORDER BY nv) median_visits,
   round(100.0*count(*) FILTER (WHERE nv>=3)/NULLIF(count(*),0),1) pct_ge3_monitoring FROM sy WHERE nv>0")

## ---- PILLAR B: FKTP ---------------------------------------------------------
lg("B FKTP")
A$fktp_dx <- q("SELECT grank, count(*) raw, round(sum(w)) wt FROM mh WHERE src='FKTP' GROUP BY grank ORDER BY wt DESC") |>
  mutate(grp=factor(glab(grank),levels=RANK_LAB))
A$fktp_year <- q("SELECT yr, count(*) raw, round(sum(w)) wt FROM mh WHERE src='FKTP' GROUP BY yr ORDER BY yr")
ptc <- pt |> mutate(grpc=case_when(any_fktp & any_fkrtl~"FKTP + FKRTL", any_fktp & !any_fkrtl~"FKTP saja",
                                   !any_fktp & any_fkrtl~"FKRTL saja", TRUE~"Lainnya"))
A$coverage <- ptc |> count(grpc, wt=w, name="wt") |> left_join(count(ptc, grpc, name="raw"), by="grpc") |>
  mutate(pct=round(100*wt/sum(wt),1)) |> arrange(desc(wt))

## ---- PILLAR C: FKRTL severity/LOS/setting ----------------------------------
lg("C FKRTL")
A$util_year <- q("SELECT yr, lvl, count(*) raw_visits, round(sum(w)) wt_visits FROM mh GROUP BY yr,lvl ORDER BY yr,lvl") |>
  mutate(level=recode(lvl, fktp="FKTP (Primer)", fkrtl_out="FKRTL Rawat Jalan", fkrtl_inp="FKRTL Rawat Inap"))
A$los <- q("SELECT grank, count(*) n_inp, round(avg(los)::numeric,1) mean_los,
  percentile_cont(0.5) WITHIN GROUP (ORDER BY los) median_los,
  percentile_cont(0.25) WITHIN GROUP (ORDER BY los) q1, percentile_cont(0.75) WITHIN GROUP (ORDER BY los) q3
  FROM (SELECT grank,(dis-d) los FROM mh WHERE lvl='fkrtl_inp' AND liver_strict AND dis IS NOT NULL AND d IS NOT NULL
        AND (dis-d) BETWEEN 0 AND 365) z GROUP BY grank ORDER BY grank") |>
  mutate(grp=factor(glab(grank),levels=RANK_LAB))
A$los_class <- q("SELECT kelas_rs, count(*) n_inp, round(avg(los)::numeric,1) mean_los,
  percentile_cont(0.5) WITHIN GROUP (ORDER BY los) median_los
  FROM (SELECT CASE WHEN htype IN (1,5,9) THEN 'RS Kelas A' WHEN htype IN (2,6,10) THEN 'RS Kelas B'
      WHEN htype IN (3,7,11) THEN 'RS Kelas C' WHEN htype IN (4,8,12) THEN 'RS Kelas D'
      WHEN htype=25 THEN 'Klinik' ELSE 'RS Khusus/Lain' END kelas_rs,
      (dis-d) los FROM mh WHERE lvl='fkrtl_inp' AND liver_strict AND dis IS NOT NULL AND d IS NOT NULL AND (dis-d) BETWEEN 0 AND 365) z
  GROUP BY kelas_rs ORDER BY n_inp DESC")
A$setting_split <- q("SELECT CASE WHEN lvl='fkrtl_inp' THEN 'Rawat Inap (RITL)' ELSE 'Rawat Jalan (RJTL)' END setting,
  count(*) raw, round(sum(w)) wt FROM mh WHERE src='FKRTL' GROUP BY 1 ORDER BY wt DESC")
A$ownership <- q("SELECT CASE WHEN own=9 THEN 'Swasta' WHEN own BETWEEN 1 AND 8 THEN 'Publik' ELSE 'Lainnya' END owner,
  count(*) raw, round(sum(w)) wt FROM mh WHERE src='FKRTL' GROUP BY 1 ORDER BY wt DESC")
A$emergency_year <- q("SELECT yr, count(*) FILTER(WHERE poli IN (7,14)) raw_igd, count(*) tot_fkrtl,
   round(sum(w) FILTER(WHERE poli IN (7,14))) wt_igd FROM mh WHERE src='FKRTL' GROUP BY yr ORDER BY yr") |>
  mutate(pct_igd=round(100*raw_igd/tot_fkrtl,1))

## ---- PILLAR D: Inter - referral & connectivity -----------------------------
lg("D referral")
A$referral_rate_year <- q("SELECT year::int yr,
   round(100.0*count(*) FILTER(WHERE \"FKP02\" IS NOT NULL AND trim(\"FKP02\")<>'')/count(*),1) pct_via_fktp
   FROM livrtl WHERE year BETWEEN 2015 AND 2024 GROUP BY yr ORDER BY yr")
A$referrer_type <- q("SELECT \"FKL28\"::int code, count(*) raw FROM livrtl
   WHERE year BETWEEN 2015 AND 2024 AND \"FKL28\" IS NOT NULL AND \"FKL28\"<>98 GROUP BY 1 ORDER BY raw DESC") |>
  mutate(perujuk=recode(code,`1`="Puskesmas",`2`="Rumah Sakit",`3`="Klinik Pratama",`4`="Dokter Umum",
    `5`="Klinik Utama",`6`="Apotik",`7`="Dokter Gigi",`8`="Laboratorium",`9`="Pemerintah", .default="Lainnya"),
    pct=round(100*raw/sum(raw),1))
A$referral_geo <- q("SELECT
   count(*) FILTER(WHERE \"FKL05\"=\"FKL25\" AND \"FKL06\"=\"FKL26\") same_kab,
   count(*) FILTER(WHERE \"FKL05\"=\"FKL25\" AND \"FKL06\"<>\"FKL26\") cross_kab,
   count(*) FILTER(WHERE \"FKL05\"<>\"FKL25\") cross_prov, count(*) tot
   FROM livrtl WHERE year BETWEEN 2015 AND 2024 AND \"FKL10\"=2 AND \"FKL25\" IS NOT NULL AND \"FKL25\"<>98")

## ---- PILLAR E: member <-> facility geography -------------------------------
lg("E member-faskes geo")
A$mf_geo <- q("SELECT count(*) tot,
   round(100.0*count(*) FILTER(WHERE \"PSTV09\"=\"PSTV13\")/count(*),1) same_prov,
   round(100.0*count(*) FILTER(WHERE \"PSTV10\"=\"PSTV14\")/count(*),1) same_kab
   FROM reguler.member m JOIN mhpid p ON (m.\"PSTV01\"::bigint)::text=p.pid
   WHERE \"PSTV09\" IS NOT NULL AND \"PSTV13\" IS NOT NULL")
A$mf_geo_prov <- q("SELECT \"PSTV09\"::int prov, count(*) members,
   round(100.0*count(*) FILTER(WHERE \"PSTV10\"=\"PSTV14\")/count(*),1) pct_same_kab
   FROM reguler.member m JOIN mhpid p ON (m.\"PSTV01\"::bigint)::text=p.pid
   WHERE \"PSTV09\" IS NOT NULL AND \"PSTV13\" IS NOT NULL GROUP BY 1 HAVING count(*)>=50")

## ---- PILLAR F: process / outcome / mortality -------------------------------
lg("F outcome/mortality")
## in-hospital mortality (FKL14=3) by year, liver disease has REAL mortality
A$mort_inhosp <- q("SELECT yr, count(*) raw_deaths, round(sum(w)) wt_deaths FROM mh
  WHERE src='FKRTL' AND fkl14=3 GROUP BY yr ORDER BY yr")
A$mort_pstv18 <- pt |> filter(!is.na(dyear)) |> count(dyear,wt=w,name="wt_deaths") |>
  left_join(count(filter(pt,!is.na(dyear)),dyear,name="raw_deaths"),by="dyear")
A$mort_overall <- list(n_pts=nrow(pt), deaths_pstv18=sum(!is.na(pt$dyear)),
  deaths_pstv18_wt=round(sum(pt$w[!is.na(pt$dyear)])),
  crude_pct=round(100*sum(!is.na(pt$dyear))/nrow(pt),2))
## mortality among cirrhosis/hepatic-failure vs viral-hepatitis-only patients
A$mort_by_grp <- pt |> mutate(grp2=case_when(any_cirr~"Sirosis/Gagal Hati", any_viral~"Hepatitis Virus (tanpa sirosis)", TRUE~"Penyakit Hati Lain")) |>
  group_by(grp2) |> summarise(n_pts=n(), wt_pts=round(sum(w)),
    deaths=sum(!is.na(dyear)), wt_deaths=round(sum(w[!is.na(dyear)])),
    mort_pct=round(100*mean(!is.na(dyear)),1), .groups="drop") |> arrange(desc(mort_pct))
## in-hospital CFR by setting (inpatient), overall liver
A$cfr_inp <- q("SELECT count(*) n_inp, count(*) FILTER(WHERE fkl14=3) n_death,
  round(100.0*count(*) FILTER(WHERE fkl14=3)/count(*),2) cfr_pct FROM mh WHERE lvl='fkrtl_inp' AND liver_strict")
## continuity: median interval between successive liver FKRTL visits (follow-up proxy)
A$visit_gap <- q("WITH g AS (SELECT pid, d - lag(d) OVER (PARTITION BY pid ORDER BY d) gap
     FROM mh WHERE src='FKRTL' AND d IS NOT NULL)
  SELECT count(*) n_gaps, round(percentile_cont(0.5) WITHIN GROUP (ORDER BY gap)) median_gap,
   round(100.0*count(*) FILTER(WHERE gap>365)/count(*),1) pct_gap_gt365 FROM g WHERE gap IS NOT NULL AND gap>0")

## ---- PILLAR G: comorbidity (FKL15A + SDX) ----------------------------------
lg("G comorbidity")
N_LIV <- nrow(pt); A$n_liver_pts <- N_LIV
## CORRECTED 7 Nov 2026 (edition 4): comorbidity is read from referral claims only, so its share is taken over the
## patients who have referral claims (livrtl), as the report states, not over the whole analytic cohort (pt, which also
## holds patients seen only in primary care). The earlier edition divided by N_LIV and printed 27.7 for hypertension.
N_RTL <- as.numeric(q("SELECT count(DISTINCT (\"PSTV01\"::bigint)::text) n FROM livrtl WHERE year BETWEEN 2015 AND 2024")$n)
A$n_referral_pts <- N_RTL
cmd <- function(rx) sprintf("count(DISTINCT CASE WHEN dx ~ '^%1$s' OR sdx ~ '(^|[^A-Z])%1$s' THEN pid END)", rx)
A$comorbid <- q(sprintf("SELECT %s dm, %s ht, %s ihd, %s obesity, %s ckd, %s anemia, %s hiv, %s tb
  FROM (SELECT (f.\"PSTV01\"::bigint)::text pid, upper(f.\"FKL15A\") dx, upper(f.\"SDX\") sdx FROM livrtl f
        WHERE f.year BETWEEN 2015 AND 2024) f JOIN mhpid p USING (pid)",
   cmd('E1[0-4]'),cmd('I1[0-5]'),cmd('I2[0-5]'),cmd('E6[5-8]'),cmd('N1[789]'),cmd('D6[0-4]'),cmd('B2[0-4]'),cmd('A1[5-9]'))) |>
  tidyr::pivot_longer(everything(), names_to="key", values_to="n_pts") |>
  mutate(komorbid=recode(key, dm="Diabetes (E10-14)", ht="Hipertensi (I10-15)",
    ihd="Penyakit Jantung Iskemik (I20-25)", obesity="Obesitas (E65-68)", ckd="Penyakit Ginjal Kronik (N17-19)",
    anemia="Anemia (D60-64)", hiv="HIV (B20-24)", tb="Tuberkulosis (A15-19)"),
    n_pts=as.numeric(n_pts), pct=round(100*n_pts/N_RTL,1)) |> arrange(desc(n_pts)) |> select(komorbid,n_pts,pct)
## CORRECTED 7 Nov 2026 (edition 4): a missing diagnosis field is not a diagnosis. Each term is COALESCEd to false;
## before, a patient whose fields were all empty for one condition got NULL, the sum became NULL and the CASE below
## put that patient in the 3+ row (16.6 per cent in edition 2, arithmetically impossible against the condition counts).
A$comorbid_count <- q("WITH c AS (
  SELECT (f.\"PSTV01\"::bigint)::text pid,
   max(COALESCE((f.\"FKL15A\" ~ '^E1[0-4]' OR f.\"SDX\" ~ '(^|[^A-Z])E1[0-4]'), false)::int)+
   max(COALESCE((f.\"FKL15A\" ~ '^I1[0-5]' OR f.\"SDX\" ~ '(^|[^A-Z])I1[0-5]'), false)::int)+
   max(COALESCE((f.\"FKL15A\" ~ '^I2[0-5]' OR f.\"SDX\" ~ '(^|[^A-Z])I2[0-5]'), false)::int)+
   max(COALESCE((f.\"FKL15A\" ~ '^N1[789]' OR f.\"SDX\" ~ '(^|[^A-Z])N1[789]'), false)::int)+
   max(COALESCE((f.\"FKL15A\" ~ '^E6[5-8]' OR f.\"SDX\" ~ '(^|[^A-Z])E6[5-8]'), false)::int) ncc
  FROM livrtl f JOIN mhpid p ON (f.\"PSTV01\"::bigint)::text=p.pid
  WHERE f.year BETWEEN 2015 AND 2024 GROUP BY 1)
  SELECT CASE WHEN ncc=0 THEN '0' WHEN ncc=1 THEN '1' WHEN ncc=2 THEN '2' ELSE '3+' END n_komorbid,
   count(*) n_pts FROM c GROUP BY 1 ORDER BY 1") |>
  mutate(n_pts=as.numeric(n_pts), pct=round(100*n_pts/sum(n_pts),1))

## ---- PILLAR H: economics ----------------------------------------------------
lg("H economics")
A$cost_year <- q("SELECT yr, count(*) n_claims, round(sum(cost*w)/1e9,1) total_bil_idr,
  round(avg(cost)) mean_cost, percentile_cont(0.5) WITHIN GROUP (ORDER BY cost) median_cost
  FROM mh WHERE src='FKRTL' AND cost IS NOT NULL GROUP BY yr ORDER BY yr")
## cirrhosis / hepatic-failure cost trend vs all-liver cost (catastrophic-cost framing)
A$cirr_cost_year <- q("SELECT yr, round(sum(cost*w) FILTER(WHERE grank IN (2,3))/1e9,1) cirr_bil,
  round(sum(cost*w)/1e9,1) all_liver_bil, count(*) FILTER(WHERE grank IN (2,3)) n_cirr_claims
  FROM mh WHERE src='FKRTL' AND cost IS NOT NULL GROUP BY yr ORDER BY yr")
A$cost_setting <- q("SELECT CASE
   WHEN lvl='fkrtl_inp' AND grank IN (2,3) THEN 'Sirosis/Gagal Hati - Rawat Inap'
   WHEN lvl='fkrtl_inp' AND grank=1 THEN 'Hepatitis Virus - Rawat Inap'
   WHEN lvl='fkrtl_inp' THEN 'Penyakit Hati Lain - Rawat Inap'
   ELSE 'Rawat Jalan Hati' END kategori,
   count(*) n_claims, round(sum(cost*w)/1e9,2) total_bil_idr, round(avg(cost)) mean_cost
   FROM mh WHERE src='FKRTL' AND cost IS NOT NULL GROUP BY 1 ORDER BY total_bil_idr DESC")
A$cbg_top <- q("SELECT cbg, count(*) n_claims, round(sum(cost*w)/1e9,2) total_bil_idr, round(avg(cost)) mean_cost
  FROM mh WHERE src='FKRTL' AND cbg IS NOT NULL AND cbg<>'' GROUP BY cbg ORDER BY total_bil_idr DESC LIMIT 15")
## cost per cirrhosis inpatient admission per year (catastrophic per-episode)
A$cirr_cost_per_adm <- q("SELECT yr, count(*) n_adm, round(avg(cost)) mean_cost_per_adm,
   percentile_cont(0.5) WITHIN GROUP (ORDER BY cost) median_cost_per_adm
   FROM mh WHERE src='FKRTL' AND lvl='fkrtl_inp' AND grank IN (2,3) AND cost IS NOT NULL GROUP BY yr ORDER BY yr")
## Pareto (weighted cost concentration)
pc <- pt |> filter(!is.na(total_cost) & total_cost>0) |> arrange(desc(total_cost)) |>
  mutate(wc=total_cost*w, cum=cumsum(wc)/sum(wc), cump=cumsum(w)/sum(w))
A$pareto <- data.frame(top_pct=c(1,5,10,20),
  spend_share=sapply(c(.01,.05,.10,.20), function(p) round(100*pc$cum[which(pc$cump>=p)[1]],1)))
A$cost_total_bil <- round(sum(pt$total_cost*pt$w,na.rm=TRUE)/1e9,1)
A$cirr_cost_total_bil <- round(sum(pt$cirr_cost*pt$w,na.rm=TRUE)/1e9,1)

## ===========================================================================
## Table 1 - sample characteristics (FKTP / FKRTL / Overall / General Pop) ====
## ===========================================================================
lg("Table 1 + General Pop genm")
ex("DROP TABLE IF EXISTS genm")
ex("CREATE TEMP TABLE genm AS SELECT DISTINCT ON ((\"PSTV01\"::bigint)::text) (\"PSTV01\"::bigint)::text pid,
   \"PSTV15\"::numeric w, \"PSTV05\"::int sex, \"PSTV08\"::int seg, \"PSTV07\"::int kelas, \"PSTV09\"::int prov,
   (2024 - EXTRACT(YEAR FROM \"PSTV03\"::date))::int age
   FROM reguler.member ORDER BY (\"PSTV01\"::bigint)::text, member_year DESC NULLS LAST")
ex("ANALYZE genm")
gen <- q("SELECT chr, level, round(100.0*sum(w)/sum(sum(w)) OVER (PARTITION BY chr),1) pct, count(*) n FROM (
    SELECT w,'Jenis Kelamin' chr, CASE sex WHEN 1 THEN 'Laki-laki' WHEN 2 THEN 'Perempuan' END level FROM genm WHERE sex IN (1,2)
    UNION ALL SELECT w,'Kelompok Usia', CASE WHEN age<18 THEN '<18' WHEN age<40 THEN '18-39' WHEN age<60 THEN '40-59' ELSE '>=60' END FROM genm WHERE age BETWEEN 0 AND 110
    UNION ALL SELECT w,'Segmentasi (Membership)', CASE seg WHEN 1 THEN 'Bukan Pekerja' WHEN 2 THEN 'PBI APBN' WHEN 3 THEN 'PBI APBD' WHEN 4 THEN 'PBPU (Mandiri)' WHEN 5 THEN 'PPU' END FROM genm WHERE seg IN (1,2,3,4,5)
    UNION ALL SELECT w,'Kelas Rawat', CASE kelas WHEN 1 THEN 'Kelas I' WHEN 2 THEN 'Kelas II' WHEN 3 THEN 'Kelas III' END FROM genm WHERE kelas IN (1,2,3)
    UNION ALL SELECT w,'Pulau', CASE WHEN prov BETWEEN 11 AND 21 THEN 'Sumatera' WHEN prov BETWEEN 31 AND 36 THEN 'Jawa'
       WHEN prov BETWEEN 51 AND 53 THEN 'Bali-Nusra' WHEN prov BETWEEN 61 AND 65 THEN 'Kalimantan'
       WHEN prov BETWEEN 71 AND 76 THEN 'Sulawesi' WHEN prov>=81 THEN 'Maluku-Papua' END FROM genm WHERE prov IS NOT NULL
  ) z WHERE level IS NOT NULL GROUP BY chr, level")
A$genpop_dist <- gen |> rename(char=chr)
gp_n <- q("SELECT count(*) raw, round(sum(w)) wt FROM genm")
pt$island <- coalesce(prov_lu$island[match(pt$prov,prov_lu$prov)],"Tidak diketahui")
wdist <- function(df,var,lab){
  df |> filter(!is.na(.data[[var]]) & !.data[[var]] %in% c("Missing","Tidak diketahui")) |>
    count(level=as.character(.data[[var]]), wt=w, name="n") |>
    mutate(pct=round(100*n/sum(n),1), char=lab) |> select(char,level,pct) }
col_long <- function(df, with_grp){
  out <- bind_rows(wdist(df,"sex_lab","Jenis Kelamin"), wdist(df,"age_kat","Kelompok Usia"),
    wdist(df,"seg_lab","Segmentasi (Membership)"), wdist(df,"kelas_lab","Kelas Rawat"),
    wdist(df,"island","Pulau"))
  if(with_grp) out <- bind_rows(out, wdist(df,"grp","Kelompok Diagnostik"))
  out }
char_order <- c("Jenis Kelamin","Kelompok Usia","Segmentasi (Membership)","Kelas Rawat","Pulau","Kelompok Diagnostik")
o  <- col_long(pt,TRUE)    |> rename(Overall=pct)
ff <- col_long(filter(pt,any_fktp),TRUE)  |> rename(FKTP=pct)
fr <- col_long(filter(pt,any_fkrtl),TRUE) |> rename(FKRTL=pct)
gp <- gen |> transmute(char=chr, level, GeneralPop=pct)
A$table1 <- ff |> full_join(fr,by=c("char","level")) |> full_join(o,by=c("char","level")) |>
  full_join(gp,by=c("char","level")) |>
  mutate(char=factor(char,levels=char_order)) |> arrange(char, desc(Overall)) |>
  select(char,level,FKTP,FKRTL,Overall,GeneralPop)
A$table1_n <- data.frame(kolom=c("FKTP","FKRTL","Overall","GeneralPop"),
  wt=c(round(sum(pt$w[pt$any_fktp])), round(sum(pt$w[pt$any_fkrtl])), round(sum(pt$w)), as.numeric(gp_n$wt)),
  raw=c(sum(pt$any_fktp), sum(pt$any_fkrtl), nrow(pt), as.numeric(gp_n$raw)))

## ===========================================================================
## Pillar I - equity & representation vs general pop ==========================
## ===========================================================================
lg("I equity")
A$genpop_prov <- q("SELECT prov, count(*) raw, round(sum(w)) wt FROM genm WHERE prov IS NOT NULL GROUP BY prov")
A$genpop_seg  <- q("SELECT seg, count(*) raw, round(sum(w)) wt FROM genm WHERE seg IN (1,2,3,4,5) GROUP BY seg")
## served-rate per province, SUPPRESS provinces with < 30 raw patients (unstable rate)
A$served_rate_prov <- A$geo_prov |> select(prov, prov_name, island, raw_pts, liver_wt=wt_pts) |>
  left_join(A$genpop_prov |> select(prov, genpop_wt=wt), by="prov") |>
  filter(!is.na(genpop_wt) & genpop_wt>0 & !is.na(prov_name) & prov_name!="Tidak diketahui" & raw_pts>=30) |>
  mutate(rate_per100k=round(liver_wt/genpop_wt*1e5,0)) |> arrange(desc(rate_per100k))
A$prov_suppressed <- A$geo_prov |> filter(prov_name!="Tidak diketahui", raw_pts<30) |> select(prov_name, raw_pts)
seg_lab_map <- c(`1`="Bukan Pekerja",`2`="PBI APBN",`3`="PBI APBD",`4`="PBPU (Mandiri)",`5`="PPU")
liver_seg <- pt |> filter(seg %in% 1:5) |> count(seg, wt=w, name="liver_wt")
A$ses_gradient <- liver_seg |> left_join(A$genpop_seg |> select(seg, genpop_wt=wt), by="seg") |>
  mutate(segmen=seg_lab_map[as.character(seg)],
         pbi=ifelse(seg %in% c(2,3),"PBI (disubsidi)","Non-PBI"),
         rate_per1000=round(liver_wt/genpop_wt*1000,2)) |> arrange(desc(rate_per1000))
## CIRRHOSIS/hepatic-failure served-rate by segment (the severe, high-cost endpoint)
cirr_seg <- pt |> filter(seg %in% 1:5, any_cirr) |> count(seg, wt=w, name="cirr_wt")
A$ses_gradient_cirr <- cirr_seg |> left_join(A$genpop_seg |> select(seg, genpop_wt=wt), by="seg") |>
  mutate(segmen=seg_lab_map[as.character(seg)],
         pbi=ifelse(seg %in% c(2,3),"PBI (disubsidi)","Non-PBI"),
         rate_per100k=round(cirr_wt/genpop_wt*1e5,1)) |> arrange(desc(rate_per100k))
## CIRRHOSIS served-rate per province (deserts, severe-endpoint access)
cirr_prov <- pt |> filter(any_cirr) |> count(prov, wt=w, name="cirr_wt") |>
  left_join(count(filter(pt,any_cirr),prov,name="raw_pts"),by="prov")
A$cirr_rate_prov <- cirr_prov |> left_join(prov_lu, by="prov") |>
  left_join(A$genpop_prov |> select(prov, genpop_wt=wt), by="prov") |>
  filter(!is.na(genpop_wt) & genpop_wt>0 & !is.na(prov_name) & raw_pts>=20) |>
  mutate(rate_per100k=round(cirr_wt/genpop_wt*1e5,0)) |> arrange(desc(rate_per100k))
A$repr_index <- A$table1 |> filter(!is.na(GeneralPop) & GeneralPop>0) |>
  mutate(repr=round(Overall/GeneralPop,2)) |> select(char,level,Overall,GeneralPop,repr)
A$served_rate_island <- A$served_rate_prov |> group_by(island) |>
  summarise(liver_wt=sum(liver_wt), genpop_wt=sum(genpop_wt), .groups="drop") |>
  mutate(rate_per100k=round(liver_wt/genpop_wt*1e5,0)) |> arrange(desc(rate_per100k))

## ---- save A$pt LAST (after island col + all derived cols) ------------------
A$pt <- pt
saveRDS(A, file.path(OUT,"liver_hepatitis_jkn_aggregates.rds"))
lg("SAVED bundle. DONE.")
dbDisconnect(con)
cat("\n== HEADLINES ==\n")
print(A$cohort_flow); print(A$strata_patient)
cat("viral etiology split:\n"); print(A$viral_split)
cat("decomp cohort:\n"); print(A$decomp_cohort); print(A$decomp_markers)
cat("CFR decompensated:\n"); print(A$cfr_decomp)
cat("hep->cirrhosis progression:\n"); print(A$progression)
cat("HCC cross-ref:\n"); print(A$hcc_link)
cat("mortality by group:\n"); print(A$mort_by_grp)
cat("excluded codes:\n"); print(A$excluded_codes)
cat("cirrhosis cost total (miliar):", A$cirr_cost_total_bil, " all liver (miliar):", A$cost_total_bil, "\n")
print(A$prov_suppressed)
cat("DONE\n")
