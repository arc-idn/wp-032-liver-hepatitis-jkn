## ==========================================================================
## NCD-T-04 Liver Disease and Viral Hepatitis (JKN Services)
## 00_extract.R: DATABASE STEP, raw rows only, no analytic decisions.
##
## Who runs it: a person with authorised access to the BPJS Kesehatan Sample Data database (schema `reguler`),
## once. The report never runs it. Login: PGPASSWORD or ~/.pgpass (never a password in a file).
##   Rscript R/00_extract.R          (from inside the project folder, any sub-folder)
## SELECT only, in one read-only snapshot (REPEATABLE READ, READ ONLY); nothing is written to the database.
##
## What it writes (data/raw/, patient-level, stays in the Project Center folder, never in a Hub card):
##   livrtl_dx.csv.gz       one row per referral claim (FKRTL, 2015-2024) of a liver patient, raw columns with their BPJS names:
##                          pid, year, FKL10 (outpatient 1 / inpatient 2), the diagnosis fields FKL15A FKL16 FKL17A FKL18 SDX,
##                          PSTV15 (participant weight of the claim row), FKL19A (INA-CBG text), FKL47 (CLAIMED amount) and
##                          FKL48 (VERIFIED amount). The first columns are the ones edition 4 wrote for the comorbidity tables
##                          of pillar G; the last four were added for edition 5, in which every cost figure follows FKL48
##                          (PI decision of 7 November 2026: the verified amount, never the claimed amount).
##   member_province.csv.gz one row per patient of the analytic cohort (the pids of data/frozen/.../pt_frame.csv.gz):
##                          pid and prov_member (PSTV09 of the participant record in the most recent sample edition). The
##                          province and island cost columns of the report group patients by it (as the engine's second
##                          script did).
##   extract_log.csv        when it ran and what it wrote: rows and patients (count(*) cast to int, as the standard asks),
##                          the rows that pass the case rule and how many of them carry a positive FKL47 and FKL48.
##
## Which patients: the engine's own case filter (the same predicate as R/sql_engine/01_engine_liver_hepatitis.R,
## LIV_DX_BOOL): a referral claim carrying B15-B19 or K70-K77 in FKL15A, FKL16, FKL17A, FKL18 or SDX. It selects rows;
## every derived variable (the comorbidity flags, the case universe, the group, the cost tables) is made in R or Python
## after the extract (py/comorbidity.py, py/cost_fkl48.py), never in SQL.
## Expected (stops when different): 24,218 patients and 634,996 claim rows (the edition 4 extract, the engine's cohort flow);
## 80,878 of those rows pass the case rule (the engine's referral-level visits, all with FKL47 > 0).
##
## Porting traps kept from the standard: PSTV01 is text in fkrtl, so it is cast with ("PSTV01"::bigint)::text;
## counts are cast to int; FKL15A is NULL in 2015 and 2016 (the diagnosis lives in FKL16 those years).
## ==========================================================================
suppressPackageStartupMessages({ library(DBI); library(RPostgres); library(readr) })

## ---- project root (relative paths only): the folder that holds NCD-T-04.Rproj ----
PROJ <- local({
  d <- normalizePath(getwd())
  while (!file.exists(file.path(d, "NCD-T-04.Rproj"))) {
    p <- dirname(d); if (p == d) stop("Run this script from inside the NCD-T-04 project folder.")
    d <- p
  }
  d
})
RAW <- file.path(PROJ, "analysis", "data", "raw"); dir.create(RAW, showWarnings = FALSE, recursive = TRUE)
FROZEN <- file.path(PROJ, "analysis", "data", "frozen", "liver_jkn_aggregates")
## the patients of the analytic cohort, frozen from the engine bundle by R/00b_freeze_patient_frame.R (no database)
pt_pids <- as.character(read_csv(file.path(FROZEN, "pt_frame.csv.gz"), col_types = cols_only(pid = col_character()))$pid)
if (length(pt_pids) != 27191L) stop("pt_frame.csv.gz should hold the 27,191 patients of the analytic cohort, it holds ", length(pt_pids), ".")

## ---- database login: PGPASSWORD or ~/.pgpass only ----
if (!nzchar(Sys.getenv("BPJS_DB_PASSWORD")) && !file.exists(file.path(Sys.getenv("HOME"), ".pgpass")))
  stop("Set PGPASSWORD (or provide ~/.pgpass) before running this database step.")
con <- dbConnect(RPostgres::Postgres(),
  dbname = Sys.getenv("BPJS_DB_NAME"), host = Sys.getenv("BPJS_DB_HOST"),
  port = as.integer(Sys.getenv("BPJS_DB_PORT")), user = Sys.getenv("BPJS_DB_USER"),
  password = if (nzchar(Sys.getenv("BPJS_DB_PASSWORD"))) Sys.getenv("BPJS_DB_PASSWORD") else NULL)
## (no on.exit: at the top level of a script it fires after this very line and closes the connection; disconnect at the end)
## one read-only snapshot for every query below, so the counts and the rows come from the same state of the data
dbExecute(con, "BEGIN TRANSACTION ISOLATION LEVEL REPEATABLE READ READ ONLY")

## ---- the engine's case filter: a liver code in any of the four diagnosis fields or the secondary string ----
LIV3 <- "'^(B1[5-9]|K7[0-7])'"
LIV_DX_BOOL <- paste0("(upper(\"FKL15A\") ~ ", LIV3, " OR upper(\"FKL16\") ~ ", LIV3,
  " OR upper(\"FKL17A\") ~ ", LIV3, " OR upper(\"FKL18\") ~ ", LIV3,
  " OR upper(\"SDX\") ~ '(^|[^A-Z])(B1[5-9]|K7[0-7])')")

## ---- every referral claim of those patients: diagnosis fields, weight, case-mix group and both amounts ----
sql <- sprintf("
  WITH livpid AS (
    SELECT DISTINCT (\"PSTV01\"::bigint)::text AS pid
    FROM reguler.fkrtl WHERE year BETWEEN 2015 AND 2024 AND %s)
  SELECT (f.\"PSTV01\"::bigint)::text AS pid, f.year::int AS year, f.\"FKL10\"::int AS \"FKL10\",
         f.\"FKL15A\", f.\"FKL16\", f.\"FKL17A\", f.\"FKL18\", f.\"SDX\",
         f.\"PSTV15\"::numeric AS \"PSTV15\", f.\"FKL19A\",
         f.\"FKL47\"::numeric AS \"FKL47\", f.\"FKL48\"::numeric AS \"FKL48\"
  FROM reguler.fkrtl f JOIN livpid p ON (f.\"PSTV01\"::bigint)::text = p.pid
  WHERE f.year BETWEEN 2015 AND 2024
  ORDER BY pid, year, f.\"FKL03\"", LIV_DX_BOOL)
dx <- dbGetQuery(con, sql)
n_pts <- length(unique(dx$pid))
cat("claims:", nrow(dx), " patients:", n_pts, "\n")
## the engine found 24,218 referral-level liver patients (A$cohort_flow$liver_dx_pts); a different number here means
## the database is not the release the published edition used, so stop rather than write a file that disagrees
if (n_pts != 24218L)
  stop("Expected 24,218 referral-level liver patients (the engine's cohort flow), got ", n_pts, ".")
if (nrow(dx) != 634996L)
  stop("Expected 634,996 referral claims of those patients (the edition 4 extract), got ", nrow(dx), ".")
## row count and the case-rule counts straight from the source, in the same snapshot
chk <- dbGetQuery(con, sprintf("
  WITH livpid AS (
    SELECT DISTINCT (\"PSTV01\"::bigint)::text AS pid
    FROM reguler.fkrtl WHERE year BETWEEN 2015 AND 2024 AND %s)
  SELECT count(*)::int AS n,
         (count(*) FILTER (WHERE %s))::int AS n_rule,
         (count(*) FILTER (WHERE %s AND f.\"FKL47\" > 0))::int AS n_rule_fkl47,
         (count(*) FILTER (WHERE %s AND f.\"FKL48\" > 0))::int AS n_rule_fkl48
  FROM reguler.fkrtl f JOIN livpid p ON (f.\"PSTV01\"::bigint)::text = p.pid
  WHERE f.year BETWEEN 2015 AND 2024", LIV_DX_BOOL, LIV_DX_BOOL, LIV_DX_BOOL, LIV_DX_BOOL))
if (nrow(dx) != chk$n) stop("Row count mismatch: ", nrow(dx), " read, ", chk$n, " in the source.")
## the engine's referral-level visits (sum of eng_util_year, every one of them with FKL47 > 0)
if (chk$n_rule != 80878L || chk$n_rule_fkl47 != 80878L)
  stop("Expected 80,878 claims passing the case rule, all with FKL47 > 0; got ", chk$n_rule, " and ", chk$n_rule_fkl47, ".")
cat("rule claims:", chk$n_rule, " with FKL47 > 0:", chk$n_rule_fkl47, " with FKL48 > 0:", chk$n_rule_fkl48, "\n")

## ---- participant-record province of the analytic cohort (latest sample edition) ----
mem <- list()
for (ch in split(pt_pids, ceiling(seq_along(pt_pids) / 2000))) {
  mem[[length(mem) + 1]] <- dbGetQuery(con, paste0(
    "SELECT DISTINCT ON (pid) pid, prov_member FROM (",
    "SELECT (\"PSTV01\"::bigint)::text AS pid, \"PSTV09\"::int AS prov_member, member_year FROM reguler.member ",
    "WHERE (\"PSTV01\"::bigint)::text IN (", paste(dbQuoteLiteral(con, ch), collapse = ","), ")) m ",
    "ORDER BY pid, member_year DESC"))
}
mem <- do.call(rbind, mem)
cat("participant record found for", nrow(mem), "of", length(pt_pids), "patients\n")
if (nrow(mem) < 0.99 * length(pt_pids)) stop("The participant record was found for only ", nrow(mem), " of ", length(pt_pids), " patients.")
dbExecute(con, "COMMIT")

write_csv(dx, file.path(RAW, "livrtl_dx.csv.gz"))
write_csv(mem, file.path(RAW, "member_province.csv.gz"))
write_csv(data.frame(ran_at = format(Sys.time(), "%Y-%m-%d %H:%M"), claims = as.integer(nrow(dx)),
                     patients = as.integer(n_pts), rule_claims = chk$n_rule, rule_claims_fkl47_pos = chk$n_rule_fkl47,
                     rule_claims_fkl48_pos = chk$n_rule_fkl48, member_rows = as.integer(nrow(mem))),
          file.path(RAW, "extract_log.csv"))
cat("written:", file.path("data", "raw", "livrtl_dx.csv.gz"), "and member_province.csv.gz\n")
dbDisconnect(con)
