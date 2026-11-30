## ==========================================================================
## NCD-T-04 Liver Hepatitis JKN Claims - STAGE-4 ANCHOR GATE
## --------------------------------------------------------------------------
## Reproduces published aggregates of the BPJS Kesehatan sample from the
## database BEFORE any substantive estimate is produced. Fails closed.
##
## Published source (the only one used):
##   BPJS Kesehatan. Buku Data Sampel BPJS Kesehatan Tahun 2015-2020,
##   Edisi Tahun 2021. Tables 4 (p.25), 5 (p.26), 6 (p.27), 10 (p.30),
##   11 (p.30-31), 12 (p.31).
##
## FRAME. The published edition counts 2,200,960 participants. In
## `reguler.member` the column `member_year` labels the sample edition, and the
## partition '2019-2020' holds exactly 2,200,960 participants. That partition is
## the published participant frame. Value codes come from `public.bpjs_values`,
## the official value dictionary, never from matching magnitudes to a published
## number.
##
## ESTIMATOR. The comparison quantity is the WEIGHTED percentage, PSTV15 on the
## participant record and on the visit record. This follows the source document,
## which states on p.25 that the table reports "jumlah dan persentase tertimbang
## terhadap populasi menggunakan variabel bobot untuk analisis". The published
## "Jumlah" column is the weighted share rescaled to the sample size, not a
## record count: the weights sum to 254,058,753 while the column sums to
## 2,200,960. The first specification of this gate compared unweighted record
## counts and failed 33 of 36 in-gate anchors; the fault was the specification,
## not the data, and the tolerance was not touched. Both variants are recorded
## in outputs/anchor_variants.csv with the value each produced.
##
## In-gate anchors  : 36 rows (member frame, sex, marital status, family
##                    relationship, segment, ward class, registered facility
##                    ownership and type).
## Held out         : 30 rows (FKRTL visit total, facility ownership, facility
##                    type, segment, ward class, top-ten entry diagnosis),
##                    marked hold_out=1 in data/published_values.csv BEFORE the
##                    first run and reported whatever the gap.
##
## TOLERANCE, fixed a priori and never widened:
##   percentage anchors: |reproduced_pct - published_pct| <= 0.05 percentage points
##   count anchors     : |reproduced_n - published_n|     <= max(1, 0.005 * published_n)
##
## GUARD PROBE. ARC_ANCHOR_PROBE=1 injects a corruption into the reproduction,
## writes outputs/anchor_attempt_probe.csv stamped FAIL_EXPECTED, and aborts
## before any substantive output is written.
## ==========================================================================

suppressPackageStartupMessages({
  library(DBI); library(RPostgres); library(dplyr); library(readr)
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
OUT  <- file.path(PROJ, "analysis", "outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

PROBE   <- identical(Sys.getenv("ARC_ANCHOR_PROBE"), "1")
TOL_PP  <- 0.05
TOL_REL <- 0.005
TOL_MIN <- 1

con <- dbConnect(RPostgres::Postgres(),
  dbname   = Sys.getenv("BPJS_DB_NAME"),
  host     = Sys.getenv("BPJS_DB_HOST"),
  port     = as.integer(Sys.getenv("BPJS_DB_PORT")),
  user     = Sys.getenv("BPJS_DB_USER"),
  password = if (nzchar(Sys.getenv("BPJS_DB_PASSWORD"))) Sys.getenv("BPJS_DB_PASSWORD") else NULL)
q  <- function(sql) dbGetQuery(con, sql)
ex <- function(sql) dbExecute(con, sql)

pv <- read_csv(file.path(PROJ, "data", "published_values.csv"),
               show_col_types = FALSE, col_types = cols(value_code = col_character()))

## --------------------------------------------------------------------------
## Universe 1: the published participant frame
## --------------------------------------------------------------------------
MF <- "reguler.member WHERE member_year = '2019-2020'"
frame <- q(sprintf("SELECT count(*) n, count(DISTINCT (\"PSTV01\"::bigint)::text) pids, sum(\"PSTV15\") sw FROM %s", MF))
N_FRAME <- as.numeric(frame$pids)
cat(sprintf("member frame: rows=%s pids=%s sum(PSTV15)=%.0f\n", frame$n, frame$pids, frame$sw))

mem_tab <- function(var)
  q(sprintf("SELECT (\"%s\")::int code, count(*) unw, sum(\"PSTV15\") w,
                    100.0*sum(\"PSTV15\")/sum(sum(\"PSTV15\")) OVER () pct
             FROM %s AND \"%s\" IS NOT NULL GROUP BY 1", var, MF, var))
MEM <- lapply(setNames(nm = c("PSTV04","PSTV05","PSTV06","PSTV07","PSTV08","PSTV11","PSTV12")), mem_tab)

## --------------------------------------------------------------------------
## Universe 2: the published FKRTL visit file (held out)
## Visits dated 2019 or 2020 belonging to participants of the published frame.
## --------------------------------------------------------------------------
ex("DROP TABLE IF EXISTS frame_pids")
ex("CREATE TEMP TABLE frame_pids AS
    SELECT DISTINCT (\"PSTV01\"::bigint)::text pid FROM reguler.member WHERE member_year = '2019-2020'")
ex("CREATE INDEX ON frame_pids (pid)"); ex("ANALYZE frame_pids")

ex("DROP TABLE IF EXISTS fk1920")
ex("CREATE TEMP TABLE fk1920 AS
    SELECT DISTINCT ON (f.\"FKL02\") f.\"FKL02\" vid, f.\"PSTV15\" w,
           (f.\"FKL07\")::int own, (f.\"FKL08\")::int ftype, (f.\"FKL12\")::int seg,
           (f.\"FKL13\")::int kelas, upper(left(trim(f.\"FKL15A\"),3)) dx_entry
    FROM reguler.fkrtl f
    JOIN frame_pids p ON p.pid = (f.\"PSTV01\"::bigint)::text
    WHERE f.\"FKL03\" >= DATE '2019-01-01' AND f.\"FKL03\" <= DATE '2020-12-31'
    ORDER BY f.\"FKL02\"")
ex("ANALYZE fk1920")

N_FK <- as.numeric(q("SELECT count(*) n FROM fk1920")$n)
fk_tab <- function(col)
  q(sprintf("SELECT %s code, count(*) unw, sum(w) w, 100.0*sum(w)/sum(sum(w)) OVER () pct
             FROM fk1920 WHERE %s IS NOT NULL GROUP BY 1", col, col))
FK <- list(FKL07 = fk_tab("own"), FKL08 = fk_tab("ftype"),
           FKL12 = fk_tab("seg"), FKL13 = fk_tab("kelas"),
           FKL15A = q("SELECT dx_entry code, count(*) unw, sum(w) w,
                              100.0*sum(w)/sum(sum(w)) OVER () pct
                       FROM fk1920 WHERE dx_entry IS NOT NULL GROUP BY 1"))

## --------------------------------------------------------------------------
## Resolve every anchor
## --------------------------------------------------------------------------
pick <- function(tb, code, col) {
  if (is.null(tb)) return(NA_real_)
  v <- tb[[col]][as.character(tb$code) == as.character(code)]
  if (length(v) == 0) 0 else as.numeric(v)
}
resolve <- function(block, var, code) {
  if (block == "member_total") return(c(N_FRAME, 100))
  if (block == "fkrtl_total")  return(c(N_FK, 100))
  tb <- if (grepl("^member_", block)) MEM[[var]] else FK[[var]]
  c(pick(tb, code, "unw"), pick(tb, code, "pct"))
}

res <- pv |>
  rowwise() |>
  mutate(reproduced_unw = resolve(block, var, value_code)[1],
         reproduced_pct = round(resolve(block, var, value_code)[2], 2)) |>
  ungroup()

if (PROBE) res <- res |> mutate(reproduced_pct = round(reproduced_pct * 1.05, 2),
                                reproduced_unw = round(reproduced_unw * 1.05))

res <- res |>
  mutate(
    denom_n        = ifelse(grepl("^member", block), N_FRAME, N_FK),
    reproduced_n   = round(reproduced_pct / 100 * denom_n),
    is_total       = block %in% c("member_total", "fkrtl_total"),
    tol            = ifelse(is_total, pmax(TOL_MIN, TOL_REL * published_n), TOL_PP),
    gap            = ifelse(is_total, abs(reproduced_unw - published_n),
                            abs(reproduced_pct - published_pct)),
    pct_gap        = round(reproduced_pct - published_pct, 2),
    n_gap          = reproduced_n - published_n,
    pass           = gap <= tol,
    gate           = ifelse(hold_out == 1, "held_out", "in_gate"))

in_gate  <- filter(res, gate == "in_gate")
held_out <- filter(res, gate == "held_out")

fmt <- function(d) d |> transmute(anchor_id, block, table_no, page, characteristic, level_label,
                                  var, value_code, published_n, reproduced_n, n_gap,
                                  published_pct, reproduced_pct, pct_gap, tol, gate,
                                  status = ifelse(pass, "PASS", "FAIL"))

if (PROBE) {
  write_csv(fmt(res) |> mutate(probe = "FAIL_EXPECTED"), file.path(OUT, "anchor_attempt_probe.csv"))
  cat(sprintf("\nARC_ANCHOR_PROBE=1: corruption injected. in-gate failures = %d of %d\n",
              sum(!in_gate$pass), nrow(in_gate)))
  if (sum(!in_gate$pass) == 0) stop("PROBE DID NOT REJECT. The gate is not guarding anything.")
  cat("Probe rejected as required. Aborting before any substantive output.\n")
  dbDisconnect(con); quit(save = "no", status = 0)
}

write_csv(fmt(res), file.path(OUT, "anchor_results.csv"))

## --------------------------------------------------------------------------
## Every specification actually tested, with the value it produced.
## --------------------------------------------------------------------------
unw_pct <- function(tb) if (is.null(tb)) NA else round(100 * tb$unw / sum(tb$unw), 2)
worst_unw <- pv |> filter(hold_out == 0, !block %in% "member_total") |>
  rowwise() |>
  mutate(u = { tb <- MEM[[var]]
               v <- tb$unw[as.character(tb$code) == as.character(value_code)]
               if (length(v) == 0) 0 else round(100 * v / sum(tb$unw), 2) }) |>
  ungroup() |> mutate(g = abs(u - published_pct))

variants <- bind_rows(
  data.frame(anchor = "participant frame", variant = "member_year = '2019-2020'",
             value = N_FRAME, adopted = TRUE,
             reason = "equals the published participant total of the 2015-2020 edition exactly"),
  data.frame(anchor = "participant frame", variant = "all member rows, editions stacked",
             value = as.numeric(q("SELECT count(*) n FROM reguler.member")$n), adopted = FALSE,
             reason = "person-edition rows, not the published participant frame"),
  data.frame(anchor = "participant frame", variant = "distinct PSTV01 over all editions",
             value = as.numeric(q("SELECT count(DISTINCT (\"PSTV01\"::bigint)::text) n FROM reguler.member")$n),
             adopted = FALSE, reason = "the 2015-2024 frame, larger than the published edition"),
  data.frame(anchor = "member estimator", variant = "unweighted record share",
             value = round(max(worst_unw$g), 2), adopted = FALSE,
             reason = "largest gap in percentage points against the published table; rejected"),
  data.frame(anchor = "member estimator", variant = "PSTV15-weighted share",
             value = round(max(abs(in_gate$pct_gap[!in_gate$is_total])), 2), adopted = TRUE,
             reason = "largest gap in percentage points against the published table; adopted"),
  data.frame(anchor = "weight scale", variant = "sum(PSTV15) over the frame",
             value = as.numeric(frame$sw), adopted = TRUE,
             reason = "weights project to the national membership, so the published Jumlah column is a rescaled share and not a record count"),
  data.frame(anchor = "fkrtl visit file", variant = "distinct FKL02, 2019-2020, frame participants",
             value = N_FK, adopted = TRUE,
             reason = "the published FKRTL file is visits of frame participants in 2019 and 2020"),
  data.frame(anchor = "fkrtl visit file", variant = "distinct FKL02, 2019-2020, all participants",
             value = as.numeric(q("SELECT count(DISTINCT \"FKL02\") n FROM reguler.fkrtl
                                   WHERE \"FKL03\" BETWEEN DATE '2019-01-01' AND DATE '2020-12-31'")$n),
             adopted = FALSE, reason = "includes participants added by later editions"),
  data.frame(anchor = "fkrtl visit file", variant = "all rows, no FKL02 de-duplication",
             value = as.numeric(q("SELECT count(*) n FROM reguler.fkrtl
                                   WHERE \"FKL03\" BETWEEN DATE '2019-01-01' AND DATE '2020-12-31'")$n),
             adopted = FALSE, reason = "a visit may carry more than one row"))
write_csv(variants, file.path(OUT, "anchor_variants.csv"))

## --------------------------------------------------------------------------
## Province-code integrity: Papua and Papua Barat are transposed in one edition.
## Prov 91 (Papua Barat) is the small province and 94 (Papua) the large one in
## every sample edition except 2017-2018, where the two are reversed on both the
## participant record and the visit record. Written out whether or not it fires,
## because a silent zero is not a check.
## --------------------------------------------------------------------------
pap_mem <- q('SELECT member_year,
   round(sum("PSTV15") FILTER (WHERE ("PSTV09")::int=91)) w91,
   round(sum("PSTV15") FILTER (WHERE ("PSTV09")::int=94)) w94,
   count(*) FILTER (WHERE ("PSTV09")::int=91) n91,
   count(*) FILTER (WHERE ("PSTV09")::int=94) n94
 FROM reguler.member GROUP BY 1 ORDER BY 1')
pap_mem$share91 <- round(100 * pap_mem$n91 / (pap_mem$n91 + pap_mem$n94), 1)
pap_mem$transposed <- pap_mem$share91 > 50

pap_clm <- q('SELECT ("year")::int yr,
   count(*) FILTER (WHERE ("PSTV09")::int=91) c91,
   count(*) FILTER (WHERE ("PSTV09")::int=94) c94
 FROM reguler.fkrtl WHERE ("PSTV09")::int IN (91,94) GROUP BY 1 ORDER BY 1')
pap_clm$share91 <- round(100 * pap_clm$c91 / (pap_clm$c91 + pap_clm$c94), 1)
pap_clm$transposed <- pap_clm$share91 > 50

write_csv(pap_mem, file.path(OUT, "province_code_integrity_member.csv"))
write_csv(pap_clm, file.path(OUT, "province_code_integrity_claims.csv"))
cat(sprintf("\nprovince-code integrity: participant editions transposed = %s; visit years transposed = %s\n",
            paste(pap_mem$member_year[pap_mem$transposed], collapse=", "),
            paste(pap_clm$yr[pap_clm$transposed], collapse=", ")))

cat("\n== IN-GATE ==\n");  print(as.data.frame(fmt(in_gate))[, c(1,2,6,9,10,12,13,14,17)])
cat("\n== HELD OUT (named before the run) ==\n"); print(as.data.frame(fmt(held_out))[, c(1,2,6,9,10,12,13,14,17)])
cat(sprintf("\nin-gate: %d of %d pass. held out: %d of %d within the same tolerance.\n",
            sum(in_gate$pass), nrow(in_gate), sum(held_out$pass), nrow(held_out)))
cat(sprintf("largest in-gate gap: %.2f pp (%s, %s)\n", max(in_gate$gap[!in_gate$is_total]),
            in_gate$anchor_id[which.max(replace(in_gate$gap, in_gate$is_total, -1))],
            in_gate$level_label[which.max(replace(in_gate$gap, in_gate$is_total, -1))]))
cat(sprintf("largest held-out gap: %.2f pp (%s, %s)\n", max(held_out$gap[!held_out$is_total]),
            held_out$anchor_id[which.max(replace(held_out$gap, held_out$is_total, -1))],
            held_out$level_label[which.max(replace(held_out$gap, held_out$is_total, -1))]))

dbDisconnect(con)
if (!all(in_gate$pass))
  stop(sprintf("ANCHOR GATE FAILED: %d in-gate anchors outside tolerance. No estimate may be produced.",
               sum(!in_gate$pass)))
cat("ANCHOR GATE PASSED.\n")
