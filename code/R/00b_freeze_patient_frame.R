## ==========================================================================
## NCD-T-04 Liver Disease and Viral Hepatitis (JKN Services)
## 00b_freeze_patient_frame.R: NO database. Copies the patient table of the 5 September 2026 engine run into
## data/frozen/liver_jkn_aggregates/pt_frame.csv.gz, so that the cost figures can be recomputed on the verified
## amount (FKL48) from raw claim rows (R/00_extract.R) without running the engine again.
##   Rscript R/00b_freeze_patient_frame.R          (from inside the project folder)
##
## What it keeps: one row per analytic-cohort patient (27,191), the columns the cost tables read and the columns
## the old tables are checked against: pid, w (participant weight), age, grp and primary_rank (diagnostic group),
## seg_lab (membership segment), island (claim province's island), any_cirr, any_inp, dyear, total_cost and
## cirr_cost (the CLAIMED amount, FKL47, as the engine summed it: used only for the parity check).
## Source: A$pt of the engine bundle whose sha1 is abd96c7f3a7b2ff884bbe9a8a4e6c35dc8ae0e56 (data/PROVENANCE_LOCK.md);
## the script searches the analysis folder for the bundle with that sha1 and stops if none is there.
## ==========================================================================
suppressPackageStartupMessages({ library(readr) })
PROJ <- local({
  d <- normalizePath(getwd())
  while (!file.exists(file.path(d, "NCD-T-04.Rproj"))) {
    p <- dirname(d); if (p == d) stop("Run this script from inside the NCD-T-04 project folder.")
    d <- p
  }
  d
})
AN <- file.path(PROJ, "analysis")
want <- "abd96c7f3a7b2ff884bbe9a8a4e6c35dc8ae0e56"
cand <- list.files(AN, pattern = "^liver_hepatitis_jkn_aggregates.*\\.rds$", full.names = TRUE)
## sha1 through the system tool (digest is not needed)
sha1 <- vapply(cand, function(f) strsplit(system2("sha1sum", shQuote(f), stdout = TRUE), " ")[[1]][1], "")
f <- cand[sha1 == want]
if (!length(f)) stop("The engine bundle with sha1 ", want, " is not in analysis/ (found: ", paste(basename(cand), collapse = ", "), ").")
pt <- readRDS(f[1])$pt
keep <- c("pid", "w", "age", "grp", "primary_rank", "seg_lab", "island", "any_cirr", "any_inp", "dyear", "total_cost", "cirr_cost")
out <- as.data.frame(pt[, keep])
out$pid <- as.character(out$pid); out$grp <- as.character(out$grp)
dir.create(file.path(AN, "data", "frozen", "liver_jkn_aggregates"), showWarnings = FALSE, recursive = TRUE)
write_csv(out, file.path(AN, "data", "frozen", "liver_jkn_aggregates", "pt_frame.csv.gz"))
cat("pt_frame.csv.gz:", nrow(out), "patients from", basename(f[1]), "\n")
