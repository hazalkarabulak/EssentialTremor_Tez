#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

ROOT     <- "/home/hazal/ET_SMR_Final"
RAW_FILE <- file.path(ROOT, "data/raw/gwas_raw.txt")
QC_OUT   <- file.path(ROOT, "data/qc/gwas_qc.tsv.gz")
MA_OUT   <- file.path(ROOT, "data/smr/gwas_smr.ma")

for (d in c("data/qc", "data/smr")) dir.create(file.path(ROOT, d), showWarnings = FALSE, recursive = TRUE)

log_msg <- function(...) { message(format(Sys.time(), "[%H:%M:%S]"), " ", paste0(...)) }
log_step <- function(label, n) { message(sprintf("  %-35s -> %s SNP kaldi", label, format(n, big.mark = ","))) }

COLS <- c("rsID", "EA", "OA", "EST_FREQ", "OR", "SE", "P")
log_msg("Veri yukleniyor: ", RAW_FILE)

dt <- fread(RAW_FILE, sep = " ", header = TRUE, select = COLS, showProgress = FALSE, data.table = TRUE)
gc()

setnames(dt, old = c("rsID", "EA", "OA", "EST_FREQ", "SE", "P"), new = c("SNP", "A1", "A2", "freq", "se", "p"))
dt[, A1 := toupper(trimws(A1))]
dt[, A2 := toupper(trimws(A2))]
dt[, b := log(as.numeric(OR))]
dt[, OR := NULL]
dt[, N := 64614L]
gc()

log_msg("Filtreleme basliyor...")
dt <- dt[!is.na(b) & !is.na(se) & !is.na(p) & !is.na(freq)]
dt <- dt[nchar(A1) == 1L & nchar(A2) == 1L & A1 %in% c("A","C","G","T") & A2 %in% c("A","C","G","T")]
dt <- dt[!( (A1 == "A" & A2 == "T") | (A1 == "T" & A2 == "A") | (A1 == "C" & A2 == "G") | (A1 == "G" & A2 == "C") )]
dt <- dt[p > 0 & p <= 1 & se > 0 & is.finite(se) & is.finite(b) & freq > 0 & freq < 1]
setorder(dt, p)
dt <- dt[!duplicated(SNP)]

fwrite(dt, QC_OUT, sep = "\t", quote = FALSE, compress = "gzip")
fwrite(dt[, .(SNP, A1, A2, freq, b, se, p, N)], MA_OUT, sep = "\t", quote = FALSE)
log_msg("Final SNP sayısı: ", nrow(dt))
