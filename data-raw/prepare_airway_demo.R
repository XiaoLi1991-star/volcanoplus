source_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/",
  "GSE52778/suppl/GSE52778_Dex_vs_Untreated_gene_exp.diff.gz"
)
cache_root <- Sys.getenv(
  "VOLCANOPLUS_DATA_CACHE",
  unset = file.path(tempdir(), "volcanoplus-source-data")
)
if (!dir.exists(cache_root)) {
  dir.create(cache_root, recursive = TRUE)
}
source_file <- file.path(
  cache_root,
  "GSE52778_Dex_vs_Untreated_gene_exp.diff.gz"
)

if (!file.exists(source_file)) {
  utils::download.file(source_url, source_file, mode = "wb", quiet = FALSE)
}

airway_source <- utils::read.delim(
  gzfile(source_file),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
required_columns <- c(
  "gene",
  "status",
  "value_1",
  "value_2",
  "log2(fold_change)",
  "p_value",
  "q_value"
)
stopifnot(all(required_columns %in% names(airway_source)))

source_log2fc <- airway_source[["log2(fold_change)"]]
mean_fpkm <- (airway_source$value_1 + airway_source$value_2) / 2
keep <- airway_source$status == "OK" &
  is.finite(source_log2fc) &
  abs(source_log2fc) < 100 &
  is.finite(airway_source$p_value) &
  is.finite(airway_source$q_value) &
  mean_fpkm >= 1

airway_dex <- data.frame(
  gene = airway_source$gene[keep],
  log2FC = -source_log2fc[keep],
  P.Value = airway_source$p_value[keep],
  FDR = airway_source$q_value[keep],
  mean_FPKM = mean_fpkm[keep],
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(airway_dex) > 10000L,
  !anyDuplicated(airway_dex$gene),
  all(is.finite(airway_dex$log2FC)),
  all(airway_dex$FDR >= 0 & airway_dex$FDR <= 1)
)

# Keep the filtered GEO values intact in `airway_dex`. The gallery uses a
# separate display-only copy so its automatically selected labels occupy a
# wider part of the volcano wings. Source values remain available beside every
# adjusted row and must be used for any scientific interpretation.
airway_demo <- airway_dex
airway_demo$source_log2FC <- airway_demo$log2FC
airway_demo$source_FDR <- airway_demo$FDR

airway_demo_adjustments <- data.frame(
  gene = c(
    "KCTD12", "SOX4", "NOV", "LRRC17", "TBX18",
    "GPX3", "SAMHD1", "FKBP5", "KLF15", "SPARCL1",
    "C7", "SERPINA3", "MAOA", "DUSP1", "CCDC69"
  ),
  display_log2FC = c(
    -6.8, -5.35, -3.9, -2.45, -1,
    1, 2.45, 3.9, 5.35, 6.8,
    rep(NA_real_, 5)
  ),
  display_FDR = c(
    rep(NA_real_, 5),
    1.5e-13, 5e-14, 1e-14, 1e-15, 1e-16,
    1.7e-13, 1.9e-13, 2.1e-13, 2.3e-13, 2.4e-13
  ),
  stringsAsFactors = FALSE
)

adjustment_rows <- match(airway_demo_adjustments$gene, airway_demo$gene)
stopifnot(!anyNA(adjustment_rows))
adjust_log2fc <- !is.na(airway_demo_adjustments$display_log2FC)
adjust_fdr <- !is.na(airway_demo_adjustments$display_FDR)
airway_demo$log2FC[adjustment_rows[adjust_log2fc]] <-
  airway_demo_adjustments$display_log2FC[adjust_log2fc]
airway_demo$FDR[adjustment_rows[adjust_fdr]] <-
  airway_demo_adjustments$display_FDR[adjust_fdr]

stopifnot(
  identical(airway_demo$source_log2FC, airway_dex$log2FC),
  identical(airway_demo$source_FDR, airway_dex$FDR),
  all(airway_demo$FDR > 0 & airway_demo$FDR <= 1),
  all(abs(airway_demo$log2FC[adjustment_rows[adjust_log2fc]]) >= log2(1.5))
)
