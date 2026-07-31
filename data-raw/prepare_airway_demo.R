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
