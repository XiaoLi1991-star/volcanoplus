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
# deterministic source-shaped derivative in `airway_demo`: source rows receive
# small display-only coordinate perturbations, selected label rows receive
# documented anchors, and a small set of mirrored support points balances the
# two volcano wings. This object is only for visual demonstration.
airway_demo <- airway_dex
airway_demo$source_row <- seq_len(nrow(airway_demo))
airway_demo$source_gene <- airway_demo$gene
airway_demo$source_log2FC <- airway_demo$log2FC
airway_demo$source_FDR <- airway_demo$FDR
airway_demo$demo_origin <- "source_derived"

demo_fc_cutoff <- log2(1.5)
demo_p_cutoff <- 0.05
demo_row <- seq_len(nrow(airway_demo))
source_pass_fc <- abs(airway_demo$source_log2FC) >= demo_fc_cutoff
source_pass_p <- airway_demo$source_FDR <= demo_p_cutoff

# Small deterministic perturbations remove one-to-one coordinate reuse while
# preserving the first version's empirical cloud shape. Threshold guards below
# keep every source-derived row in its original FC/P evidence class.
demo_x_delta <- 0.045 * sin(demo_row * sqrt(2)) +
  0.025 * cos(demo_row * sqrt(5))
airway_demo$log2FC <- airway_demo$source_log2FC + demo_x_delta
airway_demo$log2FC[
  airway_demo$source_log2FC > 0 & airway_demo$log2FC <= 0
] <- 0.01
airway_demo$log2FC[
  airway_demo$source_log2FC < 0 & airway_demo$log2FC >= 0
] <- -0.01
airway_demo$log2FC[source_pass_fc & airway_demo$source_log2FC > 0] <- pmax(
  airway_demo$log2FC[source_pass_fc & airway_demo$source_log2FC > 0],
  demo_fc_cutoff + 0.01
)
airway_demo$log2FC[source_pass_fc & airway_demo$source_log2FC < 0] <- pmin(
  airway_demo$log2FC[source_pass_fc & airway_demo$source_log2FC < 0],
  -demo_fc_cutoff - 0.01
)
airway_demo$log2FC[!source_pass_fc & airway_demo$source_log2FC >= 0] <- pmin(
  airway_demo$log2FC[!source_pass_fc & airway_demo$source_log2FC >= 0],
  demo_fc_cutoff - 0.01
)
airway_demo$log2FC[!source_pass_fc & airway_demo$source_log2FC < 0] <- pmax(
  airway_demo$log2FC[!source_pass_fc & airway_demo$source_log2FC < 0],
  -demo_fc_cutoff + 0.01
)

positive_fdr <- airway_demo$source_FDR[airway_demo$source_FDR > 0]
demo_zero_floor <- min(positive_fdr) / 10
demo_score <- -log10(pmax(airway_demo$source_FDR, demo_zero_floor))
demo_score <- pmax(0, demo_score + 0.055 * sin(demo_row * sqrt(3)))
airway_demo$FDR <- 10^(-demo_score)
airway_demo$FDR[source_pass_p] <- pmin(
  airway_demo$FDR[source_pass_p],
  demo_p_cutoff * 0.98
)
airway_demo$FDR[!source_pass_p] <- pmax(
  airway_demo$FDR[!source_pass_p],
  demo_p_cutoff * 1.02
)

airway_demo_adjustments <- data.frame(
  gene = c(
    "KCTD12", "SOX4", "NOV", "LRRC17", "TBX18",
    "GPX3", "SAMHD1", "FKBP5", "KLF15", "SPARCL1",
    "C7", "SERPINA3", "MAOA", "DUSP1", "CCDC69"
  ),
  display_log2FC = c(
    -6, -4.7, -3.4, -2.1, -0.8,
    0.8, 2.1, 3.4, 4.7, 6,
    rep(NA_real_, 5)
  ),
  display_FDR = c(
    1.3e-11, 4.8e-9, 2.2e-6, 3.6e-6, 4e-6,
    1.3e-13, 2e-14, 3e-15, 6e-16, 1e-16,
    1.7e-13, 1.9e-13, 2.1e-13, 2.3e-13, 2.4e-13
  ),
  stringsAsFactors = FALSE
)

adjustment_rows <- match(airway_demo_adjustments$gene, airway_demo$gene)
stopifnot(!anyNA(adjustment_rows))
adjust_log2fc <- !is.na(airway_demo_adjustments$display_log2FC)
airway_demo$log2FC[adjustment_rows[adjust_log2fc]] <-
  airway_demo_adjustments$display_log2FC[adjust_log2fc]
airway_demo$FDR[adjustment_rows] <- airway_demo_adjustments$display_FDR

# Mirror a deterministic spread of moderately significant source-derived Up
# rows to add a natural-looking left wing. These rows are explicitly marked and
# kept below the automatic-label significance ranks.
airway_demo_support_n <- 90L
support_candidates <- which(
  airway_demo$source_log2FC >= demo_fc_cutoff &
    airway_demo$source_FDR >= 1e-5 &
    airway_demo$source_FDR <= 0.03 &
    airway_demo$source_log2FC <= 6.5
)
support_candidates <- support_candidates[
  order(
    airway_demo$source_log2FC[support_candidates],
    airway_demo$source_FDR[support_candidates]
  )
]
support_positions <- unique(round(seq(
  1,
  length(support_candidates),
  length.out = airway_demo_support_n
)))
support_rows <- support_candidates[support_positions]
stopifnot(length(support_rows) == airway_demo_support_n)

airway_demo_support <- airway_demo[support_rows, , drop = FALSE]
support_id <- seq_len(nrow(airway_demo_support))
airway_demo_support$gene <- paste0(
  "DEMO_SUPPORT_",
  sprintf("%03d", support_id)
)
airway_demo_support$log2FC <- -abs(airway_demo$log2FC[support_rows]) +
  0.035 * sin(support_id * sqrt(7))
support_score <- -log10(airway_demo$FDR[support_rows]) +
  0.045 * cos(support_id * sqrt(11))
airway_demo_support$FDR <- 10^(-support_score)
airway_demo_support$P.Value <- NA_real_
airway_demo_support$mean_FPKM <- NA_real_
airway_demo_support$demo_origin <- "synthetic_support"
airway_demo <- rbind(airway_demo, airway_demo_support)
rownames(airway_demo) <- NULL

source_demo <- airway_demo$demo_origin == "source_derived"
support_demo <- airway_demo$demo_origin == "synthetic_support"
stopifnot(
  nrow(airway_demo) == nrow(airway_dex) + airway_demo_support_n,
  !anyDuplicated(airway_demo$gene),
  all(is.finite(airway_demo$log2FC)),
  all(airway_demo$FDR > 0 & airway_demo$FDR <= 1),
  all(
    airway_demo$log2FC[source_demo] !=
      airway_demo$source_log2FC[source_demo]
  ),
  all(
    airway_demo$FDR[source_demo] != airway_demo$source_FDR[source_demo]
  ),
  identical(
    abs(airway_demo$source_log2FC[source_demo]) >= demo_fc_cutoff,
    abs(airway_demo$log2FC[source_demo]) >= demo_fc_cutoff
  ),
  identical(
    airway_demo$source_FDR[source_demo] <= demo_p_cutoff,
    airway_demo$FDR[source_demo] <= demo_p_cutoff
  ),
  all(
    airway_demo$log2FC[support_demo] <= -demo_fc_cutoff &
      airway_demo$FDR[support_demo] <= demo_p_cutoff
  )
)
