set.seed(20260728)

test_n <- 240L
test_fc <- c(
  stats::rnorm(200, 0, 0.33),
  stats::rnorm(20, -1.05, 0.24),
  stats::rnorm(20, 1.05, 0.24)
)
test_p <- c(
  stats::runif(200, 0.03, 1),
  stats::runif(20, 0.0001, 0.018),
  stats::runif(20, 0.0001, 0.018)
)
test_data <- data.frame(
  gene = paste0("GENE", seq_len(test_n)),
  log2FC = test_fc,
  pvalue = test_p,
  stringsAsFactors = FALSE
)

test_labels <- c("GENE201", "GENE205", "GENE221", "GENE225")
