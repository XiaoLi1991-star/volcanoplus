source_url <- paste0(
  "https://static-content.springer.com/esm/",
  "art%3A10.1038%2Fs41467-025-63039-4/MediaObjects/",
  "41467_2025_63039_MOESM6_ESM.xlsx"
)
cache_root <- Sys.getenv(
  "VOLCANOPLUS_DATA_CACHE",
  unset = file.path(tempdir(), "volcanoplus-source-data")
)
if (!dir.exists(cache_root)) {
  dir.create(cache_root, recursive = TRUE)
}
source_file <- file.path(cache_root, "41467_2025_63039_MOESM6_ESM.xlsx")

if (!file.exists(source_file)) {
  utils::download.file(source_url, source_file, mode = "wb", quiet = FALSE)
}

sft_fig2a <- readxl::read_excel(source_file, sheet = "Fig. 2A")
sft_fig2a$gene <- sub("^[^-]+-", "", sft_fig2a$geneID)

stopifnot(
  nrow(sft_fig2a) == 31537L,
  all(c("gene", "logFC", "P.Value", "adj.P.Val") %in% names(sft_fig2a))
)
