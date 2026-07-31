test_that("vp_save writes supported publication formats", {
  plot <- vp_plot(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    template = "classic_straight",
    label_genes = test_labels
  )

  formats <- c("png", "pdf", "tiff")
  if (requireNamespace("svglite", quietly = TRUE)) {
    formats <- c(formats, "svg")
  }
  for (extension in formats) {
    output <- tempfile(fileext = paste0(".", extension))
    expect_warning(
      path <- vp_save(plot, output, width = 2.4, height = 2.4, dpi = 160),
      NA
    )
    expect_true(file.exists(path))
    expect_gt(file.info(path)$size, 500)
  }
})

test_that("vp_save validates its contract", {
  plot <- vp_plot(test_data, "log2FC", "pvalue", "gene")
  expect_error(vp_save(plot, tempfile(fileext = ".jpg")), "Supported file")
  expect_error(vp_save("not a plot", tempfile(fileext = ".png")), "ggplot")
})
