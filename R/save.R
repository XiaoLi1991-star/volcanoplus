#' Save a volcanoplus figure
#'
#' @param plot A ggplot object.
#' @param filename Output path ending in PNG, PDF, SVG, TIFF, or TIF.
#' @param width,height Physical size in inches.
#' @param dpi Raster resolution.
#' @param bg Background colour.
#' @param ... Additional arguments passed to [ggplot2::ggsave()].
#'
#' @return The normalized output path, invisibly.
#' @export
vp_save <- function(plot,
                    filename,
                    width = 4.6,
                    height = 3.8,
                    dpi = 320,
                    bg = "white",
                    ...) {
  if (!inherits(plot, "ggplot")) {
    stop("`plot` must be a ggplot object.", call. = FALSE)
  }
  if (!is.character(filename) || length(filename) != 1L ||
      is.na(filename) || !nzchar(filename)) {
    stop("`filename` must be one non-empty path.", call. = FALSE)
  }
  extension <- tolower(tools::file_ext(filename))
  if (!extension %in% c("png", "pdf", "svg", "tiff", "tif")) {
    stop("Supported file extensions are PNG, PDF, SVG, TIFF, and TIF.", call. = FALSE)
  }
  .vp_scalar_number(width, "width", lower = 0, lower_open = TRUE)
  .vp_scalar_number(height, "height", lower = 0, lower_open = TRUE)
  .vp_scalar_number(dpi, "dpi", lower = 0, lower_open = TRUE)

  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  device <- NULL
  if (identical(extension, "png") && requireNamespace("ragg", quietly = TRUE)) {
    device <- ragg::agg_png
  }
  if (extension %in% c("tiff", "tif") && requireNamespace("ragg", quietly = TRUE)) {
    device <- ragg::agg_tiff
  }
  ggplot2::ggsave(
    filename = filename,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = bg,
    device = device,
    ...
  )
  invisible(normalizePath(filename, mustWork = FALSE))
}
