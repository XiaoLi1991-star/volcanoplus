\name{vp_save}
\alias{vp_save}
\title{Save a volcanoplus Figure}
\usage{
vp_save(
  plot,
  filename,
  width = 4.6,
  height = 3.8,
  dpi = 320,
  bg = "white",
  ...
)
}
\arguments{
\item{plot}{A ggplot object.}
\item{filename}{Output path ending in PNG, PDF, SVG, TIFF, or TIF.}
\item{width, height}{Physical size in inches.}
\item{dpi}{Raster resolution.}
\item{bg}{Background colour.}
\item{...}{Additional arguments passed to \code{ggplot2::ggsave()}.}
}
\value{
The normalized output path, invisibly.
}
\description{
Saves a publication-panel figure with white background and stable physical
defaults.
}
