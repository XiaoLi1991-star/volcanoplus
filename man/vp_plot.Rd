\name{vp_plot}
\alias{vp_plot}
\title{Draw a Volcano Plot from a Focused Visual Template}
\usage{
vp_plot(
  data,
  log2fc,
  pvalue,
  label,
  template = "nc_direct",
  label_genes = NULL,
  top_n = 5,
  fc_cutoff = log2(1.5),
  p_cutoff = 0.05,
  pvalue_label = "P",
  palette = NULL,
  point_size = NULL,
  point_alpha = NULL,
  label_size = NULL,
  base_size = 11.5,
  legend_position = "top",
  show_counts = FALSE,
  show_thresholds = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL,
  seed = 2026,
  symmetric_limits = TRUE,
  fc_cap = NULL
)
}
\arguments{
\item{data}{A data frame containing fold changes, p-values, and labels.}
\item{log2fc, pvalue, label}{Column names supplied as strings.}
\item{template}{One of the stable IDs returned by \code{vp_templates()}.}
\item{label_genes}{Optional character vector of labels to display. When
supplied, it takes precedence over \code{top_n}. Use \code{character(0)} to
suppress all gene labels explicitly.}
\item{top_n}{Number of automatically selected labels per direction when
\code{label_genes = NULL}. Use \code{0} for no automatic labels.}
\item{fc_cutoff}{Absolute log2 fold-change threshold.}
\item{p_cutoff}{P-value threshold.}
\item{pvalue_label}{Text used inside the transformed y-axis label.}
\item{palette}{Optional named colours matching the selected template's
palette classes.}
\item{point_size, point_alpha, label_size}{Optional template-style overrides.}
\item{base_size}{Base typography size in points.}
\item{legend_position}{One of \code{"top"}, \code{"bottom"}, \code{"left"},
\code{"right"}, or \code{"none"}.}
\item{show_counts}{Include the selected template's class counts in legend
labels.}
\item{show_thresholds}{Draw fold-change and p-value threshold lines.}
\item{title, subtitle, caption}{Optional text; all default to \code{NULL}.}
\item{seed}{Reproducible label-layout seed.}
\item{symmetric_limits}{Use matching negative and positive x-axis limits
centred on zero.}
\item{fc_cap}{Optional finite maximum absolute displayed log2 fold change. It
must be positive and at least \code{fc_cutoff}. Values beyond the cap are drawn
at the corresponding signed cap while threshold classification continues to
use the original values.}
}
\value{
A \code{ggplot} object with resolved metadata available through
\code{vp_resolved_spec()}.
}
\description{
Draws a publication-panel volcano plot using one of the package's point and
label-geometry templates.
}
