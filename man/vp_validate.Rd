\name{vp_validate}
\alias{vp_validate}
\title{Validate a Differential-Expression Table}
\usage{
vp_validate(
  data,
  log2fc,
  pvalue,
  label,
  template = "nc_direct",
  label_genes = NULL,
  top_n = 5,
  fc_cutoff = log2(1.5),
  p_cutoff = 0.05
)
}
\arguments{
\item{data}{A data frame.}
\item{log2fc, pvalue, label}{Column names supplied as strings.}
\item{template}{A stable template ID.}
\item{label_genes}{Optional requested labels.}
\item{top_n}{Automatic labels per direction.}
\item{fc_cutoff, p_cutoff}{Significance thresholds.}
}
\value{
A structured \code{volcanoplus_validation} object containing mappings,
blocking errors, warnings, suggested fixes, and resolved options.
}
\description{
Checks the input shape, column types, p-value range, thresholds, duplicate
labels, and requested labels before plotting.
}
