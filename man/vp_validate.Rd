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
  p_cutoff = 0.05,
  symmetric_limits = TRUE,
  fc_cap = NULL
)
}
\arguments{
\item{data}{A data frame.}
\item{log2fc, pvalue, label}{Column names supplied as strings.}
\item{template}{A stable template ID.}
\item{label_genes}{Optional requested labels.}
\item{top_n}{Automatic labels per direction.}
\item{fc_cutoff, p_cutoff}{Significance thresholds.}
\item{symmetric_limits}{Use matching negative and positive x-axis limits
centred on zero.}
\item{fc_cap}{Optional finite maximum absolute displayed log2 fold change. It
must be positive and at least \code{fc_cutoff}.}
}
\value{
A structured \code{volcanoplus_validation} object containing mappings,
blocking errors, warnings, suggested fixes, and resolved options.
}
\description{
Checks the input shape, column types, p-value range, thresholds, duplicate
labels, and requested labels before plotting.
}
