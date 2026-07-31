# Demo source data

The demo uses the author-provided Source Data workbook for:

Zhao C, Hu X, Guan X, et al. *Molecular landscape, subtypes, and
therapeutic vulnerabilities of central nervous system solitary fibrous
tumors*. Nature Communications 16, 7870 (2025).
https://doi.org/10.1038/s41467-025-63039-4

`Fig. 2A` contains 31,537 gene-level rows with `logFC`, `P.Value`, and
`adj.P.Val` from the comparison of CNS and peripheral solitary fibrous
tumors. `prepare_sft_demo.R` downloads the public workbook to a temporary
cache (or `VOLCANOPLUS_DATA_CACHE`) and reads that worksheet without
fabricating or jittering any values.

The downloaded XLSX is intentionally kept outside the package and Git.
Consult the article and its source-data terms before redistributing the
workbook.
