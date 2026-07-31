# Demo source data

The gallery uses the processed differential-expression table deposited under
NCBI GEO accession
[GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778):

`GSE52778_Dex_vs_Untreated_gene_exp.diff.gz`

The experiment compared four primary human airway smooth-muscle cell lines
treated with dexamethasone against untreated controls:

Himes BE, Jiang X, Wagner P, et al. *RNA-Seq Transcriptome Profiling
Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates
Cytokine Function in Airway Smooth Muscle Cells*. PLOS ONE 9(6): e99625
(2014). https://doi.org/10.1371/journal.pone.0099625

The article is distributed under the Creative Commons Attribution license.

`prepare_airway_demo.R` downloads the public GEO file to a temporary cache
(or `VOLCANOPLUS_DATA_CACHE`). It retains `OK` Cuffdiff rows with mean FPKM
of at least 1, removes undefined fold-change sentinels, reverses the submitted
fold-change sign so positive values mean dexamethasone-treated versus
untreated, and uses the submitted `q_value` as FDR.

The script keeps these filtered source values unchanged in `airway_dex` and
creates a separate `airway_demo` object for the gallery. In `airway_demo`, the
display log2 fold changes of the ten default labelled genes are spread across
the two volcano wings, and the ten submitted zero FDR values are replaced by a
documented ordered ladder of small positive display values. The exact genes and
values are listed in `airway_demo_adjustments` inside the preparation script.
The original values remain available as `source_log2FC` and `source_FDR`.

These adjustments exist only to demonstrate point and label layouts. Use
`airway_dex`, not `airway_demo`, for scientific interpretation.

The downloaded file is intentionally kept outside the package and Git. See
[`THIRD-PARTY-NOTICES.md`](../THIRD-PARTY-NOTICES.md) for attribution and
license scope.
