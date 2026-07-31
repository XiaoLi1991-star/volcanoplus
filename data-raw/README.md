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

The article is distributed under the
[Creative Commons Attribution 4.0 license](https://creativecommons.org/licenses/by/4.0/).

`prepare_airway_demo.R` downloads the public GEO file to a temporary cache
(or `VOLCANOPLUS_DATA_CACHE`). It retains `OK` Cuffdiff rows with mean FPKM
of at least 1, removes undefined fold-change sentinels, reverses the submitted
fold-change sign so positive values mean dexamethasone-treated versus
untreated, and uses the submitted `q_value` as FDR.

The script keeps these filtered source values unchanged in `airway_dex` and
creates a separate source-shaped derivative named `airway_demo` for the
gallery. The derivative applies small deterministic perturbations to every
source row while guarding both fold-change and FDR threshold membership. It
then applies documented display anchors to the ten default label rows and adds
90 mirrored, moderately significant support points to balance the left wing.

The exact label anchors are listed in `airway_demo_adjustments`. Original row,
gene, log2 fold-change, and FDR values remain available in the `source_*`
columns. `demo_origin` identifies `source_derived` and `synthetic_support` rows;
the latter have no P value or mean FPKM. These adjustments exist only to
demonstrate point and label layouts. Use `airway_dex`, not `airway_demo`, for
scientific interpretation.

Because `airway_demo` is derived from CC BY material, reuse still requires
attribution to the original authors and source and an indication that changes
were made.

The downloaded file is intentionally kept outside the package and Git. See
[`THIRD-PARTY-NOTICES.md`](../THIRD-PARTY-NOTICES.md) for attribution and
license scope.
