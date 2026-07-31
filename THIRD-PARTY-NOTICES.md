# Third-party data notices

The MIT license in this repository covers the original `volcanoplus` package
code and documentation. External datasets remain subject to their source
terms.

## GSE52778 airway RNA-seq data

The documentation gallery is generated from the processed differential
expression table:

- NCBI GEO accession:
  [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)
- File: `GSE52778_Dex_vs_Untreated_gene_exp.diff.gz`
- Study: Himes BE, Jiang X, Wagner P, et al. *RNA-Seq Transcriptome Profiling
  Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates
  Cytokine Function in Airway Smooth Muscle Cells*. PLOS ONE 9(6): e99625
  (2014). [doi:10.1371/journal.pone.0099625](https://doi.org/10.1371/journal.pone.0099625)

The study is distributed under the
[Creative Commons Attribution 4.0 license](https://creativecommons.org/licenses/by/4.0/).
The original authors and source must be credited, and derivative reuse must
indicate that changes were made.

The gallery preparation script:

- retains rows reported with Cuffdiff status `OK`;
- removes undefined fold-change sentinels;
- retains genes with mean FPKM of at least 1;
- reverses the source fold-change sign so positive values mean
  dexamethasone-treated versus untreated;
- uses the submitted `q_value` as FDR.

The filtered source values are retained unchanged in the script's
`airway_dex` object. The rendered gallery uses a separate source-shaped
derivative named `airway_demo`. Every source row receives small deterministic
coordinate perturbations with threshold-class guards; ten label rows receive
documented display anchors; and 90 mirrored support rows are added to balance
the left wing. Original coordinates remain in `source_log2FC` and `source_FDR`,
and `demo_origin` identifies the added `synthetic_support` rows. These changes
are made only to demonstrate plot and label layouts and are not intended for
scientific interpretation.

The downloaded GEO file is not committed to this repository and is not
included in the R source package.
