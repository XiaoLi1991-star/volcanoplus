# volcanoplus

`volcanoplus` is a ggplot2-based R package for publication-ready volcano
plots. Its templates vary the point palette and the way selected genes are
labelled while keeping one consistent plotting interface.

![Default output of the volcanoplus templates](man/figures/volcanoplus-template-overview-default.png)

## Installation

Install the package from GitHub:

```r
# install.packages("remotes")
remotes::install_github("XiaoLi1991-star/volcanoplus")
```

## Input

`vp_plot()` accepts a data frame and the names of three columns:

| Role | Requirement |
|---|---|
| fold change | numeric log2 fold change |
| significance | numeric P value or adjusted P value between 0 and 1 |
| label | gene symbol, feature ID, or other display text |

Rows with non-finite fold changes or invalid P values are excluded from the
plot and reported by `vp_validate()`. Zero P values are retained and safely
transformed for the y axis. Use `vp_validate()` before plotting when you want
a structured report of mapping or data problems.

## Quick start

```r
library(volcanoplus)

check <- vp_validate(
  results,
  log2fc = "log2FoldChange",
  pvalue = "padj",
  label = "gene"
)
check

plot <- vp_plot(
  results,
  log2fc = "log2FoldChange",
  pvalue = "padj",
  label = "gene",
  pvalue_label = "adjusted P",
  template = "classic_straight"
)

plot
vp_save(plot, "volcano.png")
```

The default thresholds are `abs(log2FC) >= log2(1.5)` and `P <= 0.05`.
The default label selection is `label_genes = NULL, top_n = 5`, which labels
up to five genes in each direction. Titles, subtitles, and captions default to
`NULL`, making the result suitable for use as a figure panel. The x axis uses
matching negative and positive limits by default (`symmetric_limits = TRUE`),
so zero remains visually centred even when one direction contains more extreme
fold changes.

## Fold-change display range

Use `symmetric_limits = FALSE` when the x axis should follow the natural data
range. Use `fc_cap` to keep extreme fold changes from compressing the main
point cloud:

```r
vp_plot(
  results, "log2FoldChange", "padj", "gene",
  symmetric_limits = TRUE,
  fc_cap = 5
)
```

With `fc_cap = 5`, values above 5 are drawn at 5 and values below -5 are drawn
at -5. Their signs, original values, significance classes, and automatic-label
ranking are retained. `fc_cap` defaults to `NULL`, so no values are capped, and
must be at least as large as `fc_cutoff`.

## Gene labels

Label selection is controlled by `label_genes` and `top_n`:

```r
# Explicit selection; takes precedence over top_n
vp_plot(
  results, "log2FoldChange", "padj", "gene",
  label_genes = c("NRCAM", "DOCK5", "LINC02086")
)

# Automatic selection: five most significant genes per direction
vp_plot(
  results, "log2FoldChange", "padj", "gene",
  label_genes = NULL, top_n = 5
)

# No labels
vp_plot(
  results, "log2FoldChange", "padj", "gene",
  label_genes = NULL, top_n = 0
)
```

`label_genes = character(0)` also explicitly suppresses every label.
`label_size` controls label size, and `seed` makes repelled positions
reproducible. Labels use plain upright text in every template.

## Templates

| Template | Point treatment | Label treatment |
|---|---|---|
| `nc_direct` | berry and navy bubbles | coloured direct text |
| `classic_straight` | sky and coral points | straight leaders |
| `npg_halo` | bright NPG-inspired points | coloured text with a white halo |
| `nejm_curve` | muted clinical blue and brick | curved leaders |
| `jama_box` | low-chroma slate and burgundy | tinted callout boxes |
| `okabe_safe` | Okabe-Ito colours plus shapes | straight leaders |
| `top_flag` | violet and amber diamonds | raised flag labels |
| `numbered_key` | teal and rust over an open cloud | numbered callouts and a gene key |
| `threshold_quartet` | four evidence classes | square selected hits with direct text |
| `priority_star` | slate and gold direction colours | star-shaped selected genes |

Inspect stable template IDs and their metadata with:

```r
vp_templates()
vp_palettes()
vp_template_contract("numbered_key")
```

`vp_palettes()` reports palette IDs, visual roles, colour classes, relative
luminance, and platform-safety metadata.

## Customization

Every result is a regular `ggplot` object, so it remains composable:

```r
plot <- vp_plot(
  results, "log2FoldChange", "padj", "gene",
  template = "okabe_safe",
  point_size = 2.1,
  label_size = 3.8,
  base_size = 12.5,
  legend_position = "right"
)

plot +
  ggplot2::labs(title = "Treatment versus control") +
  ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
```

The palette, point alpha, thresholds, threshold lines, axis symmetry,
fold-change display cap, class counts, and text can also be overridden through
`vp_plot()`.

## Export

`vp_save()` supports PNG, PDF, SVG, and TIFF. Its default size is 4.6 × 3.8
inches at 320 dpi with a white background.

```r
vp_save(plot, "volcano.png")
vp_save(plot, "volcano.pdf", width = 5.2, height = 4.2)
vp_save(plot, "volcano.svg")
```

## Reproduce the gallery

The gallery uses the processed dexamethasone-versus-untreated
differential-expression table from the human airway smooth-muscle RNA-seq
experiment deposited as
[NCBI GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778).
The associated PLOS ONE study is distributed under the
[Creative Commons Attribution 4.0 license](https://creativecommons.org/licenses/by/4.0/):

Himes BE, Jiang X, Wagner P, et al. (2014), *RNA-Seq Transcriptome Profiling
Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates
Cytokine Function in Airway Smooth Muscle Cells*.
[doi:10.1371/journal.pone.0099625](https://doi.org/10.1371/journal.pone.0099625)

The preparation script downloads the public GEO table to an external cache and
keeps the filtered submitted values unchanged as `airway_dex`. The gallery
uses a separate source-shaped derivative named `airway_demo`: every source row
receives small deterministic coordinate perturbations, the ten default label
rows receive documented display anchors, and 90 mirrored support points make
the two volcano wings more balanced. Threshold guards preserve the original
FC/P evidence class of every source-derived row.

Original coordinates remain available as `source_log2FC` and `source_FDR`, and
`demo_origin` distinguishes source-derived rows from `synthetic_support` rows.
This display dataset is not intended for scientific interpretation. The exact
recipe and adjustment table are recorded in
[`data-raw/prepare_airway_demo.R`](data-raw/prepare_airway_demo.R). Attribution
is retained because modifying CC BY material does not remove its attribution
requirements.

```sh
Rscript demo/generate_gallery.R
```

Set `VOLCANOPLUS_DATA_CACHE` to reuse the downloaded file from a directory
outside the package source. Attribution and processing details are recorded in
[`THIRD-PARTY-NOTICES.md`](THIRD-PARTY-NOTICES.md).

## Machine-readable interface

`vp_capabilities()`, `vp_input_profiles()`, `vp_template_contract()`, and
`vp_validate()` expose data roles, parameter bounds, template semantics,
warnings, and recommended export settings for programmatic use.
`vp_resolved_spec()` returns the mappings, thresholds, display limits and cap,
colours, selected labels, capped-point and class counts, seed, and export
defaults attached to a plot.

## License

The original package code and documentation are released under the
[MIT License](LICENSE.md), © 2026 xiaoli. External datasets retain their
source terms; see
[`THIRD-PARTY-NOTICES.md`](THIRD-PARTY-NOTICES.md).

Bug reports and feature requests are welcome in the
[issue tracker](https://github.com/XiaoLi1991-star/volcanoplus/issues).
