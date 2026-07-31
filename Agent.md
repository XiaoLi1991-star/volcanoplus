# volcanoplus Agent guide

`volcanoplus` is a ggplot2 package for differential-expression volcano plots.
Its stable interface separates data mapping from ten visual templates.

## Recommended workflow

1. Call `vp_validate()` with the input data and semantic column names.
2. Inspect `vp_templates()` and `vp_palettes()` when selecting a template.
3. Use `vp_template_contract()` to check the template purpose, encodings, and
   unsuitable-data warning.
4. Draw with `vp_plot()` and inspect the effective choices with
   `vp_resolved_spec()`.
5. Export with `vp_save()`; the default paper-panel size is 4.6 x 3.8 inches at
   320 dpi.

Explicit labels are selected with `label_genes`. The default
`label_genes = NULL, top_n = 5` selects the five most significant genes per
direction. Use `top_n = 0` for no automatic labels or
`label_genes = character(0)` to suppress labels explicitly.

The default `symmetric_limits = TRUE` uses matching negative and positive
x-axis limits. Set `symmetric_limits = FALSE` to use the natural data range.
`fc_cap = NULL` leaves fold changes unchanged; a positive `fc_cap` maps
displayed values beyond the bound to the signed bound without changing
threshold classes or label ranking.

## Required data roles

- `log2fc`: finite numeric log2 fold changes.
- `pvalue`: numeric raw or adjusted p-values in `[0, 1]`.
- `label`: feature or gene identifiers.

Rows with non-finite fold changes or invalid p-values are excluded. Zero
p-values are transformed with a recorded finite floor.

## Template selection

- `nc_direct`: coloured direct labels and significance-sized bubbles.
- `classic_straight`: restrained fixed points and straight leaders.
- `npg_halo`: coloured halo text over dense clouds.
- `nejm_curve`: muted journal colours and curved leaders.
- `jama_box`: tinted callout boxes for a short priority list.
- `okabe_safe`: colour plus shape for redundant direction encoding.
- `top_flag`: raised local flag labels for a short list.
- `numbered_key`: numbered points and a caption key for longer lists.
- `threshold_quartet`: four classes describing which thresholds pass.
- `priority_star`: star marks for a short selected priority set.

All gene labels use plain upright type. Titles, subtitles, and captions are
optional and default to `NULL`.

## Machine-readable surfaces

- `vp_capabilities()`: package, template, palette, parameter, and export schema.
- `vp_input_profiles()`: supported semantic input profile.
- `vp_template_contract()`: template-specific scientific and visual contract.
- `vp_validate()`: blocking errors and non-blocking warnings.
- `vp_resolved_spec()`: effective mappings, palette, thresholds, display
  limits, fold-change cap, labels, counts, seed, and export defaults for a
  rendered plot.
