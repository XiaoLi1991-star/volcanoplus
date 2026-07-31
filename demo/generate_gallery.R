options(warn = 2)

source(file.path("data-raw", "prepare_airway_demo.R"))
for (r_file in sort(list.files("R", pattern = "\\.[Rr]$", full.names = TRUE))) {
  source(r_file)
}

catalog <- vp_templates()
template_names <- catalog$template

plot_for <- function(template_name,
                     top_n = 5,
                     label_genes = NULL,
                     title = NULL,
                     legend_position = "top") {
  vp_plot(
    data = airway_demo,
    log2fc = "log2FC",
    pvalue = "FDR",
    label = "gene",
    template = template_name,
    label_genes = label_genes,
    top_n = top_n,
    fc_cutoff = log2(1.5),
    p_cutoff = 0.05,
    pvalue_label = "FDR",
    legend_position = legend_position,
    title = title,
    seed = 2026
  )
}

output_root <- file.path("demo", "output")
recommended_root <- file.path(output_root, "recommended")
small_root <- file.path(output_root, "small")
readme_figure_root <- file.path("man", "figures")
dir.create(recommended_root, recursive = TRUE, showWarnings = FALSE)
dir.create(small_root, recursive = TRUE, showWarnings = FALSE)
dir.create(readme_figure_root, recursive = TRUE, showWarnings = FALSE)

recommended_plots <- lapply(template_names, plot_for)
names(recommended_plots) <- template_names

small_plots <- lapply(template_names, function(template_name) {
  if (identical(template_name, "jama_box")) {
    plot_for(
      template_name,
      top_n = 0,
      label_genes = c("KLF15", "FKBP5", "KCTD12", "SOX4")
    )
  } else if (identical(template_name, "numbered_key")) {
    plot_for(
      template_name,
      top_n = 0,
      label_genes = c("KLF15", "FKBP5", "KCTD12", "SOX4")
    )
  } else if (identical(template_name, "top_flag")) {
    plot_for(template_name, top_n = 1)
  } else {
    plot_for(template_name, top_n = 2)
  }
})
names(small_plots) <- template_names

for (template_name in template_names) {
  vp_save(
    recommended_plots[[template_name]],
    file.path(recommended_root, paste0(template_name, ".png")),
    width = 4.6,
    height = 3.8,
    dpi = 320
  )
  vp_save(
    small_plots[[template_name]],
    file.path(small_root, paste0(template_name, ".png")),
    width = 2.4,
    height = 2.4,
    dpi = 320
  )
}

default_overview <- patchwork::wrap_plots(recommended_plots, ncol = 2)

ggplot2::ggsave(
  filename = file.path(
    output_root,
    "volcanoplus-template-overview-default.png"
  ),
  plot = default_overview,
  width = 9.2,
  height = 19,
  dpi = 240,
  bg = "white"
)

ggplot2::ggsave(
  filename = file.path(
    readme_figure_root,
    "volcanoplus-template-overview-default.png"
  ),
  plot = default_overview,
  width = 9.2,
  height = 19,
  dpi = 240,
  bg = "white"
)

gallery_plots <- lapply(seq_along(template_names), function(index) {
  template_name <- template_names[[index]]
  plot_for(
    template_name,
    title = sprintf("%02d  %s", index, catalog$display[[index]])
  )
})

gallery <- patchwork::wrap_plots(gallery_plots, ncol = 2) +
  patchwork::plot_annotation(
    title = "volcanoplus: point palette x label display",
    subtitle = paste(
      "Source-derived demo: GSE52778 airway cells, dexamethasone vs untreated;",
      sprintf(
        "%s filtered source rows + %s display support points;",
        format(nrow(airway_dex), big.mark = ","),
        format(sum(airway_demo$demo_origin == "synthetic_support"), big.mark = ",")
      ),
      "deterministically refined for label separation;",
      "automatic labels: top 5 per direction; dashed lines:",
      "abs(log2FC) >= log2(1.5), FDR <= 0.05"
    ),
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(size = 17, face = "bold", colour = "#17191D"),
      plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#555A61"),
      plot.margin = ggplot2::margin(8, 10, 10, 10)
    )
  )

ggplot2::ggsave(
  filename = file.path(output_root, "volcanoplus-template-gallery.png"),
  plot = gallery,
  width = 10,
  height = 19.2,
  dpi = 200,
  bg = "white"
)

small_gallery_plots <- lapply(seq_along(template_names), function(index) {
  template_name <- template_names[[index]]
  small_plots[[template_name]] +
    ggplot2::labs(title = sprintf("%02d  %s", index, catalog$display[[index]])) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 10.5))
})

small_gallery <- patchwork::wrap_plots(small_gallery_plots, ncol = 5) +
  patchwork::plot_annotation(
    title = "Small-panel audit (2.4-inch panels; reduced label sets)",
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(size = 14, face = "bold"),
      plot.margin = ggplot2::margin(6, 8, 8, 8)
    )
  )

ggplot2::ggsave(
  filename = file.path(output_root, "volcanoplus-template-gallery-small.png"),
  plot = small_gallery,
  width = 12,
  height = 5.9,
  dpi = 200,
  bg = "white"
)
