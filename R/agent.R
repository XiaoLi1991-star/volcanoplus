.vp_plot_capabilities <- function() {
  data.frame(
    parameter = c(
      "data", "log2fc", "pvalue", "label", "template", "label_genes",
      "top_n", "fc_cutoff", "p_cutoff", "pvalue_label", "palette",
      "point_size", "point_alpha", "label_size", "base_size",
      "legend_position", "show_counts", "show_thresholds",
      "title", "subtitle", "caption", "seed", "symmetric_limits", "fc_cap"
    ),
    type = c(
      "data.frame", rep("column_name", 3), "choice", "character_vector",
      "integer", "number", "number", "string", "named_colour_vector",
      "number_or_null", "number_or_null", "number_or_null", "number",
      "choice", "logical", "logical", "string_or_null", "string_or_null",
      "string_or_null", "integer", "logical", "number_or_null"
    ),
    required = c(
      TRUE, TRUE, TRUE, TRUE, rep(FALSE, 20)
    ),
    default = c(
      NA, NA, NA, NA, "nc_direct", "NULL", "5", "log2(1.5)", "0.05",
      "P", "NULL", "NULL", "NULL", "NULL", "11.5", "top", "FALSE",
      "TRUE", "NULL", "NULL", "NULL", "2026", "TRUE", "NULL"
    ),
    choices = c(
      rep(NA, 4),
      paste(vp_templates()$template, collapse = "|"),
      rep(NA, 10),
      "top|bottom|left|right|none",
      rep(NA, 8)
    ),
    bounds = c(
      rep(NA, 6), "[0, Inf)", "[0, Inf)", "(0, 1]", NA, NA,
      "(0, Inf)|NULL", "(0, 1]|NULL", "(0, Inf)|NULL", "(0, Inf)",
      NA, NA, NA, NA, NA, NA, "finite integer", NA,
      "[fc_cutoff, Inf)|NULL"
    ),
    description = c(
      "Differential-expression result table.",
      "Numeric log2 fold-change column.",
      "Numeric raw or adjusted p-value column.",
      "Feature or gene label column.",
      "Stable visual template ID.",
      "Optional explicit labels; use character(0) to suppress all gene labels.",
      "Automatic labels per direction when label_genes is NULL; 0 disables them.",
      "Absolute log2 fold-change threshold.",
      "P-value threshold.",
      "Text used in the transformed y-axis label.",
      "Optional named colour override matching the selected template classes.",
      "Optional template point-size override.",
      "Optional template alpha override.",
      "Optional template label-size override in millimetres.",
      "Base typography size in points.",
      "Frameless legend placement.",
      "Include class counts in legend labels.",
      "Draw fold-change and p-value threshold lines.",
      "Optional panel title; defaults to no title.",
      "Optional panel subtitle; defaults to no subtitle.",
      "Optional caption; numbered_key appends its gene key here.",
      "Deterministic label-layout seed.",
      "Use matching negative and positive x-axis limits centred on zero.",
      paste(
        "Optional maximum absolute displayed log2 fold change;",
        "classification retains the original values."
      )
    ),
    stringsAsFactors = FALSE
  )
}

#' Input profiles recognized by volcanoplus
#'
#' @return A data frame describing the supported semantic input shape.
#' @export
vp_input_profiles <- function() {
  data.frame(
    profile_id = "differential_expression",
    description = "One row per tested feature with fold change, p-value, and label columns.",
    required_roles = "log2fc|pvalue|label",
    optional_roles = "annotation",
    accepted_types = "numeric|numeric|character",
    candidate_templates = paste(vp_templates()$template, collapse = "|"),
    stringsAsFactors = FALSE
  )
}

#' Return per-template Agent contracts
#'
#' @param template Optional stable template ID. `NULL` returns all contracts.
#'
#' @return A named list of template contract objects.
#' @export
vp_template_contract <- function(template = NULL) {
  specs <- .vp_template_specs()
  if (!is.null(template)) {
    if (!is.character(template) || length(template) != 1L ||
        !template %in% names(specs)) {
      stop(
        "`template` must be NULL or one of: ",
        paste(names(specs), collapse = ", "),
        call. = FALSE
      )
    }
    specs <- specs[template]
  }

  contracts <- lapply(names(specs), function(template_id) {
    spec <- specs[[template_id]]
    colour_role <- if (identical(spec$point_style, "threshold4")) {
      "threshold_evidence"
    } else {
      "threshold_class"
    }
    list(
      template_id = template_id,
      family = spec$family,
      status = spec$status,
      palette_id = spec$palette_id,
      palette_role = spec$palette_role,
      palette_classes = names(spec$palette),
      point_style = spec$point_style,
      label_style = spec$label_style,
      label_fontface = "plain",
      scientific_purpose = spec$purpose,
      required_roles = c("log2fc", "pvalue", "label"),
      optional_roles = "annotation",
      accepted_column_types = c(log2fc = "numeric", pvalue = "numeric", label = "character"),
      row_limits = c(min = 3, max = Inf),
      default_mapping = c(x = "log2fc", y = "-log10(pvalue)", colour = colour_role),
      allowed_transformations = c(
        "pvalue_to_negative_log10",
        "signed_log2fc_display_cap"
      ),
      encoding = spec$encoding,
      unsuitable_data_warning = spec$unsuitable,
      alternative_template = if (template_id == "top_flag") "numbered_key" else "classic_straight",
      platform_visible = TRUE,
      maturity = "stable"
    )
  })
  names(contracts) <- names(specs)
  contracts
}

#' Describe volcanoplus capabilities
#'
#' @return A machine-readable package capability list.
#' @export
vp_capabilities <- function() {
  list(
    package = "volcanoplus",
    engine = "ggplot2",
    primary_plot_function = "vp_plot",
    templates = vp_templates(),
    palettes = vp_palettes(),
    input_profiles = vp_input_profiles(),
    parameters = .vp_plot_capabilities(),
    output_formats = c("png", "pdf", "svg", "tiff"),
    recommended_export = list(width = 4.6, height = 3.8, units = "in", dpi = 320)
  )
}

#' Extract resolved plotting metadata
#'
#' @param plot A plot returned by [vp_plot()].
#'
#' @return A printable resolved specification.
#' @export
vp_resolved_spec <- function(plot) {
  spec <- attr(plot, "volcanoplus_spec", exact = TRUE)
  if (is.null(spec)) {
    stop("`plot` does not contain a volcanoplus resolved specification.", call. = FALSE)
  }
  structure(spec, class = "volcanoplus_resolved_spec")
}

#' @export
print.volcanoplus_resolved_spec <- function(x, ...) {
  cat("<volcanoplus resolved spec>\n")
  cat("template:", x$template, "\n")
  cat("palette:", x$palette_id, "\n")
  cat("rows:", x$n_rows, "\n")
  cat(
    "x display:",
    if (isTRUE(x$symmetric_limits)) "symmetric" else "data range",
    "| cap:",
    if (is.null(x$fc_cap)) "none" else x$fc_cap,
    "\n"
  )
  cat(
    "classes:",
    paste(names(x$class_counts), unname(x$class_counts), sep = "=", collapse = ", "),
    "\n"
  )
  cat("labels:", paste(x$labels, collapse = ", "), "\n")
  cat(
    "export:",
    paste0(x$recommended_export$width, " x ", x$recommended_export$height, " in @ ",
           x$recommended_export$dpi, " dpi"),
    "\n"
  )
  invisible(x)
}
