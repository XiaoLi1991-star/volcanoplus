.vp_scalar_number <- function(x, name, lower = -Inf, upper = Inf,
                              lower_open = FALSE, upper_open = FALSE) {
  valid <- is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x)
  if (valid) {
    valid <- if (lower_open) x > lower else x >= lower
  }
  if (valid) {
    valid <- if (upper_open) x < upper else x <= upper
  }
  if (!valid) {
    interval <- paste0(
      if (lower_open) "(" else "[",
      lower,
      ", ",
      upper,
      if (upper_open) ")" else "]"
    )
    stop("`", name, "` must be one finite number in ", interval, ".", call. = FALSE)
  }
  as.numeric(x)
}

.vp_resolve_palette <- function(palette, template_palette) {
  if (is.null(palette)) {
    return(template_palette)
  }
  required <- names(template_palette)
  if (!is.character(palette) || length(palette) != length(required) ||
      anyNA(palette)) {
    stop(
      "`palette` must be NULL or a character vector of ",
      length(required),
      " colours for the selected template.",
      call. = FALSE
    )
  }
  if (is.null(names(palette))) {
    names(palette) <- required
  }
  if (!all(required %in% names(palette))) {
    stop(
      "`palette` must contain named colours for: ",
      paste(required, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  palette <- palette[required]
  valid <- vapply(palette, function(value) {
    tryCatch({
      grDevices::col2rgb(value)
      TRUE
    }, error = function(...) FALSE)
  }, logical(1))
  if (!all(valid)) {
    stop(
      "Invalid colour value(s): ",
      paste(names(palette)[!valid], collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  palette
}

#' Validate a differential-expression table for volcanoplus
#'
#' @param data A data frame.
#' @param log2fc,pvalue,label Column names supplied as strings.
#' @param template A stable template ID.
#' @param label_genes Optional labels requested by the user.
#' @param top_n Number of automatic labels per direction.
#' @param fc_cutoff,p_cutoff Significance thresholds.
#' @param symmetric_limits Use matching negative and positive x-axis limits
#'   centred on zero.
#' @param fc_cap Optional finite maximum absolute displayed log2 fold change.
#'   It must be positive and at least `fc_cutoff`.
#'
#' @return A structured validation result.
#' @export
vp_validate <- function(data,
                        log2fc,
                        pvalue,
                        label,
                        template = "nc_direct",
                        label_genes = NULL,
                        top_n = 5,
                        fc_cutoff = log2(1.5),
                        p_cutoff = 0.05,
                        symmetric_limits = TRUE,
                        fc_cap = NULL) {
  errors <- character()
  warnings <- character()
  specs <- .vp_template_specs()
  top_n_valid <- is.numeric(top_n) && length(top_n) == 1L &&
    !is.na(top_n) && is.finite(top_n) && top_n >= 0 && top_n == floor(top_n)
  fc_cutoff_valid <- is.numeric(fc_cutoff) && length(fc_cutoff) == 1L &&
    !is.na(fc_cutoff) && is.finite(fc_cutoff) && fc_cutoff >= 0
  p_cutoff_valid <- is.numeric(p_cutoff) && length(p_cutoff) == 1L &&
    !is.na(p_cutoff) && is.finite(p_cutoff) && p_cutoff > 0 && p_cutoff <= 1
  symmetric_limits_valid <- is.logical(symmetric_limits) &&
    length(symmetric_limits) == 1L && !is.na(symmetric_limits)
  fc_cap_valid <- is.null(fc_cap) || (
    is.numeric(fc_cap) && length(fc_cap) == 1L &&
      !is.na(fc_cap) && is.finite(fc_cap) && fc_cap > 0
  )
  fc_cap_threshold_valid <- !fc_cap_valid || is.null(fc_cap) ||
    !fc_cutoff_valid || fc_cap >= fc_cutoff

  if (!is.data.frame(data)) {
    errors <- c(errors, "`data` must be a data frame.")
  }
  if (!is.character(template) || length(template) != 1L ||
      is.na(template) || !template %in% names(specs)) {
    errors <- c(
      errors,
      paste0("`template` must be one of: ", paste(names(specs), collapse = ", "), ".")
    )
  }

  mappings <- list(log2fc = log2fc, pvalue = pvalue, label = label)
  mapping_valid <- vapply(
    mappings,
    function(value) is.character(value) && length(value) == 1L &&
      !is.na(value) && nzchar(value),
    logical(1)
  )
  if (!all(mapping_valid)) {
    errors <- c(errors, "`log2fc`, `pvalue`, and `label` must be non-empty column names.")
  }

  if (is.data.frame(data) && all(mapping_valid)) {
    mapping_columns <- unlist(mappings, use.names = FALSE)
    missing_columns <- setdiff(mapping_columns, names(data))
    if (length(missing_columns)) {
      errors <- c(
        errors,
        paste0("Missing required column(s): ", paste(missing_columns, collapse = ", "), ".")
      )
    } else {
      fc <- data[[log2fc]]
      p <- data[[pvalue]]
      labels <- data[[label]]
      if (!is.numeric(fc)) {
        errors <- c(errors, "`log2fc` column must be numeric.")
      }
      if (!is.numeric(p)) {
        errors <- c(errors, "`pvalue` column must be numeric.")
      }
      if (is.numeric(fc) && is.numeric(p)) {
        valid_rows <- is.finite(fc) & is.finite(p) & p >= 0 & p <= 1
        if (!any(valid_rows)) {
          errors <- c(errors, "No finite rows with p-values in [0, 1] were found.")
        } else {
          removed <- sum(!valid_rows)
          if (removed > 0) {
            warnings <- c(
              warnings,
              paste0(removed, " row(s) with invalid fold changes or p-values will be removed.")
            )
          }
          if (any(p[valid_rows] == 0)) {
            warnings <- c(
              warnings,
              "Zero p-values will be plotted one log10 unit beyond the smallest positive p-value."
            )
          }
          if (sum(valid_rows) < 20L) {
            warnings <- c(warnings, "Fewer than 20 valid rows may not form a useful volcano plot.")
          }
          if (fc_cutoff_valid && p_cutoff_valid) {
            up <- sum(valid_rows & p <= p_cutoff & fc >= fc_cutoff, na.rm = TRUE)
            down <- sum(valid_rows & p <= p_cutoff & fc <= -fc_cutoff, na.rm = TRUE)
            if (up == 0L || down == 0L) {
              warnings <- c(
                warnings,
                paste0("Thresholds resolve to ", down, " Down and ", up, " Up row(s).")
              )
            }
          }
          if (fc_cap_valid && !is.null(fc_cap)) {
            capped_negative <- sum(valid_rows & fc < -fc_cap, na.rm = TRUE)
            capped_positive <- sum(valid_rows & fc > fc_cap, na.rm = TRUE)
            if (capped_negative + capped_positive > 0L) {
              warnings <- c(
                warnings,
                paste0(
                  capped_negative,
                  " negative and ",
                  capped_positive,
                  " positive row(s) will be displayed at the fold-change cap."
                )
              )
            }
          }
        }
      }
      label_chr <- as.character(labels)
      duplicated_labels <- unique(label_chr[!is.na(label_chr) & duplicated(label_chr)])
      if (length(duplicated_labels)) {
        warnings <- c(
          warnings,
          paste0(
            "Duplicate labels detected; the lowest-p row will be used for each selected label: ",
            paste(utils::head(duplicated_labels, 5L), collapse = ", "),
            if (length(duplicated_labels) > 5L) ", ..." else "",
            "."
          )
        )
      }
      if (!is.null(label_genes)) {
        missing_labels <- setdiff(unique(as.character(label_genes)), label_chr)
        if (length(missing_labels)) {
          warnings <- c(
            warnings,
            paste0(
              "Requested label(s) not found: ",
              paste(utils::head(missing_labels, 8L), collapse = ", "),
              if (length(missing_labels) > 8L) ", ..." else "",
              "."
            )
          )
        }
      }
    }
  }

  if (!top_n_valid) {
    errors <- c(errors, "`top_n` must be one non-negative integer.")
  }
  if (!fc_cutoff_valid) {
    errors <- c(errors, "`fc_cutoff` must be one non-negative finite number.")
  }
  if (!p_cutoff_valid) {
    errors <- c(errors, "`p_cutoff` must be in (0, 1].")
  }
  if (!symmetric_limits_valid) {
    errors <- c(errors, "`symmetric_limits` must be TRUE or FALSE.")
  }
  if (!fc_cap_valid) {
    errors <- c(errors, "`fc_cap` must be NULL or one positive finite number.")
  } else if (!fc_cap_threshold_valid) {
    errors <- c(
      errors,
      "`fc_cap` must be greater than or equal to `fc_cutoff`."
    )
  }

  suggested_fix <- if (length(errors)) {
    "Correct the blocking errors before calling vp_plot()."
  } else if (length(warnings)) {
    "Review warnings; the table can still be rendered."
  } else {
    "No changes required."
  }
  transformation_classes <- if (
    is.character(template) &&
      length(template) == 1L &&
      !is.na(template) &&
      template %in% names(specs) &&
      identical(specs[[template]]$point_style, "threshold4")
  ) {
    "thresholds -> Neither/FC only/P only/Both"
  } else {
    "thresholds -> Down/NS/Up"
  }

  structure(
    list(
      profile_id = "differential_expression",
      confidence = if (length(errors)) 0 else 1,
      mapping = mappings,
      transformations = c(
        "pvalue -> -log10(pvalue)",
        if (is.null(fc_cap)) {
          "log2fc display -> unchanged"
        } else if (fc_cap_valid) {
          paste0("log2fc display -> signed cap at ", fc_cap)
        } else {
          "log2fc display -> unresolved"
        },
        transformation_classes
      ),
      candidate_templates = names(specs),
      blocking_errors = unique(errors),
      warnings = unique(warnings),
      suggested_fix = suggested_fix,
      resolved_options = list(
        template = template,
        top_n = if (top_n_valid) as.integer(top_n) else NA_integer_,
        fc_cutoff = fc_cutoff,
        p_cutoff = p_cutoff,
        symmetric_limits = if (symmetric_limits_valid) {
          symmetric_limits
        } else {
          NA
        },
        fc_cap = if (fc_cap_valid) fc_cap else NA_real_
      )
    ),
    class = "volcanoplus_validation"
  )
}

#' @export
print.volcanoplus_validation <- function(x, ...) {
  cat("<volcanoplus validation>\n")
  cat("profile:", x$profile_id, "\n")
  cat("blocking errors:", length(x$blocking_errors), "\n")
  cat("warnings:", length(x$warnings), "\n")
  if (length(x$blocking_errors)) {
    cat(paste0("  - ", x$blocking_errors, collapse = "\n"), "\n")
  }
  if (length(x$warnings)) {
    cat(paste0("  - ", x$warnings, collapse = "\n"), "\n")
  }
  invisible(x)
}
