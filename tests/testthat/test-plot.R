test_that("all stable templates render without warnings", {
  for (template_name in vp_templates()$template) {
    expect_warning(
      plot <- vp_plot(
        test_data,
        log2fc = "log2FC",
        pvalue = "pvalue",
        label = "gene",
        template = template_name,
        label_genes = test_labels
      ),
      NA
    )
    expect_s3_class(plot, "ggplot")
  }
})

test_that("paper-panel defaults omit narrative text", {
  plot <- vp_plot(test_data, "log2FC", "pvalue", "gene")
  expect_null(plot$labels$title)
  expect_null(plot$labels$subtitle)
  expect_null(plot$labels$caption)
})

test_that("x-axis limits are symmetric by default and can be released", {
  plot <- vp_plot(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    top_n = 0
  )
  x_limits <- plot$scales$get_scales("x")$limits
  expect_equal(x_limits[[1]], -x_limits[[2]])
  expect_true(vp_resolved_spec(plot)$symmetric_limits)
  expect_equal(vp_resolved_spec(plot)$x_limits, x_limits)

  natural_plot <- vp_plot(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    top_n = 0,
    symmetric_limits = FALSE
  )
  expect_null(natural_plot$scales$get_scales("x")$limits)
  expect_false(vp_resolved_spec(natural_plot)$symmetric_limits)
  expect_null(vp_resolved_spec(natural_plot)$x_limits)
})

test_that("fc_cap preserves sign and classification while capping display x", {
  cap_data <- test_data
  cap_data$log2FC[1:4] <- c(-8, -2, 3, 9)

  uncapped <- vp_plot(
    cap_data,
    "log2FC",
    "pvalue",
    "gene",
    top_n = 0
  )
  capped <- vp_plot(
    cap_data,
    "log2FC",
    "pvalue",
    "gene",
    top_n = 0,
    fc_cap = 1
  )

  expect_identical(capped$data$.vp_log2fc, uncapped$data$.vp_log2fc)
  expect_identical(capped$data$.vp_status, uncapped$data$.vp_status)
  expect_true(all(capped$data$.vp_display_log2fc <= 1))
  expect_true(all(capped$data$.vp_display_log2fc >= -1))
  expect_true(all(
    capped$data$.vp_display_log2fc[capped$data$.vp_log2fc > 1] == 1
  ))
  expect_true(all(
    capped$data$.vp_display_log2fc[capped$data$.vp_log2fc < -1] == -1
  ))

  resolved <- vp_resolved_spec(capped)
  expect_equal(resolved$fc_cap, 1)
  expect_equal(resolved$x_limits, c(-1, 1))
  expect_equal(
    unname(resolved$capped_counts),
    c(
      sum(capped$data$.vp_log2fc < -1),
      sum(capped$data$.vp_log2fc > 1)
    )
  )

  built_x <- unlist(lapply(ggplot2::ggplot_build(capped)$data, `[[`, "x"))
  expect_true(all(abs(built_x[is.finite(built_x)]) <= 1))
})

test_that("all templates apply the fold-change display cap", {
  cap_data <- test_data
  cap_data$log2FC[1:2] <- c(-7, 8)
  for (template_name in vp_templates()$template) {
    plot <- vp_plot(
      cap_data,
      "log2FC",
      "pvalue",
      "gene",
      template = template_name,
      top_n = 2,
      fc_cap = 2
    )
    expect_equal(range(plot$data$.vp_display_log2fc), c(-2, 2))
    expect_silent(ggplot2::ggplot_build(plot))
  }
})

test_that("gene labels use upright type across templates", {
  for (template_name in vp_templates()$template) {
    plot <- vp_plot(
      test_data,
      "log2FC",
      "pvalue",
      "gene",
      template = template_name,
      label_genes = test_labels
    )
    fontfaces <- vapply(
      plot$layers,
      function(layer) {
        face <- layer$aes_params$fontface
        if (is.null(face)) "plain" else face
      },
      character(1)
    )
    expect_false(any(fontfaces == "italic"))
  }
})

test_that("NEJM leaders retain visibly curved geometry", {
  plot <- vp_plot(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    template = "nejm_curve",
    label_genes = test_labels
  )
  label_layer <- plot$layers[[length(plot$layers)]]

  expect_gt(label_layer$aes_params$segment.curvature, 0.2)
  expect_gte(label_layer$aes_params$segment.ncp, 5)
  expect_gt(label_layer$aes_params$segment.angle, 45)
  expect_false(label_layer$aes_params$segment.square)
  expect_true(all(abs(label_layer$position$x) >= 0.5))
  expect_gt(label_layer$position$y, 0.4)
})

test_that("all templates support a no-label rendering", {
  for (template_name in vp_templates()$template) {
    plot <- vp_plot(
      test_data,
      "log2FC",
      "pvalue",
      "gene",
      template = template_name,
      label_genes = NULL,
      top_n = 0
    )
    expect_length(vp_resolved_spec(plot)$labels, 0L)
    label_geoms <- vapply(
      plot$layers,
      function(layer) {
        any(grepl("Text|Label", class(layer$geom)))
      },
      logical(1)
    )
    expect_false(any(label_geoms))
    if (identical(template_name, "numbered_key")) {
      expect_null(plot$labels$caption)
    }
  }

  explicit_off <- vp_plot(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    label_genes = character(0)
  )
  expect_length(vp_resolved_spec(explicit_off)$labels, 0L)
})

test_that("resolved metadata reports effective overrides and class counts", {
  custom_palette <- c(Down = "#0072B2", NS = "#BDBDBD", Up = "#D55E00")
  plot <- vp_plot(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    template = "classic_straight",
    label_genes = test_labels,
    pvalue_label = "FDR",
    palette = custom_palette,
    point_size = 1.2,
    point_alpha = 0.75,
    label_size = 3,
    base_size = 11,
    legend_position = "bottom",
    show_counts = TRUE,
    show_thresholds = FALSE,
    seed = 99
  )
  resolved <- vp_resolved_spec(plot)
  expect_s3_class(resolved, "volcanoplus_resolved_spec")
  expect_identical(resolved$palette, custom_palette)
  expect_identical(resolved$palette_id, "custom")
  expect_identical(resolved$palette_role, "balanced_general")
  expect_equal(resolved$point_size, 1.2)
  expect_equal(resolved$point_alpha, 0.75)
  expect_equal(resolved$base_size, 11)
  expect_identical(resolved$legend_position, "bottom")
  expect_false(resolved$show_thresholds)
  expect_equal(sum(resolved$class_counts), nrow(test_data))
  expect_identical(resolved$labels, test_labels)
})

test_that("default plots report the template palette identity", {
  plot <- vp_plot(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    template = "npg_halo"
  )
  resolved <- vp_resolved_spec(plot)
  expect_identical(resolved$palette_id, "npg_bright")
  expect_identical(resolved$palette_role, "journal_bright")
})

test_that("duplicate explicit labels resolve to one lowest-p row", {
  duplicated_data <- rbind(test_data, test_data[201, , drop = FALSE])
  duplicated_data$pvalue[nrow(duplicated_data)] <- 1e-08
  plot <- vp_plot(
    duplicated_data,
    "log2FC",
    "pvalue",
    "gene",
    label_genes = "GENE201"
  )
  expect_identical(vp_resolved_spec(plot)$labels, "GENE201")
})

test_that("replacement templates use distinct label geometry", {
  top_plot <- vp_plot(
    test_data, "log2FC", "pvalue", "gene",
    template = "top_flag", label_genes = test_labels
  )
  top_geoms <- vapply(top_plot$layers, function(layer) class(layer$geom)[1], character(1))
  expect_true("GeomSegment" %in% top_geoms)
  expect_false(any(grepl("LabelRepel", top_geoms)))

  top_data <- .vp_prepare_data(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    log2(1.5),
    0.05
  )
  top_labels <- .vp_select_labels(top_data, NULL, 5)
  top_layout <- .vp_top_flag_layout(top_data, top_labels)
  x_near <- max(abs(top_data$.vp_display_log2fc)) * 0.16
  y_clearance <- max(top_data$.vp_score) * 0.2
  for (side in c("left", "right")) {
    side_layout <- top_layout[top_layout$.vp_side == side, , drop = FALSE]
    if (nrow(side_layout) < 2L) {
      next
    }
    pairs <- utils::combn(seq_len(nrow(side_layout)), 2L)
    nearby <- abs(
      side_layout$.vp_flag_x[pairs[1, ]] -
        side_layout$.vp_flag_x[pairs[2, ]]
    ) < x_near
    if (any(nearby)) {
      vertical_gap <- abs(
        side_layout$.vp_flag_y[pairs[1, nearby]] -
          side_layout$.vp_flag_y[pairs[2, nearby]]
      )
      expect_true(all(vertical_gap >= y_clearance * 0.99))
    }
  }

  numbered_plot <- vp_plot(
    test_data, "log2FC", "pvalue", "gene",
    template = "numbered_key", label_genes = test_labels
  )
  expect_match(numbered_plot$labels$caption, "Key:")
  numbered_geoms <- vapply(
    numbered_plot$layers,
    function(layer) class(layer$geom)[1],
    character(1)
  )
  expect_true("GeomSegment" %in% numbered_geoms)
  expect_false(any(vapply(
    numbered_plot$layers,
    function(layer) inherits(layer$geom, "GeomTextRepel"),
    logical(1)
  )))

  dense_labels <- top_labels[seq_len(4L), , drop = FALSE]
  dense_labels$.vp_number <- seq_len(nrow(dense_labels))
  dense_labels$.vp_log2fc[[4]] <- dense_labels$.vp_log2fc[[3]] + 0.001
  dense_labels$.vp_display_log2fc[[4]] <-
    dense_labels$.vp_display_log2fc[[3]] + 0.001
  dense_labels$.vp_score[[4]] <- dense_labels$.vp_score[[3]] - 0.001
  numbered_layout <- .vp_numbered_layout(top_data, dense_labels)
  clearance <- attr(numbered_layout, "numbered_clearance")
  x_range <- range(top_data$.vp_display_log2fc)
  y_range <- range(top_data$.vp_score)
  x_position <- (
    numbered_layout$.vp_number_x - x_range[[1]]
  ) / diff(x_range)
  y_position <- (
    numbered_layout$.vp_number_y - y_range[[1]]
  ) / diff(y_range)
  pairs <- utils::combn(seq_len(nrow(numbered_layout)), 2L)
  distance <- (
    (x_position[pairs[1, ]] - x_position[pairs[2, ]]) / clearance[["x"]]
  )^2 + (
    (y_position[pairs[1, ]] - y_position[pairs[2, ]]) / clearance[["y"]]
  )^2
  expect_true(all(distance >= 0.99))
  expect_true(any(
    numbered_layout$.vp_number_x != dense_labels$.vp_display_log2fc |
      numbered_layout$.vp_number_y != dense_labels$.vp_score
  ))
})

test_that("new templates add threshold-evidence and priority encodings", {
  quartet_plot <- vp_plot(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    template = "threshold_quartet",
    label_genes = test_labels
  )
  quartet_mappings <- vapply(
    quartet_plot$layers,
    function(layer) paste(deparse(layer$mapping$colour), collapse = ""),
    character(1)
  )
  expect_true(any(grepl(".vp_gate", quartet_mappings, fixed = TRUE)))
  quartet_resolved <- vp_resolved_spec(quartet_plot)
  expect_identical(
    names(quartet_resolved$class_counts),
    c("Neither", "FC only", "P only", "Both")
  )
  expect_equal(sum(quartet_resolved$class_counts), nrow(test_data))
  expect_equal(
    quartet_plot$guides$guides$colour$params$nrow,
    2L
  )

  priority_plot <- vp_plot(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    template = "priority_star",
    label_genes = test_labels
  )
  point_shapes <- vapply(
    priority_plot$layers,
    function(layer) {
      shape <- layer$aes_params$shape
      if (is.null(shape)) NA_real_ else as.numeric(shape)
    },
    numeric(1)
  )
  expect_true(8 %in% point_shapes)
})

test_that("invalid template and palette overrides are rejected", {
  expect_error(
    vp_plot(test_data, "log2FC", "pvalue", "gene", template = "outside_elbow"),
    "must be one of"
  )
  expect_error(
    vp_plot(
      test_data, "log2FC", "pvalue", "gene",
      palette = c(Down = "bad", NS = "grey", Up = "red")
    ),
    "Invalid colour"
  )
  expect_error(
    vp_plot(
      test_data, "log2FC", "pvalue", "gene",
      template = "threshold_quartet",
      palette = c("grey", "gold", "purple")
    ),
    "4 colours"
  )
})
