.vp_prepare_data <- function(data,
                             log2fc,
                             pvalue,
                             label,
                             fc_cutoff,
                             p_cutoff,
                             fc_cap = NULL) {
  fc <- data[[log2fc]]
  p <- data[[pvalue]]
  keep <- is.finite(fc) & is.finite(p) & p >= 0 & p <= 1

  d <- data.frame(
    .vp_row = which(keep),
    .vp_label = as.character(data[[label]][keep]),
    .vp_log2fc = fc[keep],
    .vp_pvalue = p[keep],
    stringsAsFactors = FALSE
  )
  positive_p <- d$.vp_pvalue[d$.vp_pvalue > 0]
  zero_floor <- if (length(positive_p)) min(positive_p) / 10 else .Machine$double.xmin
  d$.vp_score <- -log10(pmax(d$.vp_pvalue, zero_floor))
  d$.vp_status <- ifelse(
    d$.vp_pvalue <= p_cutoff & d$.vp_log2fc >= fc_cutoff,
    "Up",
    ifelse(
      d$.vp_pvalue <= p_cutoff & d$.vp_log2fc <= -fc_cutoff,
      "Down",
      "NS"
    )
  )
  d$.vp_status <- factor(d$.vp_status, levels = c("Down", "NS", "Up"))
  passes_fc <- abs(d$.vp_log2fc) >= fc_cutoff
  passes_p <- d$.vp_pvalue <= p_cutoff
  d$.vp_gate <- ifelse(
    passes_fc & passes_p,
    "Both",
    ifelse(
      passes_fc,
      "FC only",
      ifelse(passes_p, "P only", "Neither")
    )
  )
  d$.vp_gate <- factor(
    d$.vp_gate,
    levels = c("Neither", "FC only", "P only", "Both")
  )
  d$.vp_display_log2fc <- d$.vp_log2fc
  d$.vp_fc_capped <- FALSE
  if (!is.null(fc_cap)) {
    d$.vp_display_log2fc <- pmax(
      -fc_cap,
      pmin(fc_cap, d$.vp_log2fc)
    )
    d$.vp_fc_capped <- abs(d$.vp_log2fc) > fc_cap
  }

  # Draw the neutral cloud first so significant points stay visible.
  d <- d[order(as.character(d$.vp_status) != "NS"), , drop = FALSE]
  rownames(d) <- NULL
  attr(d, "zero_floor") <- zero_floor
  d
}

.vp_x_limits <- function(d, symmetric_limits, fc_cutoff) {
  if (!isTRUE(symmetric_limits)) {
    return(NULL)
  }
  x_abs <- max(abs(d$.vp_display_log2fc), fc_cutoff, na.rm = TRUE)
  if (!is.finite(x_abs) || x_abs <= 0) {
    x_abs <- 1
  }
  c(-x_abs, x_abs)
}

.vp_select_labels <- function(d, label_genes, top_n) {
  if (!is.null(label_genes)) {
    wanted <- unique(as.character(label_genes))
    labels <- d[d$.vp_label %in% wanted, , drop = FALSE]
    labels$.vp_order <- match(labels$.vp_label, wanted)
    labels <- labels[
      order(labels$.vp_order, labels$.vp_pvalue, -abs(labels$.vp_log2fc)),
      ,
      drop = FALSE
    ]
    labels <- labels[!duplicated(labels$.vp_label), , drop = FALSE]
    return(labels[order(labels$.vp_order), , drop = FALSE])
  }

  top_n <- as.integer(top_n)
  if (top_n == 0L) {
    return(d[FALSE, , drop = FALSE])
  }
  selected <- lapply(c("Down", "Up"), function(status) {
    candidates <- d[as.character(d$.vp_status) == status, , drop = FALSE]
    candidates <- candidates[
      order(candidates$.vp_pvalue, -abs(candidates$.vp_log2fc)),
      ,
      drop = FALSE
    ]
    utils::head(candidates, top_n)
  })
  do.call(rbind, selected)
}

.vp_theme <- function(base_size = 11.5, legend_position = "top") {
  title_size <- base_size + 1
  annotation_size <- max(base_size - 1, 6)
  tick_size <- max(base_size - 2, 6)

  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = "#27313D"),
      axis.title = ggplot2::element_text(size = title_size, colour = "#25313D"),
      axis.text = ggplot2::element_text(size = tick_size, colour = "#536171"),
      axis.line = ggplot2::element_line(linewidth = 0.45, colour = "#344054"),
      axis.ticks = ggplot2::element_line(linewidth = 0.36, colour = "#667085"),
      axis.ticks.length = grid::unit(2.2, "pt"),
      plot.title = ggplot2::element_text(
        size = title_size,
        face = "plain",
        colour = "#202A36",
        hjust = 0,
        margin = ggplot2::margin(b = 3)
      ),
      plot.subtitle = ggplot2::element_text(
        size = annotation_size,
        colour = "#667085",
        hjust = 0,
        margin = ggplot2::margin(b = 5)
      ),
      plot.caption = ggplot2::element_text(
        size = annotation_size,
        colour = "#475467",
        hjust = 0,
        lineheight = 1.18,
        margin = ggplot2::margin(t = 6)
      ),
      legend.position = legend_position,
      legend.justification = "left",
      legend.direction = "horizontal",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = annotation_size, colour = "#475467"),
      legend.key = ggplot2::element_blank(),
      legend.key.width = grid::unit(10, "pt"),
      legend.key.height = grid::unit(8, "pt"),
      legend.spacing.x = grid::unit(2, "pt"),
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(10, 13, 10, 11)
    )
}

.vp_base_plot <- function(d,
                          spec,
                          palette,
                          point_size,
                          point_alpha,
                          base_size,
                          legend_position,
                          show_counts,
                          show_thresholds,
                          fc_cutoff,
                          p_cutoff,
                          x_limits,
                          pvalue_label,
                          title,
                          subtitle,
                          caption) {
  ns <- d[as.character(d$.vp_status) == "NS", , drop = FALSE]
  signal <- d[as.character(d$.vp_status) != "NS", , drop = FALSE]
  threshold4 <- identical(spec$point_style, "threshold4")
  legend_breaks <- if (threshold4) names(palette) else c("Down", "NS", "Up")
  counts <- if (threshold4) {
    table(factor(d$.vp_gate, levels = legend_breaks))
  } else {
    table(factor(d$.vp_status, levels = legend_breaks))
  }
  legend_labels <- legend_breaks
  if (show_counts) {
    legend_labels <- paste0(legend_breaks, " (", as.integer(counts), ")")
  }
  names(legend_labels) <- legend_breaks

  p <- ggplot2::ggplot(
    d,
    ggplot2::aes(x = .vp_display_log2fc, y = .vp_score)
  )
  if (show_thresholds) {
    p <- p +
      ggplot2::geom_vline(
        xintercept = c(-fc_cutoff, fc_cutoff),
        linewidth = 0.32,
        linetype = "22",
        colour = "#98A2B3"
      ) +
      ggplot2::geom_hline(
        yintercept = -log10(p_cutoff),
        linewidth = 0.32,
        linetype = "22",
        colour = "#98A2B3"
      )
  }

  if (threshold4) {
    neither <- d[as.character(d$.vp_gate) == "Neither", , drop = FALSE]
    evidence <- d[as.character(d$.vp_gate) != "Neither", , drop = FALSE]
    p <- p +
      ggplot2::geom_point(
        data = neither,
        ggplot2::aes(colour = .vp_gate),
        size = point_size,
        alpha = point_alpha * 0.58,
        stroke = 0
      ) +
      ggplot2::geom_point(
        data = evidence,
        ggplot2::aes(colour = .vp_gate),
        size = point_size * 1.15,
        alpha = point_alpha,
        stroke = 0
      )
  } else if (identical(spec$point_style, "bubble")) {
    size_range <- c(max(0.35, point_size * 0.5), point_size * 2.55)
    p <- p +
      ggplot2::geom_point(
        data = ns,
        ggplot2::aes(colour = .vp_status, size = .vp_score),
        alpha = point_alpha * 0.68,
        stroke = 0
      ) +
      ggplot2::geom_point(
        data = signal,
        ggplot2::aes(colour = .vp_status, size = .vp_score),
        alpha = point_alpha,
        stroke = 0
      ) +
      ggplot2::scale_size_continuous(range = size_range, guide = "none")
  } else if (identical(spec$point_style, "soft_fill")) {
    p <- p +
      ggplot2::geom_point(
        data = ns,
        ggplot2::aes(fill = .vp_status),
        shape = 21,
        size = point_size,
        stroke = 0.16,
        colour = "#FFFFFF",
        alpha = point_alpha * 0.72
      ) +
      ggplot2::geom_point(
        data = signal,
        ggplot2::aes(fill = .vp_status),
        shape = 21,
        size = point_size * 1.15,
        stroke = 0.2,
        colour = "#FFFFFF",
        alpha = point_alpha
      )
  } else if (identical(spec$point_style, "shape")) {
    p <- p +
      ggplot2::geom_point(
        data = ns,
        ggplot2::aes(colour = .vp_status, fill = .vp_status, shape = .vp_status),
        size = point_size,
        stroke = 0.2,
        alpha = point_alpha * 0.62
      ) +
      ggplot2::geom_point(
        data = signal,
        ggplot2::aes(colour = .vp_status, fill = .vp_status, shape = .vp_status),
        size = point_size * 1.2,
        stroke = 0.24,
        alpha = point_alpha
      ) +
      ggplot2::scale_shape_manual(
        values = c(Down = 25, NS = 16, Up = 24),
        drop = FALSE,
        guide = "none"
      )
  } else if (identical(spec$point_style, "diamond")) {
    p <- p +
      ggplot2::geom_point(
        data = ns,
        ggplot2::aes(fill = .vp_status),
        shape = 23,
        size = point_size * 0.75,
        stroke = 0.12,
        colour = "#FFFFFF",
        alpha = point_alpha * 0.58,
        show.legend = TRUE
      ) +
      ggplot2::geom_point(
        data = signal,
        ggplot2::aes(fill = .vp_status),
        shape = 23,
        size = point_size * 1.45,
        stroke = 0.24,
        colour = "#FFFFFF",
        alpha = point_alpha
      )
  } else if (identical(spec$point_style, "open")) {
    p <- p +
      ggplot2::geom_point(
        data = ns,
        ggplot2::aes(colour = .vp_status),
        shape = 1,
        size = point_size * 0.82,
        stroke = 0.2,
        alpha = point_alpha * 0.55
      ) +
      ggplot2::geom_point(
        data = signal,
        ggplot2::aes(colour = .vp_status, fill = .vp_status),
        shape = 21,
        size = point_size * 1.35,
        stroke = 0.22,
        alpha = point_alpha
      )
  } else {
    p <- p +
      ggplot2::geom_point(
        data = ns,
        ggplot2::aes(colour = .vp_status),
        size = point_size,
        alpha = point_alpha * 0.62,
        stroke = 0
      ) +
      ggplot2::geom_point(
        data = signal,
        ggplot2::aes(colour = .vp_status),
        size = point_size * 1.12,
        alpha = point_alpha,
        stroke = 0
      )
  }

  fill_legend <- spec$point_style %in% c("soft_fill", "diamond")
  legend_rows <- if (threshold4) 2L else 1L
  fill_values <- if (!is.null(spec$label_fill) &&
    !spec$point_style %in% c("soft_fill", "shape", "diamond", "open")) {
    spec$label_fill
  } else {
    palette
  }
  fill_guide_shape <- if (identical(spec$point_style, "diamond")) 23 else 21
  colour_override <- list(size = 2.3, alpha = 1)
  if (identical(spec$point_style, "shape")) {
    colour_override$shape <- c(25, 16, 24)
    colour_override$fill <- unname(palette[c("Down", "NS", "Up")])
  }
  if (identical(spec$point_style, "open")) {
    colour_override$shape <- 21
    colour_override$fill <- c(
      palette[["Down"]],
      "#FFFFFF",
      palette[["Up"]]
    )
    colour_override$stroke <- 0.4
  }

  p +
    ggplot2::scale_color_manual(
      values = palette,
      breaks = legend_breaks,
      labels = legend_labels,
      drop = FALSE,
      guide = if (fill_legend) "none" else "legend"
    ) +
    ggplot2::scale_fill_manual(
      values = fill_values,
      breaks = legend_breaks,
      labels = legend_labels,
      drop = FALSE,
      guide = if (fill_legend) "legend" else "none"
    ) +
    ggplot2::scale_x_continuous(
      limits = x_limits,
      expand = ggplot2::expansion(mult = c(0.1, 0.1))
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.02, 0.09))
    ) +
    ggplot2::labs(
      x = expression(log[2] * " fold change"),
      y = paste0("-log10(", pvalue_label, ")"),
      title = title,
      subtitle = subtitle,
      caption = caption
    ) +
    ggplot2::guides(
      colour = if (fill_legend) {
        "none"
      } else {
        ggplot2::guide_legend(
          override.aes = colour_override,
          nrow = legend_rows,
          byrow = TRUE
        )
      },
      fill = if (fill_legend) {
        ggplot2::guide_legend(
          override.aes = list(
            shape = fill_guide_shape,
            size = 2.3,
            alpha = 1,
            colour = "#FFFFFF"
          ),
          nrow = legend_rows,
          byrow = TRUE
        )
      } else {
        "none"
      },
      shape = "none"
    ) +
    .vp_theme(base_size = base_size, legend_position = legend_position)
}

.vp_repel_bounds <- function(p) {
  x_range <- range(p$data$.vp_display_log2fc, finite = TRUE)
  x_padding <- max(diff(x_range) * 0.04, 0.04)
  x_range + c(-x_padding, x_padding)
}

.vp_label_colours <- function(labels, spec) {
  palette <- spec$label_palette
  if (is.null(palette)) {
    palette <- spec$palette
  }
  unname(palette[as.character(labels$.vp_status)])
}

.vp_add_repel_labels <- function(p, labels, spec, label_size, point_size, seed) {
  if (!nrow(labels)) {
    return(p)
  }
  style <- spec$label_style
  x_bounds <- .vp_repel_bounds(p)

  if (identical(style, "gate")) {
    return(
      p +
        ggplot2::geom_point(
          data = labels,
          ggplot2::aes(colour = .vp_gate),
          shape = 15,
          size = point_size * 2.15,
          alpha = 1,
          show.legend = FALSE
        ) +
        ggrepel::geom_text_repel(
          data = labels,
          ggplot2::aes(label = .vp_label),
          colour = "#27313D",
          size = label_size,
          box.padding = 0.28,
          point.padding = 0.3,
          xlim = x_bounds,
          min.segment.length = Inf,
          max.overlaps = Inf,
          force = 1.2,
          seed = seed,
          show.legend = FALSE
        )
    )
  }

  if (identical(style, "priority")) {
    return(
      p +
        ggplot2::geom_point(
          data = labels,
          ggplot2::aes(colour = .vp_status),
          shape = 8,
          size = point_size * 2.45,
          stroke = 0.55,
          alpha = 1,
          show.legend = FALSE
        ) +
        ggrepel::geom_text_repel(
          data = labels,
          ggplot2::aes(label = .vp_label),
          colour = "#27313D",
          size = label_size,
          box.padding = 0.28,
          point.padding = 0.36,
          xlim = x_bounds,
          min.segment.length = Inf,
          max.overlaps = Inf,
          force = 1.25,
          seed = seed,
          show.legend = FALSE
        )
    )
  }

  if (identical(style, "direct")) {
    labels$.vp_label_colour <- .vp_label_colours(labels, spec)
    return(
      p +
        ggrepel::geom_text_repel(
          data = labels,
          ggplot2::aes(
            label = .vp_label,
            colour = I(.vp_label_colour)
          ),
          size = label_size,
          box.padding = 0.25,
          point.padding = 0.12,
          xlim = x_bounds,
          min.segment.length = Inf,
          max.overlaps = Inf,
          force = 1.1,
          seed = seed,
          show.legend = FALSE
        )
    )
  }

  if (identical(style, "halo")) {
    labels$.vp_label_colour <- .vp_label_colours(labels, spec)
    return(
      p +
        ggrepel::geom_text_repel(
          data = labels,
          ggplot2::aes(
            label = .vp_label,
            colour = I(.vp_label_colour)
          ),
          size = label_size,
          bg.color = "#FFFFFF",
          bg.r = 0.13,
          box.padding = 0.28,
          point.padding = 0.13,
          xlim = x_bounds,
          min.segment.length = Inf,
          max.overlaps = Inf,
          force = 1.25,
          seed = seed,
          show.legend = FALSE
        )
    )
  }

  if (identical(style, "box")) {
    return(
      p +
        ggrepel::geom_label_repel(
          data = labels,
          ggplot2::aes(label = .vp_label, fill = .vp_status),
          colour = "#27313D",
          label.size = 0,
          label.r = grid::unit(0.12, "lines"),
          size = label_size,
          box.padding = 0.4,
          point.padding = 0.18,
          xlim = x_bounds,
          segment.colour = "#98A2B3",
          segment.size = 0.3,
          min.segment.length = 0,
          max.overlaps = Inf,
          force = 1.55,
          seed = seed,
          show.legend = FALSE
        )
    )
  }

  curved <- identical(style, "curve")
  p +
    ggrepel::geom_text_repel(
      data = labels,
      ggplot2::aes(label = .vp_label),
      colour = "#27313D",
      size = label_size,
      nudge_x = if (curved) {
        ifelse(labels$.vp_display_log2fc < 0, -0.55, 0.55)
      } else {
        0
      },
      nudge_y = if (curved) 0.45 else 0,
      box.padding = 0.28,
      point.padding = if (curved) 0.3 else 0.16,
      xlim = x_bounds,
      segment.colour = "#98A2B3",
      segment.size = 0.3,
      segment.curvature = if (curved) 0.38 else 0,
      segment.ncp = if (curved) 5 else 1,
      segment.angle = if (curved) 70 else 25,
      segment.square = !curved,
      min.segment.length = 0,
      max.overlaps = Inf,
      force = if (curved) 1.35 else 1.25,
      seed = seed,
      show.legend = FALSE
    )
}

.vp_top_flag_layout <- function(d, labels) {
  if (!nrow(labels)) {
    return(labels)
  }
  x_abs <- max(abs(d$.vp_display_log2fc), na.rm = TRUE)
  x_abs <- if (x_abs > 0) x_abs else 1
  y_max <- max(d$.vp_score, na.rm = TRUE)
  y_max <- if (y_max > 0) y_max else 1

  labels$.vp_side <- ifelse(labels$.vp_log2fc < 0, "left", "right")
  labels$.vp_flag_x <- labels$.vp_display_log2fc
  labels$.vp_flag_y <- labels$.vp_score + y_max * 0.115

  # Stagger nearby flags vertically while keeping their stems local and
  # deterministic. This prevents adjacent top-ranked genes from sharing the
  # same 45-degree text track when automatic label selection is used.
  x_near <- x_abs * 0.16
  y_clearance <- y_max * 0.2
  for (side in c("left", "right")) {
    side_rows <- which(labels$.vp_side == side)
    if (length(side_rows) < 2L) {
      next
    }
    side_rows <- side_rows[order(labels$.vp_flag_x[side_rows])]
    placed <- integer()
    for (row in side_rows) {
      if (length(placed)) {
        nearby <- placed[
          abs(labels$.vp_flag_x[row] - labels$.vp_flag_x[placed]) < x_near
        ]
        if (length(nearby)) {
          while (any(
            abs(labels$.vp_flag_y[row] - labels$.vp_flag_y[nearby]) <
              y_clearance
          )) {
            labels$.vp_flag_y[row] <- labels$.vp_flag_y[row] + y_clearance
          }
        }
      }
      placed <- c(placed, row)
    }
  }
  labels$.vp_flag_hjust <- ifelse(labels$.vp_side == "left", 0, 1)
  attr(labels, "flag_y_limit") <- max(y_max, labels$.vp_flag_y) * 1.08
  labels
}

.vp_add_top_flags <- function(p, d, labels, spec, label_size, point_size) {
  if (!nrow(labels)) {
    return(p)
  }
  layout <- .vp_top_flag_layout(d, labels)
  layout$.vp_label_colour <- .vp_label_colours(layout, spec)
  y_limit <- attr(layout, "flag_y_limit")

  p +
    ggplot2::geom_segment(
      data = layout,
      ggplot2::aes(
        x = .vp_display_log2fc,
        y = .vp_score,
        xend = .vp_flag_x,
        yend = .vp_flag_y
      ),
      colour = "#98A2B3",
      linewidth = 0.3,
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = layout,
      ggplot2::aes(fill = .vp_status),
      shape = 23,
      size = point_size * 2,
      stroke = 0.34,
      colour = "#344054",
      show.legend = FALSE
    ) +
    ggplot2::geom_text(
      data = layout,
      ggplot2::aes(
        x = .vp_flag_x,
        y = .vp_flag_y,
        label = .vp_label,
        colour = I(.vp_label_colour),
        hjust = .vp_flag_hjust
      ),
      angle = 45,
      vjust = 0.35,
      size = label_size,
      show.legend = FALSE
    ) +
    ggplot2::expand_limits(y = y_limit) +
    ggplot2::coord_cartesian(clip = "off")
}

.vp_numbered_caption <- function(labels, caption, per_line = NULL) {
  if (!nrow(labels)) {
    return(caption)
  }
  if (is.null(per_line)) {
    per_line <- if (nrow(labels) <= 4L) 2L else 4L
  }
  entries <- paste0(labels$.vp_number, "  ", labels$.vp_label)
  groups <- split(entries, ceiling(seq_along(entries) / per_line))
  key <- paste(
    "Key:",
    paste(vapply(groups, paste, character(1), collapse = "    "), collapse = "\n")
  )
  if (is.null(caption) || !nzchar(caption)) key else paste(caption, key, sep = "\n")
}

.vp_numbered_layout <- function(d, labels) {
  layout <- labels
  layout$.vp_number_x <- layout$.vp_display_log2fc
  layout$.vp_number_y <- layout$.vp_score
  if (nrow(layout) < 2L) {
    return(layout)
  }

  x_range <- range(d$.vp_display_log2fc, finite = TRUE)
  y_range <- range(d$.vp_score, finite = TRUE)
  x_span <- max(diff(x_range), .Machine$double.eps)
  y_span <- max(diff(y_range), .Machine$double.eps)
  x_clearance <- 0.04
  y_clearance <- 0.055
  offsets <- rbind(
    c(0, 0),
    c(0, -1), c(0, 1), c(-1, 0), c(1, 0),
    c(-1, -1), c(1, -1), c(-1, 1), c(1, 1),
    c(0, -2), c(0, 2), c(-2, 0), c(2, 0),
    c(-1, -2), c(1, -2), c(-1, 2), c(1, 2),
    c(-2, -1), c(2, -1), c(-2, 1), c(2, 1)
  )
  occupied <- matrix(numeric(0), ncol = 2L)

  for (index in seq_len(nrow(layout))) {
    origin <- c(
      (layout$.vp_display_log2fc[[index]] - x_range[[1]]) / x_span,
      (layout$.vp_score[[index]] - y_range[[1]]) / y_span
    )
    candidates <- sweep(
      offsets,
      2L,
      c(x_clearance * 1.08, y_clearance * 1.08),
      `*`
    )
    candidates <- sweep(candidates, 2L, origin, `+`)
    inside <- candidates[, 1] >= 0 & candidates[, 1] <= 1 &
      candidates[, 2] >= 0 & candidates[, 2] <= 1
    candidates <- candidates[inside, , drop = FALSE]

    chosen <- candidates[1L, , drop = FALSE]
    if (nrow(occupied)) {
      for (candidate_index in seq_len(nrow(candidates))) {
        candidate <- candidates[candidate_index, ]
        distance <- (
          (candidate[[1]] - occupied[, 1]) / x_clearance
        )^2 + (
          (candidate[[2]] - occupied[, 2]) / y_clearance
        )^2
        if (all(distance >= 1)) {
          chosen <- candidates[candidate_index, , drop = FALSE]
          break
        }
      }
    }

    occupied <- rbind(occupied, chosen)
    layout$.vp_number_x[[index]] <- x_range[[1]] + chosen[[1]] * x_span
    layout$.vp_number_y[[index]] <- y_range[[1]] + chosen[[2]] * y_span
  }

  attr(layout, "numbered_clearance") <- c(
    x = x_clearance,
    y = y_clearance
  )
  layout
}

.vp_add_numbered_labels <- function(p, labels, label_size, point_size) {
  if (!nrow(labels)) {
    return(p)
  }
  layout <- .vp_numbered_layout(p$data, labels)
  p +
    ggplot2::geom_segment(
      data = layout,
      ggplot2::aes(
        x = .vp_display_log2fc,
        y = .vp_score,
        xend = .vp_number_x,
        yend = .vp_number_y,
        colour = .vp_status
      ),
      linewidth = 0.3,
      alpha = 0.72,
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = layout,
      ggplot2::aes(
        x = .vp_number_x,
        y = .vp_number_y,
        colour = .vp_status
      ),
      shape = 21,
      fill = "white",
      size = point_size * 3.2,
      stroke = 0.75,
      show.legend = FALSE
    ) +
    ggplot2::geom_text(
      data = layout,
      ggplot2::aes(
        x = .vp_number_x,
        y = .vp_number_y,
        label = .vp_number
      ),
      colour = "#27313D",
      size = label_size,
      fontface = "bold",
      vjust = 0.5,
      show.legend = FALSE
    )
}

.vp_optional_text <- function(value, name) {
  if (is.null(value)) {
    return(NULL)
  }
  if (!is.character(value) || length(value) != 1L || is.na(value)) {
    stop("`", name, "` must be NULL or one character string.", call. = FALSE)
  }
  value
}

#' Draw a volcano plot from a focused visual template
#'
#' @param data A data frame containing fold changes, p-values, and labels.
#' @param log2fc,pvalue,label Column names supplied as strings.
#' @param template One of the names returned by [vp_templates()].
#' @param label_genes Optional character vector of labels to display. When
#'   supplied, it takes precedence over `top_n`. Use `character(0)` to suppress
#'   all gene labels explicitly.
#' @param top_n Number of automatically selected labels per direction when
#'   `label_genes = NULL`. Use `0` for no automatic labels.
#' @param fc_cutoff Absolute log2 fold-change threshold.
#' @param p_cutoff P-value threshold.
#' @param pvalue_label Text used inside the transformed y-axis label, such as
#'   `"P"`, `"FDR"`, or `"adjusted P"`.
#' @param palette Optional named colours matching the selected template's
#'   palette classes.
#' @param point_size,point_alpha,label_size Optional template-style overrides.
#' @param base_size Base typography size in points.
#' @param legend_position One of `"top"`, `"bottom"`, `"left"`, `"right"`, or
#'   `"none"`.
#' @param show_counts Include the selected template's class counts in the
#'   legend.
#' @param show_thresholds Draw fold-change and p-value threshold lines.
#' @param title,subtitle,caption Optional text. All default to `NULL`.
#' @param seed Reproducible seed passed to label-repulsion methods.
#' @param symmetric_limits Use matching negative and positive x-axis limits
#'   centred on zero.
#' @param fc_cap Optional finite maximum absolute displayed log2 fold change.
#'   It must be positive and at least `fc_cutoff`. Values beyond the cap are
#'   drawn at `-fc_cap` or `fc_cap` while threshold classification continues
#'   to use the original values.
#'
#' @return A `ggplot` object with resolved metadata available through
#'   [vp_resolved_spec()].
#' @export
vp_plot <- function(data,
                    log2fc,
                    pvalue,
                    label,
                    template = "nc_direct",
                    label_genes = NULL,
                    top_n = 5,
                    fc_cutoff = log2(1.5),
                    p_cutoff = 0.05,
                    pvalue_label = "P",
                    palette = NULL,
                    point_size = NULL,
                    point_alpha = NULL,
                    label_size = NULL,
                    base_size = 11.5,
                    legend_position = "top",
                    show_counts = FALSE,
                    show_thresholds = TRUE,
                    title = NULL,
                    subtitle = NULL,
                    caption = NULL,
                    seed = 2026,
                    symmetric_limits = TRUE,
                    fc_cap = NULL) {
  validation <- vp_validate(
    data = data,
    log2fc = log2fc,
    pvalue = pvalue,
    label = label,
    template = template,
    label_genes = label_genes,
    top_n = top_n,
    fc_cutoff = fc_cutoff,
    p_cutoff = p_cutoff,
    symmetric_limits = symmetric_limits,
    fc_cap = fc_cap
  )
  if (length(validation$blocking_errors)) {
    stop(paste(validation$blocking_errors, collapse = "\n"), call. = FALSE)
  }

  spec <- .vp_template_specs()[[template]]
  palette_id <- if (is.null(palette)) spec$palette_id else "custom"
  resolved_palette <- .vp_resolve_palette(palette, spec$palette)
  point_size <- if (is.null(point_size)) spec$point_size else
    .vp_scalar_number(point_size, "point_size", lower = 0, lower_open = TRUE)
  point_alpha <- if (is.null(point_alpha)) spec$point_alpha else
    .vp_scalar_number(point_alpha, "point_alpha", lower = 0, upper = 1, lower_open = TRUE)
  label_size <- if (is.null(label_size)) spec$label_size else
    .vp_scalar_number(label_size, "label_size", lower = 0, lower_open = TRUE)
  base_size <- .vp_scalar_number(base_size, "base_size", lower = 0, lower_open = TRUE)
  seed <- .vp_scalar_number(seed, "seed")
  if (seed != floor(seed) || seed < -.Machine$integer.max ||
      seed > .Machine$integer.max) {
    stop("`seed` must be one finite integer.", call. = FALSE)
  }

  if (!is.character(pvalue_label) || length(pvalue_label) != 1L ||
      is.na(pvalue_label) || !nzchar(pvalue_label)) {
    stop("`pvalue_label` must be one non-empty string.", call. = FALSE)
  }
  if (!is.character(legend_position) || length(legend_position) != 1L ||
      !legend_position %in% c("top", "bottom", "left", "right", "none")) {
    stop("`legend_position` must be top, bottom, left, right, or none.", call. = FALSE)
  }
  if (!is.logical(show_counts) || length(show_counts) != 1L || is.na(show_counts)) {
    stop("`show_counts` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(show_thresholds) || length(show_thresholds) != 1L ||
      is.na(show_thresholds)) {
    stop("`show_thresholds` must be TRUE or FALSE.", call. = FALSE)
  }
  title <- .vp_optional_text(title, "title")
  subtitle <- .vp_optional_text(subtitle, "subtitle")
  caption <- .vp_optional_text(caption, "caption")

  d <- .vp_prepare_data(
    data,
    log2fc,
    pvalue,
    label,
    fc_cutoff,
    p_cutoff,
    fc_cap
  )
  x_limits <- .vp_x_limits(d, symmetric_limits, fc_cutoff)
  labels <- .vp_select_labels(d, label_genes, top_n)
  if (identical(spec$label_style, "numbered") && nrow(labels)) {
    labels$.vp_number <- seq_len(nrow(labels))
    caption <- .vp_numbered_caption(labels, caption)
  }

  p <- .vp_base_plot(
    d = d,
    spec = spec,
    palette = resolved_palette,
    point_size = point_size,
    point_alpha = point_alpha,
    base_size = base_size,
    legend_position = legend_position,
    show_counts = show_counts,
    show_thresholds = show_thresholds,
    fc_cutoff = fc_cutoff,
    p_cutoff = p_cutoff,
    x_limits = x_limits,
    pvalue_label = pvalue_label,
    title = title,
    subtitle = subtitle,
    caption = caption
  )

  if (identical(spec$label_style, "top_flag")) {
    p <- .vp_add_top_flags(p, d, labels, spec, label_size, point_size)
  } else if (identical(spec$label_style, "numbered")) {
    p <- .vp_add_numbered_labels(p, labels, label_size, point_size)
  } else {
    p <- .vp_add_repel_labels(
      p,
      labels,
      spec,
      label_size,
      point_size,
      as.integer(seed)
    )
  }

  counts <- if (identical(spec$point_style, "threshold4")) {
    table(factor(d$.vp_gate, levels = names(resolved_palette)))
  } else {
    table(factor(d$.vp_status, levels = c("Down", "NS", "Up")))
  }
  capped_counts <- c(
    Negative = sum(d$.vp_fc_capped & d$.vp_log2fc < 0),
    Positive = sum(d$.vp_fc_capped & d$.vp_log2fc > 0)
  )
  attr(p, "volcanoplus_spec") <- list(
    template = template,
    family = spec$family,
    palette_id = palette_id,
    palette_role = spec$palette_role,
    mapping = c(log2fc = log2fc, pvalue = pvalue, label = label),
    transformation = paste0("-log10(", pvalue, ")"),
    thresholds = c(fc_cutoff = fc_cutoff, p_cutoff = p_cutoff),
    palette = resolved_palette,
    point_size = point_size,
    point_alpha = point_alpha,
    label_size = label_size,
    base_size = base_size,
    legend_position = legend_position,
    show_counts = show_counts,
    show_thresholds = show_thresholds,
    symmetric_limits = symmetric_limits,
    fc_cap = fc_cap,
    x_limits = x_limits,
    capped_counts = capped_counts,
    seed = as.integer(seed),
    n_rows = nrow(d),
    class_counts = counts,
    labels = labels$.vp_label,
    validation_warnings = validation$warnings,
    zero_pvalue_floor = attr(d, "zero_floor"),
    recommended_export = list(width = 4.6, height = 3.8, units = "in", dpi = 320)
  )
  p
}
