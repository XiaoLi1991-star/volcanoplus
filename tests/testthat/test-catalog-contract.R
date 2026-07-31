test_that("stable template IDs are exact and old volcanolabel-like IDs are gone", {
  expected <- c(
    "nc_direct",
    "classic_straight",
    "npg_halo",
    "nejm_curve",
    "jama_box",
    "okabe_safe",
    "top_flag",
    "numbered_key",
    "threshold_quartet",
    "priority_star"
  )
  expect_identical(vp_templates()$template, expected)
  expect_false(any(c("outside_elbow", "focus_ring") %in% vp_templates()$template))
  expect_equal(nrow(vp_palettes()), 31L)
  expect_equal(length(unique(vp_templates()$palette_id)), 10L)
  expect_true(all(vp_templates()$palette_role != ""))
})

test_that("formal arguments and capability metadata stay in parity", {
  capabilities <- vp_capabilities()
  expect_setequal(names(formals(vp_plot)), capabilities$parameters$parameter)
  expect_identical(formals(vp_plot)$top_n, 5)
  expect_identical(formals(vp_validate)$top_n, 5)
  expect_identical(formals(vp_plot)$base_size, 11.5)
  expect_true(formals(vp_plot)$symmetric_limits)
  expect_null(formals(vp_plot)$fc_cap)
  expect_true(formals(vp_validate)$symmetric_limits)
  expect_null(formals(vp_validate)$fc_cap)
  expect_identical(
    capabilities$parameters$default[capabilities$parameters$parameter == "top_n"],
    "5"
  )
  expect_identical(
    capabilities$parameters$default[capabilities$parameters$parameter == "base_size"],
    "11.5"
  )
  expect_identical(
    capabilities$parameters$default[
      capabilities$parameters$parameter == "symmetric_limits"
    ],
    "TRUE"
  )
  expect_identical(
    capabilities$parameters$default[capabilities$parameters$parameter == "fc_cap"],
    "NULL"
  )
  expect_identical(capabilities$output_formats, c("png", "pdf", "svg", "tiff"))
  expect_equal(capabilities$recommended_export$dpi, 320)
})

test_that("template point defaults are publication-visible", {
  specs <- .vp_template_specs()
  point_sizes <- vapply(specs, `[[`, numeric(1), "point_size")
  label_sizes <- vapply(specs, `[[`, numeric(1), "label_size")
  expect_true(all(point_sizes >= 1))
  expect_true(all(point_sizes <= 1.25))
  expect_true(all(label_sizes >= 2.45))
})

test_that("default typography keeps a three-role publication ladder", {
  plot_theme <- .vp_theme()
  expect_equal(plot_theme$axis.title$size, 12.5)
  expect_equal(plot_theme$plot.title$size, 12.5)
  expect_equal(plot_theme$legend.text$size, 10.5)
  expect_equal(plot_theme$axis.text$size, 9.5)
  expect_identical(plot_theme$plot.title$face, "plain")
})

test_that("coloured gene labels maintain print-safe contrast on white", {
  specs <- .vp_template_specs()
  coloured_label_templates <- c("nc_direct", "npg_halo", "top_flag")
  for (template_name in coloured_label_templates) {
    spec <- specs[[template_name]]
    palette <- spec$label_palette
    if (is.null(palette)) {
      palette <- spec$palette
    }
    contrast <- 1.05 / (.vp_relative_luminance(palette[c("Down", "Up")]) + 0.05)
    expect_true(all(contrast >= 4.5), info = template_name)
  }
})

test_that("input profiles and template contracts are complete", {
  profiles <- vp_input_profiles()
  expect_identical(profiles$profile_id, "differential_expression")

  contracts <- vp_template_contract()
  expect_identical(names(contracts), vp_templates()$template)
  expect_true(all(vapply(contracts, `[[`, character(1), "status") == "stable"))
  expect_true(all(vapply(contracts, `[[`, character(1), "label_fontface") == "plain"))
  expect_true(all(vapply(
    contracts,
    function(contract) "signed_log2fc_display_cap" %in%
      contract$allowed_transformations,
    logical(1)
  )))
  expect_identical(
    vapply(contracts, `[[`, character(1), "palette_id"),
    stats::setNames(vp_templates()$palette_id, vp_templates()$template)
  )
  expect_error(vp_template_contract("outside_elbow"), "must be NULL or one of")
})

test_that("template palettes are deterministic and valid", {
  first <- vp_palettes()
  second <- vp_palettes()
  expect_identical(first, second)
  expect_named(
    first,
    c(
      "template", "palette_id", "palette_role", "palette_note", "class",
      "colour", "relative_luminance", "platform_safe"
    )
  )
  expect_true(all(first$relative_luminance >= 0 & first$relative_luminance <= 1))
  expect_true(all(first$platform_safe))
  expect_true(all(vapply(first$colour, function(x) {
    !inherits(try(grDevices::col2rgb(x), silent = TRUE), "try-error")
  }, logical(1))))
})
