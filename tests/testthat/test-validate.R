test_that("valid input returns a structured result", {
  result <- vp_validate(
    test_data,
    log2fc = "log2FC",
    pvalue = "pvalue",
    label = "gene"
  )
  expect_s3_class(result, "volcanoplus_validation")
  expect_length(result$blocking_errors, 0L)
  expect_identical(result$profile_id, "differential_expression")
})

test_that("validation catches mapping and data errors before plotting", {
  expect_true(length(vp_validate(
    test_data,
    log2fc = "missing",
    pvalue = "pvalue",
    label = "gene"
  )$blocking_errors) > 0)

  bad_p <- test_data
  bad_p$pvalue <- 2
  expect_match(
    vp_validate(bad_p, "log2FC", "pvalue", "gene")$blocking_errors,
    "No finite rows",
    all = FALSE
  )

  result <- vp_validate(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    p_cutoff = 2,
    fc_cutoff = -1,
    top_n = -1
  )
  expect_length(result$blocking_errors, 3L)
})

test_that("duplicate and missing requested labels produce actionable warnings", {
  duplicated_data <- rbind(test_data, test_data[201, , drop = FALSE])
  duplicated_data$pvalue[nrow(duplicated_data)] <- 1e-08
  result <- vp_validate(
    duplicated_data,
    "log2FC",
    "pvalue",
    "gene",
    label_genes = c("GENE201", "NOT_PRESENT")
  )
  expect_true(any(grepl("Duplicate labels", result$warnings)))
  expect_true(any(grepl("Requested label", result$warnings)))
})

test_that("axis display controls are validated and resolved", {
  valid <- vp_validate(
    test_data,
    "log2FC",
    "pvalue",
    "gene",
    symmetric_limits = FALSE,
    fc_cap = 2
  )
  expect_length(valid$blocking_errors, 0L)
  expect_false(valid$resolved_options$symmetric_limits)
  expect_equal(valid$resolved_options$fc_cap, 2)
  expect_true(any(grepl("signed cap at 2", valid$transformations)))

  expect_match(
    vp_validate(
      test_data,
      "log2FC",
      "pvalue",
      "gene",
      symmetric_limits = 1
    )$blocking_errors,
    "symmetric_limits",
    all = FALSE
  )
  expect_match(
    vp_validate(
      test_data,
      "log2FC",
      "pvalue",
      "gene",
      fc_cap = 0
    )$blocking_errors,
    "positive finite",
    all = FALSE
  )
  expect_match(
    vp_validate(
      test_data,
      "log2FC",
      "pvalue",
      "gene",
      fc_cap = 0.5
    )$blocking_errors,
    "greater than or equal",
    all = FALSE
  )
})
