load_peac_data <- function(env) {
  tryCatch(
    utils::data("PEAC_minimal_load", package = "glmmSeq", envir = env),
    error = function(e) {
      load(file.path("..", "..", "data", "PEAC_minimal_load.rdata"), envir = env)
    }
  )
}

test_that("glmmSeq with method = 'glmmTMB' works with sizeFactors", {
  skip_if_not_installed("glmmTMB")

  load_peac_data(environment())

  counts <- round(tpm[1:2, ])
  sf <- rep(1.5, ncol(counts))
  sf[1] <- 2.0

  res <- glmmSeq(
    ~ Timepoint * EULAR_6m + (1 | PATID),
    countdata = counts,
    metadata = metadata,
    method = "glmmTMB",
    sizeFactors = sf,
    verbose = FALSE
  )

  expect_s4_class(res, "GlmmSeq")
  expect_false("offset" %in% colnames(res@modelData))
  expect_equal(ncol(res@predict), nrow(res@modelData) * 3 + 1)
  expect_true("RE_var" %in% colnames(res@predict))
  expect_true(all(is.finite(res@predict)))

  # Predictions at default offset = 0 should match exp(designMatrix %*% fixef)
  dm <- res@info$designMatrix
  expected_y <- exp(drop(dm %*% res@stats$coef[1, ]))
  expect_equal(
    unname(res@predict[1, seq_len(nrow(res@modelData))]),
    unname(expected_y),
    tolerance = 1e-6
  )

  refit <- suppressWarnings(glmmRefit(res, rownames(counts)[1]))
  expect_equal(
    unname(res@predict[1, "RE_var"]),
    unname(lme4::VarCorr(refit)$cond[[1]][1, 1]),
    tolerance = 1e-6
  )

  # Custom modelData without offset or id column should also succeed
  md_custom <- expand.grid(
    Timepoint = sort(unique(metadata$Timepoint)),
    EULAR_6m = levels(metadata$EULAR_6m)
  )
  res_custom <- glmmSeq(
    ~ Timepoint * EULAR_6m + (1 | PATID),
    countdata = counts,
    metadata = metadata,
    modelData = md_custom,
    method = "glmmTMB",
    sizeFactors = sf,
    verbose = FALSE
  )
  expect_s4_class(res_custom, "GlmmSeq")
  expect_equal(
    unname(res_custom@predict[, seq_len(nrow(md_custom))]),
    unname(res@predict[, seq_len(nrow(res@modelData))]),
    tolerance = 1e-6
  )

  # Explicit offset column in modelData should be respected
  md_offset <- md_custom
  md_offset$offset <- log(2)
  res_offset <- glmmSeq(
    ~ Timepoint * EULAR_6m + (1 | PATID),
    countdata = counts,
    metadata = metadata,
    modelData = md_offset,
    method = "glmmTMB",
    sizeFactors = sf,
    verbose = FALSE
  )
  expect_equal(
    unname(res_offset@predict[, seq_len(nrow(md_offset))]),
    unname(res_custom@predict[, seq_len(nrow(md_custom))]) * 2,
    tolerance = 1e-6
  )
})

test_that("glmmSeq with method = 'glmmTMB' works without sizeFactors", {
  skip_if_not_installed("glmmTMB")

  load_peac_data(environment())

  counts <- round(tpm[1:2, ])
  res <- glmmSeq(
    ~ Timepoint * EULAR_6m + (1 | PATID),
    countdata = counts,
    metadata = metadata,
    method = "glmmTMB",
    verbose = FALSE
  )

  expect_s4_class(res, "GlmmSeq")
  expect_equal(ncol(res@predict), nrow(res@modelData) * 3 + 1)
  expect_true("RE_var" %in% colnames(res@predict))
  expect_true(all(is.finite(res@predict)))
})
