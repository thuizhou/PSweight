test_that("SumStat returns fitted glm object in ps.fitObjects for binary treatment", {
  if (!exists("psdata")) {
    data("psdata", package = "PSweight", envir = environment())
  }
  psdata_bin <- psdata[psdata$trt %in% c(1, 2), ]
  ps_formula <- trt ~ cov1 + cov2 + cov3 + cov4 + cov5 + cov6

  res <- SumStat(ps.formula = ps_formula, data = psdata_bin, method = "glm")

  expect_false(is.null(res$ps.fitObjects))
  expect_s3_class(res$ps.fitObjects, "glm")
  expect_equal(unname(fitted(res$ps.fitObjects)), unname(res$propensity[, 2]))
})

test_that("SumStat returns fitted multinom object in ps.fitObjects for multiple treatments", {
  if (!exists("psdata")) {
    data("psdata", package = "PSweight", envir = environment())
  }
  ps_formula <- trt ~ cov1 + cov2 + cov3 + cov4 + cov5 + cov6

  res <- SumStat(ps.formula = ps_formula, data = psdata, method = "glm")

  expect_false(is.null(res$ps.fitObjects))
  expect_s3_class(res$ps.fitObjects, "multinom")
  expect_equal(unname(fitted(res$ps.fitObjects)), unname(res$propensity))
})

test_that("SumStat returns ps.fitObjects fitted on trimmed data when delta > 0", {
  if (!exists("psdata")) {
    data("psdata", package = "PSweight", envir = environment())
  }
  ps_formula <- trt ~ cov1 + cov2 + cov3 + cov4 + cov5 + cov6

  res <- SumStat(ps.formula = ps_formula, data = psdata, delta = 0.05, method = "glm")

  expect_false(is.null(res$ps.fitObjects))
  expect_s3_class(res$ps.fitObjects, "multinom")
  expect_equal(nrow(res$ps.fitObjects$fitted.values), nrow(res$propensity))
})

test_that("SumStat returns NULL ps.fitObjects when ps.estimate is user-supplied", {
  if (!exists("psdata")) {
    data("psdata", package = "PSweight", envir = environment())
  }
  ps_est <- matrix(1 / 3, nrow = nrow(psdata), ncol = 3)
  colnames(ps_est) <- c("1", "2", "3")

  res <- SumStat(
    zname = "trt",
    xname = c("cov1", "cov2"),
    data = psdata,
    ps.estimate = ps_est
  )

  expect_null(res$ps.fitObjects)
})
