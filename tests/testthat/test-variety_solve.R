fake_fit <- function(draws_df) {
  list(
    draws = function(format = "draws_df", inc_warmup = FALSE) {
      draws_df
    }
  )
}

test_that("variety_solve validates input class and dimensionality", {
  expect_error(
    variety_solve(123),
    "`polylist` must be an mpoly or mpolyList object."
  )

  expect_error(
    variety_solve(mp(c("x", "y", "x + y")), n = 10),
    "not zero-dimensional"
  )
})

test_that("variety_solve returns rounded posterior means using rvnorm samples", {
  p <- mp("x")
  fake_df <- data.frame(x = c(0.11, 0.09, 0.10), lp__ = c(0, 0, 0))

  testthat::local_mocked_bindings(
    rvnorm = function(...) fake_fit(fake_df),
    .package = "vnorm"
  )

  out <- variety_solve(p, n = 3, sig_digit = 2)

  expect_type(out, "double")
  expect_named(out, "x")
  expect_equal(unname(out), 0.1)
})

test_that("variety_solve treats a single mpoly as one equation", {
  p <- mp("x^2 - 1")
  fake_df <- data.frame(x = c(1.01, 0.99, 1.00), lp__ = c(0, 0, 0))

  testthat::local_mocked_bindings(
    rvnorm = function(...) fake_fit(fake_df),
    .package = "vnorm"
  )

  out <- variety_solve(p, n = 3, sig_digit = 2)

  expect_type(out, "double")
  expect_named(out, "x")
  expect_equal(unname(out), 1)
})

test_that("variety_solve honors vars when extracting draw columns", {
  p <- mp(c("x - 1", "y + 2"))
  fake_df <- data.frame(
    x = c(1.001, 0.999),
    y = c(-2.001, -1.999),
    lp__ = c(0, 0)
  )

  testthat::local_mocked_bindings(
    rvnorm = function(...) fake_fit(fake_df),
    .package = "vnorm"
  )

  out <- variety_solve(p, n = 2, sig_digit = 2, vars = c("y", "x"))

  expect_named(out, c("y", "x"))
  expect_equal(unname(out), c(-2, 1))
})

test_that("variety_solve can return both stanfit and results", {
  p <- mp("x")
  fake_df <- data.frame(x = c(1.01, 0.99), lp__ = c(0, 0))
  fake_fit <- fake_fit(fake_df)

  testthat::local_mocked_bindings(
    rvnorm = function(...) fake_fit,
    .package = "vnorm"
  )

  out <- variety_solve(p, n = 2, sig_digit = 2, stanfit = TRUE)

  expect_true(is.list(out))
  expect_true(all(c("stanfit", "results") %in% names(out)))
  expect_identical(out$stanfit, fake_fit)
  expect_equal(unname(out$results), 1.0)
})

test_that("variety_solve mpolyList returns correct posterior means", {
  p <- mp(c("x - 1", "y + 2"))
  fake_df <- data.frame(
    x = c(1.001, 0.999, 1.000),
    y = c(-2.001, -1.999, -2.000),
    lp__ = c(0, 0, 0)
  )

  testthat::local_mocked_bindings(
    rvnorm = function(...) fake_fit(fake_df),
    .package = "vnorm"
  )

  out <- variety_solve(p, n = 3, sig_digit = 2)
  expect_type(out, "double")
  expect_named(out, c("x", "y"))
  expect_equal(unname(out), c(1, -2))
})

test_that("variety_solve stanfit=TRUE with mpolyList returns list", {
  p <- mp(c("x - 1", "y + 2"))
  fake_df <- data.frame(
    x = c(1.01, 0.99), y = c(-2.01, -1.99), lp__ = c(0, 0)
  )
  fake_fit <- fake_fit(fake_df)

  testthat::local_mocked_bindings(
    rvnorm = function(...) fake_fit,
    .package = "vnorm"
  )

  out <- variety_solve(p, n = 2, sig_digit = 2, stanfit = TRUE)
  expect_true(is.list(out))
  expect_true(all(c("stanfit", "results") %in% names(out)))
  expect_identical(out$stanfit, fake_fit)
  expect_named(out$results, c("x", "y"))
})

test_that("variety_solve sig_digit parameter controls rounding", {
  p <- mp("x")
  fake_df <- data.frame(x = c(0.12345, 0.12355), lp__ = c(0, 0))

  testthat::local_mocked_bindings(
    rvnorm = function(...) fake_fit(fake_df),
    .package = "vnorm"
  )

  out_2 <- variety_solve(p, n = 2, sig_digit = 2)
  out_4 <- variety_solve(p, n = 2, sig_digit = 4)
  expect_equal(unname(out_2), 0.12)
  expect_equal(unname(out_4), 0.1235)
})

test_that("variety_solve can average a subset of the variables", {
  # the zero-dimensionality check must count the system's variables, not the
  # variables requested for averaging
  p <- mp(c("x^2 - y", "x^2 + y"))
  fake_df <- data.frame(
    x = c(0.001, -0.001), y = c(0.002, -0.002), lp__ = c(0, 0)
  )

  testthat::local_mocked_bindings(
    rvnorm = function(...) fake_fit(fake_df),
    .package = "vnorm"
  )

  out <- variety_solve(p, n = 2, sig_digit = 2, vars = "x")
  expect_named(out, "x")
  expect_equal(unname(out), 0)
})

test_that("variety_solve reads variables the program renames", {
  # the program's g and ndg are not the variables of those names
  for (v in c("g", "ndg", "data")) {
    fake_df <- data.frame(
      v = c(0.99, 1.01), g = c(-0.01, 0.01), ndg = c(2, 2), lp__ = c(0, 0)
    )
    names(fake_df)[1] <- paste0(v, "_v")
    testthat::local_mocked_bindings(
      rvnorm = function(...) fake_fit(fake_df),
      .package = "vnorm"
    )
    out <- variety_solve(mp(paste(v, "- 1")), n = 2, sig_digit = 2)
    expect_named(out, v)
    expect_equal(unname(out), 1)
  }
})

test_that("variety_solve solves with stanli", {
  if (!stanli::stanli_available()) skip("stanli's runtime is not available")
  out <- variety_solve(mp(c("x + y - 3", "x - y - 1")), n = 4000, sd = 0.01, sig_digit = 2, seed = 1)
  expect_equal(out, c(x = 2, y = 1), tolerance = 0.01)
})
