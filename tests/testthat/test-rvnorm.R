skip_if_no_stanli <- function() {
  if (!stanli::stanli_available()) skip("stanli's runtime is not available")
}

fake_fit <- function(draws_df) {
  structure(
    list(draws = function(format = "draws_df", inc_warmup = FALSE) draws_df),
    class = "stanli_cstanfit"
  )
}

fake_model <- function(draws_df, capture = NULL) {
  fit <- fake_fit(draws_df)
  list(
    sample = function(...) {
      if (!is.null(capture)) capture$args <- list(...)
      fit
    }
  )
}

test_that("rvnorm() respects RNG seeds", {
  skip_if_no_stanli()
  set.seed(123)
  samps1 <- rvnorm(
    250, mp("x^2 + y^2 -1"), sd = 0.1, chains = 1, cores = 1
  )
  set.seed(123)
  samps2 <- rvnorm(
    250, mp("x^2 + y^2 -1"), sd = 0.1, chains = 1, cores = 1
  )
  expect_equal(samps1, samps2)
})

test_that("rvnorm() has stated output", {
  skip_if_no_stanli()
  samps1 <- rvnorm(
    250, mp("x^2 + y^2 -1"), sd = 0.1, chains = 1, cores = 1
  )
  expect_true(is.data.frame(samps1))
  samps2 <- rvnorm(
    250,
    mp("x^2 + y^2 -1"),
    sd = 0.1,
    output = "tibble",
    chains = 1,
    cores = 1
  )
  expect_true(tibble::is_tibble(samps2))
  samps3 <- rvnorm(
    250,
    mp("x^2 + y^2 -1"),
    sd = 0.1,
    output = "stanfit",
    chains = 1,
    cores = 1
  )
  expect_s3_class(samps3, "stanli_cstanfit")
})

test_that("rvnorm(): code_only = TRUE works", {
  skip_on_cran()
  stan_code <- rvnorm(
    1000, mp("x^2 + y^2 -1"), sd = 0.1, w = 5, code_only = TRUE
  )
  expected_result <- "data {
  real<lower=0> si;
}

parameters {
  real<lower=-5,upper=5> x;
  real<lower=-5,upper=5> y;
}

transformed parameters {
  real g = x^2+y^2-1;
  real dgx = 2*x;
  real dgy = 2*y;
  real ndg = sqrt(dgx^2+dgy^2);
}

model {
  target += normal_lpdf(0.00 | g/ndg, si);
}"
  expect_equal(stan_code, expected_result)
})

test_that("rvnorm(): generated code with large or long coefficients compiles", {
  skip_if_no_stanli()
  for (p in list(
    mp("x^4 + y^4 - 3000000000"),
    mp("x^4 + y^4") - 123456789012345.67,
    mp("x^4 + y^4") - 1e-20 / 3
  )) {
    stan_code <- rvnorm(10, p, sd = 0.1, code_only = TRUE)
    expect_true(stanli::stanli_check_syntax(stan_code))
  }
})

test_that("rvnorm() generated code and pdvnorm() agree at full precision", {
  skip_if_no_stanli()
  # lp__ of the generated program is normal_lpdf(0 | g/ndg, si), which is
  # exactly pdvnorm(log = TRUE) when both use the same (unrounded) polynomial
  p <- mp("x - 1.23456789012345")
  samps <- rvnorm(
    200, p, sd = 1e-3, output = "tibble",
    chains = 1, cores = 1, seed = 1
  )
  lp <- pdvnorm(samps$x, p, sd = 1e-3, log = TRUE)
  expect_lt(max(abs(samps$lp__ - lp)), 1e-8)
})

test_that(
  paste0(
    "rvnorm() correctly replaces variables in Stan output ",
    "if poly has non-standard vars"
  ),
  {
  skip_if_no_stanli()
  poly <- mp("a^2 + b^2 - 1")
  result <- rvnorm(
    n = 10, poly = poly, sd = 0.05, chains = 1, cores = 1
  )
  expect_true(all(mpoly::vars(poly) %in% colnames(result)))
  }
)

test_that("rvnorm() errors for invalid poly input", {
  expect_error(
    rvnorm(n = 10, poly = 123, sd = 0.05),
    "`poly` should be either a character vector, mpoly, or mpolyList."
  )
})

test_that("rvnorm() rejection path returns samples without Stan", {
  set.seed(1)
  out <- rvnorm(
    n = 12,
    poly = mp("x^2 + y^2 - 1"),
    sd = 0.05,
    rejection = TRUE,
    output = "tibble",
    w = 1.25
  )

  expect_true(tibble::is_tibble(out))
  expect_equal(nrow(out), 12)
  expect_true(all(c("x", "y") %in% names(out)))
})

test_that("rvnorm() rejection path returns a data frame for simple output", {
  # matches the Stan path and the documented return value
  set.seed(1)
  out <- rvnorm(
    n = 12,
    poly = mp("x^2 + y^2 - 1"),
    sd = 0.05,
    rejection = TRUE,
    w = 1.25
  )

  expect_s3_class(out, "data.frame", exact = TRUE)
  expect_named(out, c("x", "y"))
  expect_equal(nrow(out), 12)
})

test_that("rvnorm() rejection path defaults to rejection_sampler()'s window", {
  # w = 1 clipped 18% of the unit circle's mass at sd = .05
  capture <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    rejection_sampler = function(...) {
      capture$args <- list(...)
      matrix(0, nrow = 2, ncol = 2, dimnames = list(NULL, c("x", "y")))
    },
    .package = "vnorm"
  )

  rvnorm(2, mp("x^2 + y^2 - 1"), sd = 0.05, rejection = TRUE)
  expect_equal(capture$args$w, 1.25)
})

test_that("rvnorm() rejection path validates sd shape", {
  expect_error(
    rvnorm(
      n = 10,
      poly = mp("x^2 + y^2 - 1"),
      sd = c(0.1, 0.2),
      rejection = TRUE
    ),
    "not supported yet for rejection sampler"
  )
})

test_that("rvnorm() code_only works for an mpolyList", {
  code <- rvnorm(
    n = 10,
    poly = mp(c("x^2 + y^2 - 1", "y")),
    sd = 0.05,
    code_only = TRUE,
    homo = FALSE
  )
  expect_type(code, "character")
  expect_true(length(code) == 1)
  expect_match(code, "target \\+=")
})

test_that("rvnorm_normalize_window() collapses the same symmetric box to a scalar", {
  expect_equal(
    rvnorm_normalize_window(c(-2, 2), c("x", "y")),
    list(value = 2, scalar = TRUE)
  )
  expect_equal(
    rvnorm_normalize_window(list(y = c(-2, 2), x = c(-2, 2)), c("x", "y")),
    list(value = 2, scalar = TRUE)
  )

  # boxes that differ, are asymmetric, or leave a variable unbounded do not
  expect_false(rvnorm_normalize_window(c(-1, 2), c("x", "y"))$scalar)
  expect_false(
    rvnorm_normalize_window(list(x = c(-2, 2), y = c(-1, 1)), c("x", "y"))$scalar
  )
  expect_false(rvnorm_normalize_window(list(x = c(-2, 2)), c("x", "y"))$scalar)
})

test_that("rvnorm() samples extra variables in `vars` with generated code", {
  draws_df <- data.frame(
    lp__ = c(-1, -2), x = c(0.1, 0.2), y = c(0.3, 0.4), z = c(0.5, 0.6),
    check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(poly, sd, n_eqs, w, homo, vars) {
      capture$vars <- vars
      "fake_stan_code"
    },
    cstan_model = function(...) fake_model(draws_df),
    .package = "vnorm"
  )

  out <- rvnorm(
    2, mp(c("x^2 + y^2 - 1", "x - y")), sd = 0.05, vars = c("z", "x", "y"),
    w = 2, chains = 1, cores = 1
  )
  expect_identical(capture$vars, c("x", "y", "z"))
  expect_named(out, c("x", "y", "z"))

  out <- rvnorm(
    2, mp("x^2 + y^2 - 1"), sd = 0.05, vars = c("x", "y", "z"),
    w = list(x = c(-2, 2), y = c(-2, 2), z = c(0, 1)), chains = 1, cores = 1
  )
  expect_named(out, c("x", "y", "z"))
})

test_that("rvnorm(rejection = TRUE) samples extra variables in `vars`", {
  set.seed(1)
  out <- rvnorm(
    50, mp("x^2 + y^2 - 1"), sd = 0.1, rejection = TRUE,
    vars = c("x", "y", "z"), w = 1.5
  )
  expect_named(out, c("x", "y", "z"))
  expect_true(all(abs(out$z) <= 1.5))
})

test_that("rvnorm() validates `vars`", {
  p <- mp("x^2 + y^2 - 1")
  expect_error(
    rvnorm(2, p, sd = 0.1, vars = "x", code_only = TRUE),
    "`vars` must include every variable of `poly`; it lacks y"
  )
  expect_error(
    rvnorm(2, p, sd = 0.1, rejection = TRUE, vars = "x"),
    "`vars` must include every variable of `poly`"
  )
  expect_error(
    rvnorm(2, p, sd = 0.1, vars = c("x", "x", "y"), code_only = TRUE),
    "unique variable names"
  )

  # the distribution is flat along variables poly does not involve
  expect_error(
    rvnorm(2, p, sd = 0.1, vars = c("x", "y", "z"), code_only = TRUE),
    "bound z with `w`"
  )
  expect_error(
    rvnorm(
      2, p, sd = 0.1, vars = c("x", "y", "z"), w = list(x = c(-2, 2)),
      code_only = TRUE
    ),
    "bound z with `w`"
  )
})

test_that("rvnorm() samples extra variables in `vars` with stanli", {
  skip_if_no_stanli()
  samps <- rvnorm(
    200, mp("x^2 - 1"), sd = 0.05, vars = c("x", "z"), w = 2,
    chains = 1, cores = 1, seed = 1
  )
  expect_named(samps, c("x", "z"))
  expect_lt(max(abs(abs(samps$x) - 1)), 0.5)
  expect_true(all(abs(samps$z) < 2))
  expect_gt(diff(range(samps$z)), 1)
})

test_that("rvnorm() validates Sigma dimensions before sampling", {
  expect_error(
    rvnorm(
      n = 10,
      poly = mp("x^2 + y^2 - 1"),
      sd = 0.05,
      Sigma = c(1, 2, 3),
      code_only = TRUE
    ),
    "single positive variance"
  )
})

test_that("rvnorm() computes refresh from n when verbose=TRUE and refresh is default", {
  draws_df <- data.frame(
    lp__ = seq_len(20),
    x = seq(0.1, 2.0, length.out = 20),
    y = seq(0.2, 2.1, length.out = 20),
    check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  rvnorm(
    n = 20,
    poly = mp(c("x^2 + y^2 - 1", "y")),
    sd = 0.05,
    verbose = TRUE,
    chains = 2,
    cores = 1
  )

  expect_true(is.numeric(capture$args$refresh))
  expect_gte(capture$args$refresh, 1)
})

test_that("rvnorm() preserves user-supplied refresh value", {
  draws_df <- data.frame(
    lp__ = seq_len(20),
    x = seq(0.1, 2.0, length.out = 20),
    y = seq(0.2, 2.1, length.out = 20),
    check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  rvnorm(
    n = 20,
    poly = mp(c("x^2 + y^2 - 1", "y")),
    sd = 0.05,
    refresh = 500,
    verbose = TRUE,
    chains = 2,
    cores = 1
  )

  expect_equal(capture$args$refresh, 500)
})

test_that("rvnorm() accepts character poly and narrows single-polynomial Sigma", {
  expect_type(
    rvnorm(
      n = 10,
      poly = "x^2 + y^2 - 1",
      sd = 0.05,
      code_only = TRUE
    ),
    "character"
  )

  expect_type(
    rvnorm(
      n = 10,
      poly = mp("x^2 + y^2 - 1"),
      Sigma = 0.25,
      code_only = TRUE
    ),
    "character"
  )

  expect_error(
    rvnorm(
      n = 10,
      poly = mp("x^2 + y^2 - 1"),
      sd = 0.05,
      Sigma = c(1, 2),
      code_only = TRUE
    ),
    "single positive variance"
  )

  expect_error(
    rvnorm(
      n = 10,
      poly = mp("x^2 + y^2 - 1"),
      sd = 0.05,
      Sigma = diag(c(1, 2)),
      code_only = TRUE
    ),
    "single positive variance"
  )
})

test_that("rvnorm() accepts mpolyList Sigma shapes in code_only mode", {
  expect_type(
    rvnorm(
      n = 10,
      poly = mp(c("x^2 + y^2 - 1", "y")),
      sd = 0.05,
      Sigma = c(1, 2),
      code_only = TRUE
    ),
    "character"
  )

  expect_type(
    rvnorm(
      n = 10,
      poly = mp(c("x^2 + y^2 - 1", "y")),
      sd = 0.05,
      Sigma = diag(c(1, 2)),
      code_only = TRUE
    ),
    "character"
  )
})

test_that("rvnorm() returns all draws when inc_warmup = TRUE", {
  warmup_df <- data.frame(
    lp__ = seq_len(6),
    x = seq(0.1, 0.6, length.out = 6),
    y = seq(0.2, 0.7, length.out = 6),
    check.names = FALSE
  )
  post_df <- data.frame(
    lp__ = seq_len(4),
    x = seq(0.7, 1.0, length.out = 4),
    y = seq(0.8, 1.1, length.out = 4),
    check.names = FALSE
  )
  combined_df <- rbind(warmup_df, post_df)

  warmup_fit <- list(
    draws = function(format = "draws_df", inc_warmup = FALSE) {
      if (inc_warmup) combined_df else post_df
    }
  )

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) list(sample = function(...) warmup_fit),
    .package = "vnorm"
  )

  out_with <- rvnorm(
    n = 4,
    poly = mp(c("x^2 + y^2 - 1", "y")),
    sd = 0.05,
    output = "tibble",
    inc_warmup = TRUE,
    chains = 1,
    cores = 1
  )
  expect_equal(nrow(out_with), nrow(combined_df))

  out_without <- rvnorm(
    n = 4,
    poly = mp(c("x^2 + y^2 - 1", "y")),
    sd = 0.05,
    output = "tibble",
    inc_warmup = FALSE,
    chains = 1,
    cores = 1
  )
  expect_equal(nrow(out_without), 4)
})

test_that("rvnorm() errors for non-positive n", {
  expect_error(rvnorm(n = 0, poly = mp("x"), sd = 0.1), "`n` must be a positive integer")
  expect_error(rvnorm(n = -5, poly = mp("x"), sd = 0.1), "`n` must be a positive integer")
})

test_that("rvnorm() errors for non-integer n", {
  expect_error(rvnorm(n = 2.5, poly = mp("x"), sd = 0.1), "`n` must be a positive integer")
  expect_error(rvnorm(n = "a", poly = mp("x"), sd = 0.1), "`n` must be a positive integer")
})

test_that("rvnorm() Sigma dimension mismatch with matrix", {
  expect_error(
    rvnorm(n = 10, poly = mp("x^2 + y^2 - 1"), sd = 0.05, Sigma = matrix(1:9, 3, 3)),
    "single positive variance"
  )
})

test_that("rvnorm() validates output, missing scale, chains, warmup, and thin", {
  expect_error(
    rvnorm(n = 2, poly = mp("x"), sd = 0.1, output = "bad", code_only = TRUE),
    "'arg' should be one of"
  )
  expect_error(
    rvnorm(n = 2, poly = mp("x"), code_only = TRUE),
    "`sd` must be supplied"
  )
  expect_error(
    rvnorm(n = 2, poly = mp("x"), sd = 0.1, chains = 0, code_only = TRUE),
    "`chains` must be a positive integer"
  )
  expect_error(
    rvnorm(n = 2, poly = mp("x"), sd = 0.1, warmup = -1, code_only = TRUE),
    "`warmup` must be a non-negative integer"
  )
  expect_error(
    rvnorm(n = 2, poly = mp("x"), sd = 0.1, thin = 0, code_only = TRUE),
    "`thin` must be a positive integer"
  )
})

test_that("rvnorm() seed parameter is forwarded to Stan sampler", {
  draws_df <- data.frame(
    lp__ = seq_len(4), x = seq(0.1, 0.4, length.out = 4),
    y = seq(0.2, 0.5, length.out = 4), check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  rvnorm(
    n = 4, poly = mp(c("x^2 + y^2 - 1", "y")), sd = 0.05,
    chains = 1, cores = 1, seed = 42
  )
  expect_equal(capture$args$seed, 42)
})

test_that("rvnorm() thin parameter is forwarded to Stan sampler", {
  draws_df <- data.frame(
    lp__ = seq_len(4), x = seq(0.1, 0.4, length.out = 4),
    y = seq(0.2, 0.5, length.out = 4), check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  rvnorm(
    n = 4, poly = mp(c("x^2 + y^2 - 1", "y")), sd = 0.05,
    chains = 1, cores = 1, thin = 2
  )
  expect_equal(capture$args$thin, 2)
  # n counts returned draws, so thinning by 2 doubles the iterations
  expect_equal(capture$args$iter_sampling, 8)
})

test_that("rvnorm() extra ... args are forwarded to Stan sampler", {
  draws_df <- data.frame(
    lp__ = seq_len(4), x = seq(0.1, 0.4, length.out = 4),
    y = seq(0.2, 0.5, length.out = 4), check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  rvnorm(
    n = 4, poly = mp(c("x^2 + y^2 - 1", "y")), sd = 0.05,
    chains = 1, cores = 1, init = 0.5
  )
  expect_equal(capture$args$init, 0.5)
})

test_that("rvnorm() forwards sampler control defaults and overrides", {
  draws_df <- data.frame(
    lp__ = seq_len(4), x = seq(0.1, 0.4, length.out = 4),
    y = seq(0.2, 0.5, length.out = 4), check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  rvnorm(
    n = 4, poly = mp(c("x^2 + y^2 - 1", "y")), sd = 0.05,
    chains = 1, cores = 1
  )
  expect_equal(capture$args$adapt_delta, .999)
  expect_equal(capture$args$max_treedepth, 20L)

  rvnorm(
    n = 4, poly = mp(c("x^2 + y^2 - 1", "y")), sd = 0.05,
    chains = 1, cores = 1,
    adapt_delta = .9, max_treedepth = 12
  )
  expect_equal(capture$args$adapt_delta, .9)
  expect_equal(capture$args$max_treedepth, 12L)
})

test_that("rvnorm() default warmup scales with per-chain draws", {
  draws_df <- data.frame(
    lp__ = seq_len(4), x = seq(0.1, 0.4, length.out = 4),
    y = seq(0.2, 0.5, length.out = 4), check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  rvnorm(
    n = 10000, poly = mp(c("x^2 + y^2 - 1", "y")), sd = 0.05,
    chains = 4, cores = 1
  )
  expect_equal(capture$args$iter_warmup, 1250)
})

test_that("rvnorm() show_messages parameter is forwarded", {
  draws_df <- data.frame(
    lp__ = seq_len(4), x = seq(0.1, 0.4, length.out = 4),
    y = seq(0.2, 0.5, length.out = 4), check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  rvnorm(
    n = 4, poly = mp(c("x^2 + y^2 - 1", "y")), sd = 0.05,
    chains = 1, cores = 1, show_messages = TRUE
  )
  expect_true(capture$args$show_messages)
})

test_that("rvnorm() handles character poly input through sampling path", {
  draws_df <- data.frame(
    lp__ = c(-1, -2), x = c(0.7, 0.8), y = c(0.7, 0.6), check.names = FALSE
  )

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df),
    .package = "vnorm"
  )

  out <- rvnorm(
    n = 2, poly = "x^2 + y^2 - 1", sd = 0.05,
    chains = 1, cores = 1
  )
  expect_true(is.data.frame(out))
  expect_equal(nrow(out), 2)
  expect_true(all(c("x", "y") %in% names(out)))
})

test_that("rvnorm() homo=FALSE through sampling path", {
  draws_df <- data.frame(
    lp__ = c(-1, -2), x = c(0.7, 0.8), y = c(0.7, 0.6), check.names = FALSE
  )

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df),
    .package = "vnorm"
  )

  out <- rvnorm(
    n = 2, poly = mp("x^2 + y^2 - 1"), sd = 0.05,
    homo = FALSE, chains = 1, cores = 1
  )
  expect_true(is.data.frame(out))
  expect_equal(nrow(out), 2)
})

test_that("rvnorm() rejects dependent equations before building Stan models", {
  # the homoskedastic programs solve with J, J*J', or J'*J, which are
  # singular everywhere for dependent equations: no chain could start
  draws_df <- data.frame(
    lp__ = c(-1, -2), x = c(0.1, 0.2), y = c(0.3, 0.4), z = c(0, 0),
    check.names = FALSE
  )
  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df),
    .package = "vnorm"
  )

  for (p in list(
    mp(c("x + y + z", "(x + y + z)^2")),
    mp(c("x + y", "2 x + 2 y")),
    mp(c("x + y", "2 x + 2 y", "x + y + 1"))
  )) {
    expect_error(
      rvnorm(2, p, sd = 0.1, chains = 1, cores = 1),
      "loses rank everywhere"
    )
  }

  # homo = FALSE never uses J
  out <- rvnorm(
    2, mp(c("x + y + z", "(x + y + z)^2")), sd = 0.1, homo = FALSE,
    chains = 1, cores = 1
  )
  expect_equal(nrow(out), 2)

  # badly scaled but independent: J = diag(100 x^99, 100 y^99) is tiny at the
  # old check's fixed points, and solve() refused the second one's J'J there
  for (p in list(
    mp(c("x^100 - 1", "y^100 - 1")),
    mp(c("0.000000001 x^2 - 1", "y^2 - 1", "0.000000001 x^2 + y^2 - 2"))
  )) {
    out <- rvnorm(2, p, sd = 0.1, chains = 1, cores = 1)
    expect_equal(nrow(out), 2)
  }

  # rescaled by 1e-20: elimination in doubles underflowed to 0 and refused
  # these independent equations
  vars <- paste0("x", 1:5)
  xs <- lapply(vars, mp)
  s <- Reduce(`+`, xs)
  q <- 1e-20 * structure(lapply(xs, function(x) s + 1e-8 * x), class = "mpolyList")
  draws5 <- data.frame(lp__ = c(-1, -2), matrix(0.1, 2, 5, dimnames = list(NULL, vars)))
  testthat::local_mocked_bindings(
    cstan_model = function(...) fake_model(draws5),
    .package = "vnorm"
  )
  out <- rvnorm(2, q, sd = 0.1, chains = 1, cores = 1)
  expect_equal(nrow(out), 2)
})

test_that("rvnorm() full non-diagonal Sigma passed to Stan data", {
  draws_df <- data.frame(
    lp__ = c(-1, -2), x = c(0.7, 0.8), y = c(0.7, 0.6), check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  S <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
  rvnorm(
    n = 2, poly = mp(c("x^2 + y^2 - 1", "y")), Sigma = S, sd = 0.05,
    chains = 1, cores = 1
  )
  si <- capture$args$data$si
  expect_true(is.matrix(si))
  expect_equal(si, S)
})

test_that("rvnorm() n < chains edge case sets iter_sampling to 1", {
  draws_df <- data.frame(
    lp__ = seq_len(4), x = seq(0.1, 0.4, length.out = 4),
    y = seq(0.2, 0.5, length.out = 4), check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  rvnorm(
    n = 1, poly = mp(c("x^2 + y^2 - 1", "y")), sd = 0.05,
    chains = 4, cores = 1
  )
  expect_equal(capture$args$iter_sampling, 1)
})

test_that("rvnorm() Sigma as diagonal vector is converted to matrix", {
  draws_df <- data.frame(
    lp__ = c(-1, -2), x = c(0.7, 0.8), y = c(0.7, 0.6), check.names = FALSE
  )
  capture <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "fake_stan_code",
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )

  rvnorm(
    n = 2, poly = mp(c("x^2 + y^2 - 1", "y")), sd = 0.05, Sigma = c(0.5, 0.5),
    chains = 1, cores = 1
  )
  si <- capture$args$data$si
  expect_true(is.matrix(si))
  expect_equal(si, diag(c(0.5, 0.5)))
})

test_that("rvnorm() heteroskedastic mpolyList Sigma uses equation dimension", {
  code <- rvnorm(
    n = 2,
    poly = mp(c("x", "y", "x + y")),
    sd = c(0.1, 0.2, 0.3),
    homo = FALSE,
    code_only = TRUE
  )
  expect_match(code, "cov_matrix\\[3\\] si")
  expect_match(code, "vector\\[3\\] g")
  expect_false(grepl("matrix[3,2] J", code, fixed = TRUE))

  expect_error(
    rvnorm(
      n = 2,
      poly = mp(c("x", "y", "x + y")),
      Sigma = diag(2),
      homo = FALSE,
      code_only = TRUE
    ),
    "number of polynomials"
  )
})

test_that("rvnorm() rejection path rejects Sigma explicitly", {
  expect_error(
    rvnorm(
      n = 2,
      poly = mp("x"),
      sd = 0.1,
      Sigma = 1,
      rejection = TRUE
    ),
    "supports `sd`, not `Sigma`"
  )
})

test_that("rvnorm() rejects constant polynomials", {
  expect_error(rvnorm(10, mp("3"), sd = .1), "at least one variable")
})

test_that("tibble output moves lp__ to the last column by name", {
  draws_df <- data.frame(
    lp__ = c(-1, -2), x = c(0.1, 0.2), y = c(0.3, 0.4), check.names = FALSE
  )

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "// stan code",
    cstan_model = function(...) fake_model(draws_df),
    .package = "vnorm"
  )

  out <- rvnorm(
    n = 2,
    poly = mp("x^2 + y^2 - 1"),
    sd = 0.05,
    output = "tibble",
    chains = 1,
    cores = 1
  )

  expect_equal(names(out), c("x", "y", "lp__"))
})

test_that("Stan-path output columns follow sorted variable order", {
  draws_df <- data.frame(
    lp__ = c(-1, -2), y = c(0.3, 0.4), x = c(0.1, 0.2), check.names = FALSE
  )

  testthat::local_mocked_bindings(
    create_stan_code = function(...) "// stan code",
    cstan_model = function(...) fake_model(draws_df),
    .package = "vnorm"
  )

  out_simple <- rvnorm(
    n = 2, poly = mp("y^2 - x"), sd = .1,
    chains = 1, cores = 1
  )
  expect_equal(names(out_simple), c("x", "y"))

  out_tbl <- rvnorm(
    n = 2, poly = mp("y^2 - x"), sd = .1, output = "tibble",
    chains = 1, cores = 1
  )
  expect_equal(names(out_tbl), c("x", "y", "lp__"))
})

test_that("rvnorm() warns that `pre_compiled` and `user_compiled` do nothing", {
  p <- mp("x^2 + y^2 - 1")
  code <- rvnorm(10, p, sd = 0.1, code_only = TRUE)
  expect_no_warning(rvnorm(10, p, sd = 0.1, code_only = TRUE))
  expect_warning(
    expect_identical(rvnorm(10, p, sd = 0.1, code_only = TRUE, pre_compiled = TRUE), code),
    "deprecated and ignored"
  )
  expect_warning(
    expect_identical(rvnorm(10, p, sd = 0.1, code_only = TRUE, user_compiled = TRUE), code),
    "deprecated and ignored"
  )
  expect_warning(compile_stan_code(p, custom_stan_code = TRUE), "deprecated and does nothing")
  expect_warning(remove_stan_files(), "deprecated and does nothing")
})

test_that("rvnorm() turns off reports for a negative refresh", {
  # CmdStan took refresh = -1; stanli stops at it
  capture <- new.env(parent = emptyenv())
  draws_df <- data.frame(lp__ = c(-1, -2), x = c(0.1, 0.2), check.names = FALSE)
  testthat::local_mocked_bindings(
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )
  rvnorm(2, mp("x"), sd = 0.1, refresh = -1, chains = 1, cores = 1)
  expect_identical(capture$args$refresh, 0L)
})

test_that("rvnorm() writes the same program for the same symmetric box", {
  p <- mp("x^2 + y^2 - 1")
  code <- rvnorm(10, p, sd = 0.1, w = 1.5, code_only = TRUE)
  expect_match(code, "real<lower=-1.5,upper=1.5> x;", fixed = TRUE)
  for (w in list(c(-1.5, 1.5), list(y = c(-1.5, 1.5), x = c(-1.5, 1.5)))) {
    expect_identical(rvnorm(10, p, sd = 0.1, w = w, code_only = TRUE), code)
  }

  # bounds on some variables leave the others unbounded
  code <- rvnorm(10, p, sd = 0.1, w = list(x = c(-1.5, 1)), code_only = TRUE)
  expect_match(code, "real<lower=-1.5,upper=1> x;", fixed = TRUE)
  expect_match(code, "real y;", fixed = TRUE)
})

test_that("rvnorm() samples an mpolyList of one polynomial as that polynomial", {
  # pdvnorm() treats such a list as its polynomial; rvnorm() failed on it
  p <- mp("x^2 + y^2 - 1")
  expect_identical(
    rvnorm(2, mpolyList(p), sd = 0.05, code_only = TRUE),
    rvnorm(2, p, sd = 0.05, code_only = TRUE)
  )
  expect_error(
    rvnorm(2, mpolyList(p), sd = c(0.05, 0.1), code_only = TRUE),
    "single positive numeric"
  )
})

test_that("rvnorm() passes the scale to stanli exactly", {
  # cmdstanr wrote data with 15 significant digits
  capture <- new.env(parent = emptyenv())
  draws_df <- data.frame(lp__ = c(-1, -2), x = c(0.1, 0.2), check.names = FALSE)
  testthat::local_mocked_bindings(
    cstan_model = function(...) fake_model(draws_df, capture = capture),
    .package = "vnorm"
  )
  rvnorm(2, mp("x"), sd = 1 / 3, chains = 1, cores = 1)
  expect_identical(capture$args$data, list(si = 1 / 3))
})

test_that("rvnorm() tibble output has variables, model quantities, then diagnostics", {
  skip_if_no_stanli()
  diag_cols <- c(".chain", ".iteration", ".draw", "lp__")
  out <- rvnorm(
    20, mp("b^2 + a^2 - 1"), sd = 0.05, output = "tibble", chains = 2, seed = 1
  )
  expect_named(out, c("a", "b", "g", "dga", "dgb", "ndg", diag_cols))
  expect_equal(out$g, out$a^2 + out$b^2 - 1)
  expect_equal(out$ndg, 2 * sqrt(out$a^2 + out$b^2))
  expect_identical(out$.chain, rep(1:2, each = 10))

  # homo = FALSE does not normalize
  out <- rvnorm(
    20, mp("x^2 - 1"), sd = 0.05, homo = FALSE, output = "tibble", chains = 2, seed = 1
  )
  expect_named(out, c("x", "g", "dgx", "ndg", diag_cols))
  expect_identical(out$ndg, rep(1, 20))
})

test_that("rvnorm() takes any variable names", {
  # g is a quantity of the program, and data a word Stan reserves
  skip_if_no_stanli()
  p <- mp("g^2 + 4 data^2 - 1")
  q <- mp("y^2 + 4 x^2 - 1")
  out <- rvnorm(200, p, sd = 0.05, output = "tibble", chains = 2, seed = 1)
  xy <- rvnorm(200, q, sd = 0.05, output = "tibble", chains = 2, seed = 1)
  expect_named(
    out, c("data", "g", "dgdata", "dgg", "ndg", ".chain", ".iteration", ".draw", "lp__")
  )
  # the variable g, not the program's g
  expect_identical(out$g, xy$y)
  expect_identical(out$data, xy$x)
  expect_identical(out$dgg, xy$dgy)
  expect_named(rvnorm(20, p, sd = 0.05, chains = 2, seed = 1), c("data", "g"))

  expect_message(
    fit <- rvnorm(20, p, sd = 0.05, output = "stanfit", chains = 2, seed = 1),
    "`data_v` for `data`, `g_v` for `g`"
  )
  expect_true(all(c("data_v", "g_v", "g") %in% dimnames(fit$draws())$variable))
  expect_no_message(
    rvnorm(20, q, sd = 0.05, output = "stanfit", chains = 2, seed = 1)
  )

  # bounds and per-variable scales follow the names
  code <- rvnorm(
    10, mp(c("g - 1", "J - 2")), sd = 0.1, w = list(g = c(0, 3)), code_only = TRUE
  )
  expect_match(code, "real<lower=0,upper=3> g_v;", fixed = TRUE)
  expect_match(code, "real J_v;", fixed = TRUE)
  expect_true(stanli::stanli_check_syntax(code))
})

test_that("rvnorm() draws follow the density of pdvnorm()", {
  skip_if_no_stanli()
  # lp__ is the program's log density at each draw
  expect_lp <- function(poly, sd, ...) {
    out <- rvnorm(200, poly, sd = sd, output = "tibble", chains = 2, seed = 1, ...)
    x <- as.matrix(out[, sort(mpoly::vars(poly))])
    lp <- pdvnorm(x, poly, sd = sd, log = TRUE, ...)
    expect_lt(max(abs(out$lp__ - lp)), 1e-8)
  }
  expect_lp(mp("x^2 + y^2 - 1"), 0.05)
  expect_lp(mp("x^2 + y^2 - 1"), 0.05, homo = FALSE)
  expect_lp(mp("(x^2 + y^2)^2 - 2 (x^2 - y^2)"), 0.05)
  expect_lp(mp(c("x^2 + y^2 - 1", "x - y")), 0.05)
  expect_lp(mp(c("x^2 + y^2 + z^2 - 1", "z")), 0.05)
  expect_lp(mp(c("x - 1", "y - 1", "x + y - 2")), 0.05)
})
