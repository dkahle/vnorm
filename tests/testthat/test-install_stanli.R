test_that("the oldest versions are DESCRIPTION's", {
  suggests <- utils::packageDescription("vnorm")$Suggests
  expect_match(suggests, paste0("stanli (>= ", min_stanli_version, ")"), fixed = TRUE)
  expect_match(suggests, paste0("QuickJSR (>= ", min_quickjsr_version, ")"), fixed = TRUE)
})

test_that("rvnorm() without stanli says how to get it", {
  testthat::local_mocked_bindings(stanli_version = function(lib = NULL) NULL)
  p <- mp("x^2 + y^2 - 1")
  expect_error(rvnorm(10, p, sd = 0.1), "not installed. Run `install_stanli()`", fixed = TRUE)
  expect_error(rvnorm(10, p, sd = 0.1, noise = "domain"), "install_stanli()", fixed = TRUE)
  expect_error(variety_solve(mp("x - 1"), n = 10), "install_stanli()", fixed = TRUE)

  # what needs no Stan works
  expect_match(rvnorm(10, p, sd = 0.1, code_only = TRUE), "real dgx = 2*x;", fixed = TRUE)
  withr::with_seed(1, {
    expect_equal(nrow(rvnorm(10, p, sd = 0.1, rejection = TRUE)), 10)
    expect_equal(nrow(rvnorm(10, p, sd = 0.1, rejection = TRUE, noise = "none")), 10)
  })
})

test_that("rvnorm() with an old stanli says to update it", {
  testthat::local_mocked_bindings(
    stanli_version = function(lib = NULL) package_version("0.1.0")
  )
  expect_error(
    rvnorm(10, mp("x"), sd = 0.1), "0.1.0 is installed. Run `install_stanli()` to update it",
    fixed = TRUE
  )
})

test_that("rvnorm() stops before an old QuickJSR can crash R", {
  v8 <- NULL
  quickjsr <- package_version("1.10.0")
  testthat::local_mocked_bindings(
    stanli_version = function(lib = NULL) package_version(min_stanli_version),
    quickjsr_version = function(lib = NULL) quickjsr,
    v8_version = function(lib = NULL) v8
  )
  expect_false(has_stan_compiler())
  expect_error(
    rvnorm(10, mp("x"), sd = 0.1),
    "1.10.0 is installed, and old versions can crash R. Run `install_stanli()`", fixed = TRUE
  )
  quickjsr <- NULL
  expect_error(rvnorm(10, mp("x"), sd = 0.1), "which is not installed. Run", fixed = TRUE)

  # stanli does not use QuickJSR when it has V8
  quickjsr <- package_version("1.10.0")
  v8 <- package_version("8.2.0")
  expect_true(has_stan_compiler())
  v8 <- NULL
  quickjsr <- package_version(min_quickjsr_version)
  expect_true(has_stan_compiler())
})

test_that("install_stanli() updates a QuickJSR that is too old", {
  installed <- list(stanli = NULL, QuickJSR = package_version("1.10.0"))
  calls <- list()
  works <- TRUE
  testthat::local_mocked_bindings(
    stanli_version = function(lib = NULL) installed$stanli,
    quickjsr_version = function(lib = NULL) installed$QuickJSR,
    install.packages = function(pkgs, ...) {
      calls[[length(calls) + 1L]] <<- pkgs
      if ("stanli" %in% pkgs) installed$stanli <<- package_version(min_stanli_version)
      if ("QuickJSR" %in% pkgs && works) {
        installed$QuickJSR <<- package_version(min_quickjsr_version)
      }
    }
  )
  suppressMessages(install_stanli())
  # stanli alone is recent enough
  installed$QuickJSR <- package_version("1.10.0")
  suppressMessages(install_stanli())
  expect_identical(calls, list(c("stanli", "QuickJSR"), "QuickJSR"))
  expect_message(install_stanli(), "already installed")
  expect_length(calls, 2L)

  installed$QuickJSR <- package_version("1.10.0")
  works <- FALSE
  expect_error(suppressMessages(install_stanli()), "QuickJSR 1.11.0 or later was not installed")
})

test_that("install_stanli() installs from R-universe and the usual repositories", {
  calls <- list()
  version <- NULL
  testthat::local_mocked_bindings(
    stanli_version = function(lib = NULL) version,
    quickjsr_version = function(lib = NULL) package_version(min_quickjsr_version),
    install.packages = function(pkgs, repos, ...) {
      calls[[length(calls) + 1L]] <<- list(pkgs = pkgs, repos = repos, ...)
      version <<- package_version(min_stanli_version)
    }
  )
  # R leaves the CRAN mirror unset by default
  withr::local_options(repos = c(CRAN = "@CRAN@"))
  expect_true(suppressMessages(install_stanli(quiet = TRUE)))
  expect_identical(calls, list(list(
    pkgs = "stanli",
    repos = c(
      stanli = "https://seantalts.r-universe.dev", CRAN = "https://cloud.r-project.org"
    ),
    quiet = TRUE
  )))

  # installed already
  expect_message(install_stanli(), "already installed")
  expect_length(calls, 1L)
  withr::local_options(repos = c(CRAN = "https://example.org", extra = "https://example.com"))
  suppressMessages(install_stanli(force = TRUE))
  expect_length(calls, 2L)
  expect_identical(
    calls[[2]]$repos,
    c(
      stanli = "https://seantalts.r-universe.dev", CRAN = "https://example.org",
      extra = "https://example.com"
    )
  )

  expect_error(install_stanli(force = NA), "must be TRUE or FALSE")
})

test_that("install_stanli() stops when install.packages() fails", {
  # which only warns
  testthat::local_mocked_bindings(
    stanli_version = function(lib = NULL) NULL,
    quickjsr_version = function(lib = NULL) package_version(min_quickjsr_version),
    install.packages = function(...) warning("installation of package had non-zero exit status")
  )
  expect_error(suppressWarnings(install_stanli()), "stanli 0.47.0 or later was not installed")
})
