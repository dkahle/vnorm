test_that("min_stanli_version is DESCRIPTION's", {
  suggests <- utils::packageDescription("vnorm")$Suggests
  expect_match(suggests, paste0("stanli (>= ", min_stanli_version, ")"), fixed = TRUE)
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

test_that("install_stanli() installs from R-universe and the usual repositories", {
  calls <- list()
  version <- NULL
  testthat::local_mocked_bindings(
    stanli_version = function(lib = NULL) version,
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
    install.packages = function(...) warning("installation of package had non-zero exit status")
  )
  expect_error(suppressWarnings(install_stanli()), "was not installed")
})
