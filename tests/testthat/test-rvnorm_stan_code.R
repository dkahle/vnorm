test_that("create_stan_code builds single-polynomial Stan code", {
  p <- mp("x^2 + y^2 - 1")

  code_homo <- create_stan_code(p, sd = 0.1, n_eqs = 1L, homo = TRUE)
  code_hetero_w <- create_stan_code(p, sd = 0.1, n_eqs = 1L, w = 5, homo = FALSE)

  expect_type(code_homo, "character")
  expect_length(code_homo, 1)
  expect_match(code_homo, "normal_lpdf\\(")
  expect_match(code_homo, "real g =")
  expect_match(code_homo, "real ndg = sqrt\\(")

  expect_match(code_hetero_w, "real<lower=-5,upper=5> x;")
  expect_match(code_hetero_w, "real<lower=-5,upper=5> y;")
  expect_match(code_hetero_w, "real ndg = 1;")
})

test_that("create_stan_code supports named bounds for single-polynomial case", {
  p <- mp("x^2 + y^2 - 1")
  w <- list(x = c(-2, 1), y = c(-3, 3))

  code <- create_stan_code(p, sd = 0.1, n_eqs = 1L, w = w, homo = TRUE)

  expect_match(code, "real<lower=-2,upper=1> x;")
  expect_match(code, "real<lower=-3,upper=3> y;")
})

test_that("create_stan_code builds multi-polynomial Stan code", {
  p <- mp(c("x^2 + y^2 - 1", "y"))

  code_scalar <- create_stan_code(p, sd = 0.1, n_eqs = 2L, homo = TRUE)
  code_matrix <- create_stan_code(p, sd = diag(c(1, 2)), n_eqs = 2L, homo = FALSE)

  expect_match(code_scalar, "vector\\[2\\] g =")
  expect_match(code_scalar, "matrix\\[2,2\\] J =")
  expect_match(code_scalar, "normal_lpdf\\(")

  expect_match(code_matrix, "cov_matrix\\[2\\] si")
  expect_match(code_matrix, "multi_normal_lpdf\\(")
  expect_false(grepl("matrix[2,2] J", code_matrix, fixed = TRUE))
  expect_match(code_matrix, "vector\\[2\\] g =")
})

test_that("create_stan_code single-variable polynomial", {
  code <- create_stan_code(mp("x^2 - 1"), sd = 0.1, n_eqs = 1L, homo = TRUE)
  expect_match(code, "real x;")
  expect_match(code, "real g =")
  expect_match(code, "normal_lpdf")
  expect_false(grepl("real y;", code))
})

test_that("create_stan_code overdetermined system (n_eqs > n_vars)", {
  p <- mp(c("x", "y", "x + y"))
  code <- create_stan_code(p, sd = 0.1, n_eqs = 3L, homo = TRUE)
  expect_match(code, "vector\\[3\\] g")
  expect_match(code, "matrix\\[3,2\\] J")
  # overdetermined uses (J'*J) \ (J'*g)
  expect_match(code, "J'\\*J", fixed = FALSE)
})

test_that("create_stan_code underdetermined system (n_eqs < n_vars)", {
  p <- mp(c("x + y + z", "x - y"))
  code <- create_stan_code(p, sd = 0.1, n_eqs = 2L, homo = TRUE)
  expect_match(code, "vector\\[2\\] g")
  expect_match(code, "matrix\\[2,3\\] J")
  # underdetermined uses J' * ((J*J') \ g)
  expect_match(code, "J\\*J'", fixed = FALSE)
})

test_that("create_stan_code heteroskedastic multivariate with matrix sd", {
  p <- mp(c("x^2 + y^2 - 1", "y"))
  code <- create_stan_code(p, sd = diag(c(1, 2)), n_eqs = 2L, homo = FALSE)
  expect_match(code, "cov_matrix\\[2\\] si")
  expect_match(code, "multi_normal_lpdf")
  expect_false(grepl(" J =", code, fixed = TRUE))
})

test_that("create_stan_code heteroskedastic non-square system uses equation dimension", {
  p <- mp(c("x", "y", "x + y"))
  code <- create_stan_code(p, sd = diag(3), n_eqs = 3L, homo = FALSE)
  expect_match(code, "cov_matrix\\[3\\] si")
  expect_match(code, "vector\\[3\\] g")
  expect_match(code, "multi_normal_lpdf")
  expect_false(grepl("matrix[3,2] J", code, fixed = TRUE))
})

test_that("create_stan_code orders mpolyList parameters and jacobian by sorted vars", {
  # vars() appearance order of this system is (y, x); the parameter vector
  # and jacobian columns must follow sorted order (x, y), as in pdvnorm(),
  # so that a vector sd / Sigma under homo = TRUE refers to (x, y)
  p_yx <- mp(c("y^2 + x^2 - 1", "y - x"))
  p_xy <- mp(c("x^2 + y^2 - 1", "-1 x + y"))

  code_yx <- create_stan_code(p_yx, sd = diag(c(1, 4)), n_eqs = 2L, homo = TRUE)
  code_xy <- create_stan_code(p_xy, sd = diag(c(1, 4)), n_eqs = 2L, homo = TRUE)

  params <- function(code) {
    sub("(?s)^.*?\\nparameters \\{(.*?)\\}.*$", "\\1", code, perl = TRUE)
  }
  jacobian <- function(code) sub("(?s)^.*?J = (.*?);.*$", "\\1", code, perl = TRUE)

  expect_match(code_yx, "real x;\\s*real y;")
  expect_equal(params(code_yx), params(code_xy))
  expect_equal(jacobian(code_yx), jacobian(code_xy))
})

test_that("create_stan_code prints coefficients at full precision", {
  # mpoly prints with getOption("digits"); the generated program must not
  # round the polynomial it samples from
  digits_before <- getOption("digits")

  code <- create_stan_code(
    mp("x^4 + y^4 - 1.23456789012345"), sd = 0.1, n_eqs = 1L, homo = TRUE
  )
  code_list <- create_stan_code(
    mp(c("x^2 + y^2 - 1.23456789012345", "x - 0.333333333333333 y")),
    sd = 0.1, n_eqs = 2L, homo = TRUE
  )

  expect_match(code, "1.23456789012345", fixed = TRUE)
  expect_match(code_list, "1.23456789012345", fixed = TRUE)
  expect_match(code_list, "0.333333333333333", fixed = TRUE)
  expect_identical(getOption("digits"), digits_before)

  # past 15 significant digits, the correctly rounded 17-digit decimal (C's
  # formatting), which stanc and C++ read back exactly
  a <- 123456789012345.67
  code_a <- create_stan_code(mp("x") - a, sd = 0.1, n_eqs = 1L, homo = TRUE)
  expect_match(code_a, paste0("real g = x-", sprintf("%.17g", a), ";"), fixed = TRUE)

  # mpoly printed coefficients within sqrt(eps) of 1 as 1
  b <- 1 + 1e-10
  code_b <- create_stan_code(b * mp("x") - b, sd = 0.1, n_eqs = 1L, homo = TRUE)
  expect_match(code_b, "real g = 1.0000000001*x-1.0000000001;", fixed = TRUE)
})

test_that("stan_real writes the shortest decimal that reads back exactly", {
  expect_identical(stan_real(0.1), "0.1")
  expect_identical(stan_real(-2), "-2")
  expect_identical(stan_real(1.23456789012345), "1.23456789012345")
  expect_identical(stan_real(1 / 3), sprintf("%.17g", 1 / 3))
  expect_identical(stan_real(0.1 + 0.2), sprintf("%.17g", 0.1 + 0.2))

  # R's parser on arm64 reads the 15-digit -0.000000000261404920558413 back
  # as this value, but stanc and C++ round it to the neighboring double
  # -0x1.1f6af1a526407p-32; the hex literal keeps R's decimal parser out
  expect_identical(
    stan_real(-0x1.1f6af1a526408p-32), "-0.00000000026140492055841303"
  )
})

test_that("create_stan_code writes integer coefficients beyond Stan int as reals", {
  code <- create_stan_code(
    mp("x^4 + y^4 - 3000000000"), sd = 0.1, n_eqs = 1L, homo = TRUE
  )
  expect_match(code, "-3000000000.0;", fixed = TRUE)

  # digits inside identifiers and short integers are left alone
  expect_identical(stan_real_literals("b1x1234567890 + 2*x^2"), "b1x1234567890 + 2*x^2")
})

test_that("create_stan_code samples extra variables in `vars` outside J", {
  # extra variables get parameters, but neither a Jacobian column nor a
  # gradient term
  p <- mp(c("x^2 + y^2 - 1", "x - y"))
  code <- create_stan_code(
    p, sd = 0.1, n_eqs = 2L, w = 2, homo = TRUE, vars = c("x", "y", "z")
  )
  expect_match(code, "real<lower=-2,upper=2> z;", fixed = TRUE)
  expect_match(code, "matrix[2,2] J", fixed = TRUE)
  expect_match(code, "J \\ g", fixed = TRUE)

  code1 <- create_stan_code(
    mp("x^2 - 1"), sd = 0.1, n_eqs = 1L, w = 2, homo = TRUE, vars = c("x", "z")
  )
  expect_match(code1, "real<lower=-2,upper=2> z;", fixed = TRUE)
  expect_match(code1, "real dgx = 2*x;\n  real ndg = sqrt(dgx^2);", fixed = TRUE)
})

test_that("create_stan_code w as named list for multivariate case", {
  p <- mp(c("x^2 + y^2 - 1", "y"))
  w <- list(x = c(-2, 2))
  code <- create_stan_code(p, sd = 0.1, n_eqs = 2L, w = w, homo = TRUE)
  expect_match(code, "real<lower=-2,upper=2> x;")
  expect_match(code, "real y;")
})

test_that("create_stan_code computes the gradient's norm from evaluated partials", {
  # expanded, |grad g|^2 of (x - 1)^3 is 9 (x - 1)^4, whose terms cancel to
  # rounding error, sometimes below 0, near its root
  code <- create_stan_code(mp("(x - 1)^3"), sd = 0.1, n_eqs = 1L, homo = TRUE)
  expect_match(code, "real dgx = 3*x^2-6*x+3;", fixed = TRUE)
  expect_match(code, "real ndg = sqrt(dgx^2);", fixed = TRUE)
})

test_that("stan_var_names renames what Stan or the program cannot use", {
  expect_identical(stan_var_names(c("x", "y")), c(x = "x", y = "y"))
  # reserved by Stan
  expect_identical(
    stan_var_names(c("data", "int", "lower", "x__")),
    c(data = "data_v", int = "int_v", lower = "lower_v", x__ = "x___v")
  )
  # used by the program
  expect_identical(
    stan_var_names(c("g", "ndg", "J", "si", "sqrt")),
    c(g = "g_v", ndg = "ndg_v", J = "J_v", si = "si_v", sqrt = "sqrt_v")
  )
  # dgx is the partial in x; without x it is free
  expect_identical(stan_var_names(c("dgx", "x")), c(dgx = "dgx_v", x = "x"))
  expect_identical(stan_var_names(c("dgx", "y")), c(dgx = "dgx", y = "y"))
  # new names must not collide either
  out <- stan_var_names(c("g", "g_v", "g_v_v"))
  expect_false(anyDuplicated(out) > 0 || "g" %in% out)
})

test_that("restore_var_names undoes stan_var_names", {
  stan_vars <- stan_var_names(c("g", "g_v", "x"))
  df <- data.frame(1, 2, 3, 4, 5, 6, 7, 8)
  names(df) <- c("lp__", stan_vars, "g", paste0("dg", stan_vars))
  out <- restore_var_names(df, stan_vars)
  # the program's g gives way to the variable g
  expect_identical(
    out, data.frame(lp__ = 1, g = 2, g_v = 3, x = 4, dgg = 6, dgg_v = 7, dgx = 8)
  )
})

test_that("stan_reserved_words are the names Stan's parser refuses", {
  skip_if_no_stanli()
  accepts <- function(name) {
    code <- paste0("parameters {real ", name, ";}")
    tryCatch(isTRUE(stanli::stanli_check_syntax(code)), error = function(e) FALSE)
  }
  expect_false(any(vapply(stan_reserved_words, accepts, logical(1))))
  expect_false(accepts("x__"))
  # Stan's other words, and C++'s, are free
  free <- c(
    "T", "truncate", "include", "not", "and", "or", "xor", "class", "double",
    "float", "char", "bool", "const", "new", "delete", "this", "using",
    "namespace", "template", "switch", "case", "do", "goto", "long", "short",
    "union", "std", "e", "pi", "log", "exp", "normal", "beta", "gamma", "x_1"
  )
  expect_true(all(vapply(free, accepts, logical(1))))
  expect_identical(unname(stan_var_names(free)), free)
})
