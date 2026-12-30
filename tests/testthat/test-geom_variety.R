library("ggplot2")

test_that("geom_variety works with mpoly objects", {
  poly <- mp("y - x")
  p <- ggplot() + geom_variety(poly = poly, xlim = c(-2, 2), ylim = c(-2, 2))
  expect_true(inherits(p, "ggplot"))
})

test_that("geom_variety works with mpolyList objects", {
  poly1 <- mp("x^2 + y^2 - 1")
  poly2 <- mp("y - x")
  poly_list <- mpolyList(poly1, poly2)
  p <- ggplot() +
    geom_variety(poly = poly_list, xlim = c(-2, 2), ylim = c(-2, 2))
  expect_true(inherits(p, "ggplot"))
})

test_that("geom_variety maps linetype by polynomial for mpolyList", {
  poly_list <- mpolyList(mp("x^2 + y^2 - 1"), mp("y - x"))
  p <- ggplot() +
    geom_variety(poly = poly_list, xlim = c(-2, 2), ylim = c(-2, 2))

  built <- ggplot2::ggplot_build(p)
  expect_gt(length(unique(built$data[[1]]$linetype)), 1)
})

test_that("geom_variety exposes snake_case polynomial computed variable", {
  poly <- mp("x^2 + y^2 - 1")
  p <- ggplot() + geom_variety(poly = poly, xlim = c(-2, 2), ylim = c(-2, 2))

  built <- ggplot2::ggplot_build(p)
  expect_true("polynomial" %in% names(built$data[[1]]))
  expect_false("Polynomial" %in% names(built$data[[1]]))
})

test_that("geom_variety keeps a single default colour for mpolyList", {
  poly_list <- mpolyList(mp("x^2 + y^2 - 1"), mp("y - x"))
  p <- ggplot() +
    geom_variety(poly = poly_list, xlim = c(-2, 2), ylim = c(-2, 2))

  built <- ggplot2::ggplot_build(p)
  expect_equal(length(unique(built$data[[1]]$colour)), 1)
})

test_that("geom_variety supports scale_colour_manual with vary_color", {
  poly_list <- mpolyList(mp("x^2 + y^2 - 1"), mp("y - x"))
  p <- NULL
  expect_no_warning(
    p <- ggplot() +
      geom_variety(
        poly = poly_list,
        xlim = c(-2, 2),
        ylim = c(-2, 2),
        vary_color = TRUE
      ) +
      ggplot2::scale_colour_manual(values = c("steelblue", "tomato"))
  )

  built <- ggplot2::ggplot_build(p)
  expect_gt(length(unique(built$data[[1]]$colour)), 1)
})

test_that("geom_variety single-polynomial layers do not replace linetype scales", {
  p <- ggplot() +
    geom_variety(poly = mp("y - x"), xlim = c(-2, 2), ylim = c(-2, 2)) +
    geom_variety(poly = mp("y + x"), xlim = c(-2, 2), ylim = c(-2, 2))

  expect_no_warning(ggplot2::ggplot_build(p))
})

test_that("geom_variety handles xlim and ylim parameters", {
  poly <- mp("x^2 + y^2 - 1")
  p <- ggplot() + geom_variety(poly = poly, xlim = c(-1, 1), ylim = c(-1, 1))
  expect_equal(p$layers[[1]]$stat_params$xlim, c(-1, 1))
  expect_equal(p$layers[[1]]$stat_params$ylim, c(-1, 1))
})

test_that("geom_variety computes correct paths for simple varieties", {
  poly <- mp("y - x")
  p <- ggplot() + geom_variety(poly = poly, xlim = c(-2, 2), ylim = c(-2, 2))
  ggplot2::ggplot_build(p)
  df <- poly_to_df(poly, xlim = c(-2, 2), ylim = c(-2, 2), nx = 100, ny = 100)
  expect_true("x" %in% names(df) && "y" %in% names(df) && "z" %in% names(df))
})

test_that("geom_variety generates valid non-empty contour data", {
  poly <- mp("x^2 + y^2 - 1")
  plot_valid <- ggplot() +
    geom_variety(poly = poly, xlim = c(-2, 2), ylim = c(-2, 2)) +
    ggplot2::coord_equal() +
    labs(title = "Circle Variety Plot")

  built <- ggplot2::ggplot_build(plot_valid)
  dat <- built$data[[1]]
  expect_gt(nrow(dat), 0)
  expect_true(all(c("x", "y", "group") %in% names(dat)))
})

test_that("geom_variety projection off returns raw shifted contours", {
  poly <- mp("x^2 + y^2 - 1")^2
  dat <- ggplot2::ggplot_build(
    ggplot() +
      geom_variety(
        poly = poly,
        xlim = c(-2, 2),
        ylim = c(-2, 2),
        shift = -0.000576,
        projection = "off"
      )
  )$data[[1]]

  expect_gt(nrow(dat), 0)
  expect_gte(length(unique(dat$group)), 2)
  radii <- sqrt(dat$x^2 + dat$y^2)
  expect_true(min(radii, na.rm = TRUE) < 1)
  expect_true(max(radii, na.rm = TRUE) > 1)
})

test_that("geom_variety default resolution keeps heart contour reasonably smooth", {
  poly <- mp("(x^2 + y^2 - 1)^3 - x^2 y^3")
  dat <- ggplot2::ggplot_build(
    ggplot() + geom_variety(poly = poly, xlim = c(-2, 2), ylim = c(-2, 2))
  )$data[[1]]

  dx <- diff(dat$x)
  dy <- diff(dat$y)
  seg <- sqrt(dx * dx + dy * dy)
  seg <- seg[is.finite(seg) & seg > 0]

  expect_gt(nrow(dat), 400)
  expect_lt(max(seg), 0.035)
})

test_that("geom_variety projects ordinary contours back onto the zero set", {
  poly <- mp("(x^2 + y^2 - 1)^3 - x^2 y^3")
  pf <- as.function(poly, varorder = c("x", "y"), silent = TRUE)
  dat <- ggplot2::ggplot_build(
    ggplot() + geom_variety(poly = poly, xlim = c(-2, 2), ylim = c(-2, 2))
  )$data[[1]]

  resid <- abs(pf(as.matrix(dat[, c("x", "y")])))
  expect_lt(max(resid, na.rm = TRUE), 1e-5)
})

test_that("geom_variety projection off leaves shifted repeated crossing away from origin", {
  dat <- ggplot2::ggplot_build(
    ggplot() +
      geom_variety(
        poly = mp("y^2 - x^2")^2,
        xlim = c(-2, 2),
        ylim = c(-2, 2),
        shift = -0.004,
        projection = "off"
      )
  )$data[[1]]

  r <- sqrt(dat$x^2 + dat$y^2)
  expect_gt(min(r, na.rm = TRUE), 0.05)
})

test_that("projection improves shifted repeated crossing compared with raw contour", {
  p <- mp("y^2 - x^2")^2
  off_dat <- ggplot2::ggplot_build(
    ggplot() +
      geom_variety(
        poly = p,
        xlim = c(-2, 2),
        ylim = c(-2, 2),
        shift = -0.004,
        projection = "off"
      )
  )$data[[1]]
  auto_dat <- ggplot2::ggplot_build(
    ggplot() +
      geom_variety(
        poly = p,
        xlim = c(-2, 2),
        ylim = c(-2, 2),
        shift = -0.004,
        projection = "auto"
      )
  )$data[[1]]

  off_r <- sqrt(off_dat$x^2 + off_dat$y^2)
  auto_r <- sqrt(auto_dat$x^2 + auto_dat$y^2)
  expect_lt(min(auto_r, na.rm = TRUE), min(off_r, na.rm = TRUE))
})

test_that("projection collapses shifted repeated-line duplicates to one visible path", {
  dat <- ggplot2::ggplot_build(
    ggplot() +
      geom_variety(
        poly = mp("y - x")^2,
        xlim = c(-2, 2),
        ylim = c(-2, 2),
        shift = -0.001936,
        projection = "auto"
      )
  )$data[[1]]

  expect_lte(length(unique(dat$group)), 1)
  expect_lt(diff(range(dat$y - dat$x, na.rm = TRUE)), 0.02)
})

test_that("shifted repeated crossings close back to the singular point", {
  dat <- ggplot2::ggplot_build(
    ggplot() +
      geom_variety(
        poly = mp("y^2 - x^2")^2,
        xlim = c(-2, 2),
        ylim = c(-2, 2),
        shift = -0.004,
        projection = "auto"
      )
  )$data[[1]]

  # the projection stops once the polynomial, which is quartic here, vanishes
  r <- sqrt(dat$x^2 + dat$y^2)
  expect_lt(min(r, na.rm = TRUE), 1e-5)
})

test_that(
  "geom_variety shift generates continuous contours for squared polynomials",
  {
  poly <- mp("x^2 + y^2 - 1")^2
  p <- ggplot() +
    geom_variety(
      poly = poly,
      xlim = c(-2, 2),
      ylim = c(-2, 2),
      shift = -0.000576
    )

  built <- ggplot2::ggplot_build(p)
  dat <- built$data[[1]]

  expect_gt(nrow(dat), 0)

  points_per_group <- table(dat$group)
  expect_lte(length(points_per_group), 2)
  expect_true(all(points_per_group >= 20))
  }
)

test_that("fragmented shifted contours trigger refinement", {
  poly <- mp("x^2 + y^2 - 1")^2
  df <- variety_paths_with_refinement(
    poly = poly,
    rangex = c(-2, 2),
    rangey = c(-2, 2),
    nx = 101,
    ny = 101,
    shift = -0.000576,
    group = 1
  )

  expect_gt(nrow(df), 0)
  expect_false(is_fragmented_paths(df))
})

test_that("shift suggestion is emitted as message when shift is zero", {
  poly <- mp("(x^2 + y^2 - 1)^2")
  p <- ggplot() + geom_variety(poly = poly, xlim = c(-2, 2), ylim = c(-2, 2))
  expect_message(ggplot2::ggplot_build(p), "try shift =")
})

test_that("shifted repeated-factor recovery prints a caution message", {
  poly <- mp("((x^2 + y^2 - 1)^3 - x^2 y^3)^2")
  p <- ggplot() +
    geom_variety(
      poly = poly,
      xlim = c(-2, 2),
      ylim = c(-2, 2),
      shift = -1e-4,
      projection = "auto"
    )

  expect_message(
    ggplot2::ggplot_build(p),
    "projected result may still miss branches"
  )
})

test_that("no-shift repeated crossing polynomial does not emit bogus point contour", {
  poly <- mp("y^2 - x^2")^2
  p <- ggplot() + geom_variety(poly = poly, xlim = c(-2, 2), ylim = c(-2, 2))
  built <- NULL
  expect_message(built <- ggplot2::ggplot_build(p), "No zero contour found")
  dat <- built$data[[1]]
  expect_equal(nrow(dat), 0)
})

test_that("shift suggestion for repeated crossing polynomial is nonzero", {
  poly <- mp("y^2 - x^2")^2
  p <- ggplot() + geom_variety(poly = poly, xlim = c(-2, 2), ylim = c(-2, 2))
  msgs <- testthat::capture_messages(ggplot2::ggplot_build(p))
  suggestion <- msgs[grepl("try shift =", msgs, fixed = TRUE)]
  expect_true(length(suggestion) >= 1)
  expect_false(any(grepl("try shift = 0\\.?$", suggestion)))
})

test_that("stat_variety errors clearly when poly is not supplied", {
  expect_error(stat_variety(), "`poly` must be supplied")
})

variety_data <- function(poly, ..., lim = c(-2, 2)) {
  p <- ggplot() + geom_variety(poly = poly, xlim = lim, ylim = lim, ...)
  suppressMessages(ggplot2::ggplot_build(p))$data[[1]]
}

farthest <- function(x, y, dat) {
  # how far the points are from the nearest vertex, at worst
  max(vapply(seq_along(x), function(i) {
    min(sqrt((dat$x - x[i])^2 + (dat$y - y[i])^2))
  }, 0))
}

test_that("geom_variety traces curves to rounding error without projecting", {
  heart <- mp("(x^2 + y^2 - 1)^3 - x^2 y^3")
  dat <- variety_data(heart, projection = "off")
  f <- poly_function(heart, varorder = c("x", "y"))
  expect_lt(max(abs(f(cbind(dat$x, dat$y)))), 1e-12)
  expect_equal(length(unique(dat$group)), 1)
})

test_that("geom_variety searches as finely as its grid", {
  # a circle, and an oval of radius 0.03 that a coarse search misses
  p <- mp("(x^2 + y^2 - 1) ((x - 1.5)^2 + (y - 1.5)^2 - 0.0009)")
  dat <- variety_data(p)
  expect_equal(length(unique(dat$group)), 2)
  expect_lt(farthest(1.53, 1.5, dat), 0.01)
})

test_that("geom_variety reaches cusps and crossings that miss the grid", {
  cusp <- variety_data(mp("(y - 0.013)^2 - x^3"))
  expect_lt(min(cusp$x), 0.02)
  crossing <- variety_data(mp("(y - 0.0123) (x - 0.0217)"))
  expect_lt(farthest(0.0217, 0.0123, crossing), 0.005)
})

test_that("geom_variety recovers all of a squared polynomial's variety", {
  # these lost more than half of each curve when contoured on a fixed grid
  heart <- mp("(x^2 + y^2 - 1)^3 - x^2 y^3")
  ref <- variety_data(heart)
  i <- seq(1, nrow(ref), by = 10)
  dat <- variety_data(heart^2, shift = -1e-4)
  expect_lt(farthest(ref$x[i], ref$y[i], dat), 0.03)

  lissajous <- mpoly::lissajous(3, 4, 0, 0)
  dat <- variety_data(lissajous^2, shift = -0.01)
  ref <- variety_data(lissajous)
  i <- seq(1, nrow(ref), by = 20)
  expect_lt(farthest(ref$x[i], ref$y[i], dat), 0.03)
})

test_that("geom_variety traces with each of isobandf's methods", {
  methods <- eval(formals(geom_variety)$method)
  expect_setequal(methods, eval(formals(isobandf::isolines_f)$method))
  t <- seq(0, 2 * pi, length.out = 100)
  for (method in methods) {
    dat <- variety_data(mp("x^2 + y^2 - 1"), method = method)
    expect_equal(length(unique(dat$group)), 1, info = method)
    expect_lt(farthest(cos(t), sin(t), dat), 0.03)
    expect_lt(max(abs(dat$x^2 + dat$y^2 - 1)), 1e-3)
  }
  expect_error(geom_variety(poly = mp("x"), method = "nope"), "should be one of")
  expect_error(stat_variety(poly = mp("x"), method = "nope"), "should be one of")
})

test_that("geom_variety's grid methods use nx and ny", {
  vertical <- variety_data(mp("x - 0.5"), method = "grid", nx = 20, ny = 31)
  expect_equal(nrow(vertical), 31)
  horizontal <- variety_data(mp("y - 0.5"), method = "grid", nx = 20, ny = 31)
  expect_equal(nrow(horizontal), 20)
})

test_that("geom_variety draws high-degree curves", {
  # its values reach 1e8 in the corners, beside which -1 looked like noise
  lissajous <- mpoly::lissajous(5, 7, 0, 0)
  p <- ggplot() + geom_variety(poly = lissajous, xlim = c(-2, 2), ylim = c(-2, 2))
  expect_no_message(built <- ggplot2::ggplot_build(p))
  dat <- built$data[[1]]
  expect_equal(range(dat$x), c(-1, 1), tolerance = 1e-3)
  expect_equal(range(dat$y), c(-1, 1), tolerance = 1e-3)
})
