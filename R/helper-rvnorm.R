rvnorm_resolve_vars <- function(vars, poly) {
  # the variables to sample, sorted: those of poly unless `vars` is given,
  # in which case it must include them
  poly_vars <- mpoly::vars(poly)
  if (is.null(vars)) {
    return(sort(poly_vars))
  }
  if (
    !is.character(vars) || length(vars) == 0L || anyNA(vars) ||
      any(!nzchar(vars)) || anyDuplicated(vars)
  ) {
    stop("`vars` must be a character vector of unique variable names.", call. = FALSE)
  }
  missing_vars <- setdiff(poly_vars, vars)
  if (length(missing_vars) > 0L) {
    stop(
      "`vars` must include every variable of `poly`; it lacks ",
      paste(missing_vars, collapse = ", "), ".",
      call. = FALSE
    )
  }
  sort(vars)
}

rvnorm_normalize_window <- function(w, vars) {
  check_bounds <- function(bounds, label) {
    if (
      !is.numeric(bounds) || length(bounds) != 2L ||
        any(!is.finite(bounds)) || bounds[1] >= bounds[2]
    ) {
      stop(label, " must be a finite numeric interval `c(lower, upper)`.", call. = FALSE)
    }
    as.numeric(bounds)
  }

  if (is.numeric(w) && length(w) == 1L) {
    if (!is.finite(w) || w <= 0) {
      stop("Scalar `w` must be positive and finite.", call. = FALSE)
    }
    return(list(value = as.numeric(w), scalar = TRUE))
  }

  if (is.numeric(w) && length(w) == 2L) {
    bounds <- check_bounds(w, "`w`")
    out <- replicate(length(vars), bounds, simplify = FALSE)
    names(out) <- vars
    return(rvnorm_collapse_window(out, vars))
  }

  if (!is.list(w) || is.null(names(w)) || any(!nzchar(names(w)))) {
    stop("`w` must be a positive scalar, a length-2 interval, or a named list.", call. = FALSE)
  }

  unknown_vars <- setdiff(names(w), vars)
  if (length(unknown_vars) > 0L) {
    stop(
      "`w` contains bounds for unknown variable(s): ",
      paste(unknown_vars, collapse = ", "),
      call. = FALSE
    )
  }

  out <- lapply(names(w), function(var) check_bounds(w[[var]], paste0("`w$", var, "`")))
  names(out) <- names(w)
  rvnorm_collapse_window(out, vars)
}

rvnorm_collapse_window <- function(w, vars) {
  # the same box (-a, a) on every variable is the scalar window a
  b <- w[[1]]
  same_box <- setequal(names(w), vars) &&
    all(vapply(w, identical, logical(1), b)) && b[1] == -b[2]
  if (same_box) list(value = b[2], scalar = TRUE) else list(value = w, scalar = FALSE)
}
