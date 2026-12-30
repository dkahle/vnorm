#' Deprecated Functions
#'
#' `rvnorm()` once sampled with models compiled by CmdStan, which
#' `compile_stan_code()` prepared and `remove_stan_files()` deleted. Models now
#' start sampling without being compiled, so both functions only warn, and
#' calls to them can be deleted.
#'
#' @param ... Ignored.
#' @return `NULL`, invisibly.
#' @name vnorm-deprecated
#' @keywords internal
NULL

#' @rdname vnorm-deprecated
#' @export
compile_stan_code <- function(...) {
  warning(
    "`compile_stan_code()` is deprecated and does nothing; `rvnorm()` no ",
    "longer needs compiled models.",
    call. = FALSE
  )
  invisible(NULL)
}

#' @rdname vnorm-deprecated
#' @export
remove_stan_files <- function(...) {
  warning(
    "`remove_stan_files()` is deprecated and does nothing; `rvnorm()` no ",
    "longer writes files.",
    call. = FALSE
  )
  invisible(NULL)
}
