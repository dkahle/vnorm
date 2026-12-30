#' Install stanli
#'
#' [rvnorm()] samples with Stan through the stanli package, which is not on
#' CRAN. `install_stanli()` installs it from
#' [its R-universe repository](https://seantalts.r-universe.dev), and the
#' packages stanli needs from your usual repositories.
#'
#' stanli needs neither CmdStan nor, where R-universe has a binary, a compiler.
#' It has binaries for recent versions of R on macOS and Windows. Elsewhere, as
#' on Linux, R compiles stanli from source, which needs a C++20 compiler.
#'
#' Without stanli, the rest of vnorm still works, including
#' `rvnorm(rejection = TRUE)` and `rvnorm(code_only = TRUE)`.
#'
#' @param force If `TRUE`, install stanli even when a recent enough version is
#'   installed, as to update it.
#' @param ... Further arguments to [utils::install.packages()], such as `lib`
#'   or `quiet`.
#' @return `TRUE`, invisibly. It is an error if stanli is not installed
#'   afterward.
#' @seealso [rvnorm()]
#' @examples
#' \dontrun{
#' install_stanli()
#'
#' # update it later
#' install_stanli(force = TRUE)
#' }
#' @export
install_stanli <- function(force = FALSE, ...) {
  if (!is.logical(force) || length(force) != 1L || is.na(force)) {
    stop("`force` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!force && has_stanli()) {
    message(
      "stanli ", stanli_version(), " is already installed; ",
      "`install_stanli(force = TRUE)` updates it."
    )
    return(invisible(TRUE))
  }
  was_loaded <- isNamespaceLoaded("stanli")
  # an unset CRAN mirror stops install.packages() in scripts
  repos <- unlist(getOption("repos"))
  repos[repos == "@CRAN@"] <- "https://cloud.r-project.org"
  install.packages(
    "stanli", repos = c(stanli = "https://seantalts.r-universe.dev", repos), ...
  )
  # install.packages() only warns when it fails
  if (!has_stanli(list(...)[["lib"]])) {
    stop(
      "stanli ", min_stanli_version, " or later was not installed; ",
      "install.packages() says why above.",
      call. = FALSE
    )
  }
  if (was_loaded) message("Restart R to use the new version of stanli.")
  invisible(TRUE)
}

# the oldest stanli that vnorm works with, as in DESCRIPTION
min_stanli_version <- "0.47.0"

stanli_version <- function(lib = NULL) {
  # the installed version, or NULL, without loading stanli
  tryCatch(packageVersion("stanli", lib.loc = lib), error = function(e) NULL)
}

has_stanli <- function(lib = NULL) {
  version <- stanli_version(lib)
  !is.null(version) && version >= min_stanli_version
}

stan_model <- function(code) {
  # the only place vnorm calls stanli, which is a suggested package because
  # CRAN has no copy to require
  if (!has_stanli()) {
    version <- stanli_version()
    stop(
      "Sampling with Stan needs the stanli package, version ",
      min_stanli_version, " or later, ",
      if (is.null(version)) {
        "which is not installed. Run `install_stanli()` to install it"
      } else {
        paste0("but ", version, " is installed. Run `install_stanli()` to update it")
      },
      ", or sample without Stan with `rvnorm(rejection = TRUE)`.",
      call. = FALSE
    )
  }
  stanli::cstan_model(code)
}
