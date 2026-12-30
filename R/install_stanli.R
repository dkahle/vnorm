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
#' stanli compiles models with the V8 package if you have it, and otherwise with
#' QuickJSR. Old versions of QuickJSR can crash R when they do, so
#' `install_stanli()` also updates QuickJSR if it is older than 1.11.0.
#'
#' Without stanli, the rest of vnorm still works, including
#' `rvnorm(rejection = TRUE)` and `rvnorm(code_only = TRUE)`.
#'
#' @param force If `TRUE`, install stanli even when a recent enough version is
#'   installed, as to update it.
#' @param ... Further arguments to [utils::install.packages()], such as `lib`
#'   or `quiet`.
#' @return `TRUE`, invisibly. It is an error if stanli, or an update that
#'   QuickJSR needs, is not installed afterward.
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
  # install.packages("stanli") would keep an old QuickJSR, which stanli accepts
  pkgs <- c(if (force || !has_stanli()) "stanli", if (!has_quickjsr()) "QuickJSR")
  if (length(pkgs) == 0L) {
    message(
      "stanli ", stanli_version(), " is already installed; ",
      "`install_stanli(force = TRUE)` updates it."
    )
    return(invisible(TRUE))
  }
  was_loaded <- Filter(isNamespaceLoaded, pkgs)
  # an unset CRAN mirror stops install.packages() in scripts
  repos <- unlist(getOption("repos"))
  repos[repos == "@CRAN@"] <- "https://cloud.r-project.org"
  install.packages(
    pkgs, repos = c(stanli = "https://seantalts.r-universe.dev", repos), ...
  )
  # install.packages() only warns when it fails
  lib <- list(...)[["lib"]]
  failed <- c(
    if ("stanli" %in% pkgs && !has_stanli(lib)) paste("stanli", min_stanli_version),
    if ("QuickJSR" %in% pkgs && !has_quickjsr(lib)) paste("QuickJSR", min_quickjsr_version)
  )
  if (length(failed) > 0L) {
    stop(
      paste(failed, "or later was not installed", collapse = ", and "),
      "; install.packages() says why above.",
      call. = FALSE
    )
  }
  if (length(was_loaded) > 0L) {
    message("Restart R to use the new version of ", paste(was_loaded, collapse = " and "), ".")
  }
  invisible(TRUE)
}

# the oldest stanli that vnorm works with, as in DESCRIPTION
min_stanli_version <- "0.47.0"

# the oldest QuickJSR that compiles stanli's models, as in DESCRIPTION. stanli
# 0.47.0 accepts 1.8.1, but 1.10.0 rejects valid models or crashes R
min_quickjsr_version <- "1.11.0"

installed_version <- function(pkg, lib = NULL) {
  # the installed version, or NULL, without loading the package
  tryCatch(packageVersion(pkg, lib.loc = lib), error = function(e) NULL)
}

stanli_version <- function(lib = NULL) installed_version("stanli", lib)
quickjsr_version <- function(lib = NULL) installed_version("QuickJSR", lib)
v8_version <- function(lib = NULL) installed_version("V8", lib)

has_stanli <- function(lib = NULL) {
  version <- stanli_version(lib)
  !is.null(version) && version >= min_stanli_version
}

has_quickjsr <- function(lib = NULL) {
  version <- quickjsr_version(lib)
  !is.null(version) && version >= min_quickjsr_version
}

has_stan_compiler <- function() {
  # stanli uses V8 wherever it is installed, and QuickJSR only without it
  !is.null(v8_version()) || has_quickjsr()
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
  if (!has_stan_compiler()) {
    version <- quickjsr_version()
    stop(
      "stanli compiles models with the QuickJSR package, and needs version ",
      min_quickjsr_version, " or later, ",
      if (is.null(version)) {
        "which is not installed. "
      } else {
        paste0("but ", version, " is installed, and old versions can crash R. ")
      },
      "Run `install_stanli()` to update it, and restart R.",
      call. = FALSE
    )
  }
  stanli::cstan_model(code)
}
