#' @import mpoly
#' @importFrom ggplot2 aes ggproto Stat GeomPath layer after_stat
#' @importFrom posterior as_draws_df
#' @importFrom stanli cstan_model
#' @importFrom glue glue
#' @importFrom tibble as_tibble tibble
#' @importFrom stats coef deriv optimize quantile reorder runif
#' @importFrom utils modifyList tail
#' @name vnorm
#' @aliases vnorm vnorm-package
#' @keywords internal
"_PACKAGE"

utils::globalVariables(c(
  "polynomial",
  "group"
))
