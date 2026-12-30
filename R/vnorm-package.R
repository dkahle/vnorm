#' @import mpoly
#' @importFrom ggplot2 aes ggproto Stat GeomPath layer after_stat
#' @importFrom posterior as_draws_df
#' @importFrom glue glue
#' @importFrom tibble as_tibble tibble
#' @importFrom stats coef deriv optimize quantile reorder runif
#' @importFrom utils install.packages modifyList packageVersion tail
#' @name vnorm
#' @aliases vnorm vnorm-package
#' @keywords internal
"_PACKAGE"

utils::globalVariables(c(
  "polynomial",
  "group"
))
