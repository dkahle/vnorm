# unexported functions from ggplot2

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

tibble0 <- function(...) {
  tibble::tibble(..., .name_repair = "minimal")
}

message_no_zero_contour <- function() {
  message("No zero contour found in the plotting window.")
}

iso_to_path <- function(iso, group = 1) {
  # convert one level of an isolines object into a path tibble for GeomPath
  if (length(iso$id) == 0) {
    message_no_zero_contour()
    return(tibble0())
  }

  groups <- factor(paste(group, sprintf("%03d", iso$id), sep = "-"))

  tibble0(
    level = "0",
    x = iso$x,
    y = iso$y,
    piece = as.integer(groups),
    group = groups,
    .size = length(iso$x)
  )
}

empty <- function(df) {
  is.null(df) || nrow(df) == 0 || ncol(df) == 0 || inherits(df, "waiver")
}

ensure_nonempty_data <- function(data) {
  if (empty(data)) {
    tibble0(group = 1, .size = 1)
  } else {
    data
  }
}
