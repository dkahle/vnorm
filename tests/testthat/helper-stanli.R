skip_if_no_stanli <- function() {
  skip_if_not(has_stanli(), "stanli is not installed")
  skip_if_not(has_stan_compiler(), "QuickJSR is too old to compile stanli's models")
  skip_if_not(stanli::stanli_available(), "stanli's runtime is not available")
}
