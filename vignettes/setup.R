docs_setup <- function(...) {
  knitr::opts_chunk$set(
    collapse = TRUE, comment = "#>", fig.width = 6.5, fig.height = 4.5,
    dev = "svglite", fig.ext = "svg", dev.args = list(pointsize = 14)
  )
  knitr::opts_chunk$set(...)
  invisible()
}
