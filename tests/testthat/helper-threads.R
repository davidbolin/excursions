## Numbers of threads to use in a test: at most two on CRAN, which does not
## allow more than two cores, and otherwise all of the given numbers
threads.cran <- function(threads) {
  if (identical(tolower(Sys.getenv("NOT_CRAN")), "true")) {
    threads
  } else {
    unique(pmin(threads, 2L))
  }
}
