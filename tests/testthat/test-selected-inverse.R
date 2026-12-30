selinv_test_Q <- function(m = 15) {
  D <- Matrix::bandSparse(m, k = c(-1, 0, 1), diagonals = list(
    rep(-1, m - 1), rep(2, m), rep(-1, m - 1)
  ))
  G <- kronecker(D, Matrix::Diagonal(m)) + kronecker(Matrix::Diagonal(m), D)
  K <- G + Matrix::Diagonal(m^2)
  Matrix::forceSymmetric(K %*% K)
}

test_that("selected.inverse agrees with the inverse", {
  Q <- selinv_test_Q()
  S <- solve(as.matrix(Q))
  n <- nrow(Q)
  q <- as.matrix(Q) != 0
  factors <- list(
    Matrix::Cholesky(Q, LDL = FALSE, super = FALSE),
    Matrix::Cholesky(Q, LDL = TRUE, super = FALSE),
    Matrix::Cholesky(Q, LDL = FALSE, super = TRUE),
    Matrix::Cholesky(Q, LDL = FALSE, perm = FALSE),
    Matrix::chol(Q), Matrix::t(Matrix::chol(Q))
  )
  res <- c(
    list(selected.inverse(Q, max.threads = 1)),
    list(selected.inverse(as(Q, "generalMatrix"), max.threads = 2)),
    lapply(factors, function(L) selected.inverse(L = L, max.threads = 1))
  )
  for (V in res) {
    expect_true(Matrix::isSymmetric(V))
    V <- as.matrix(V)
    expect_equal(V[q], S[q], tolerance = 1e-10, ignore_attr = TRUE)
    expect_equal(V[V != 0], S[V != 0], tolerance = 1e-10, ignore_attr = TRUE)
  }
  expect_equal(Matrix::diag(res[[1]]),
    excursions.variances(Q = Q, max.threads = 1), tolerance = 1e-10)
})

test_that("selected.inverse with a pattern", {
  Q <- selinv_test_Q()
  S <- solve(as.matrix(Q))
  n <- nrow(Q)
  ## elements that are not in the pattern of Q, and an explicit zero
  M <- Matrix::sparseMatrix(
    i = c(1, 3, 7, 2), j = c(n, 3, 100, 5), x = c(1, 1, 2, 0),
    dims = c(n, n), symmetric = TRUE
  )
  V <- selected.inverse(Q, pattern = M, max.threads = 1)
  expect_equal(as.matrix(V), S * (as.matrix(M) != 0),
    tolerance = 1e-10, ignore_attr = TRUE)
  L <- Matrix::Cholesky(Q, LDL = FALSE, super = TRUE)
  V <- selected.inverse(L = L, pattern = Matrix::Diagonal(n), max.threads = 1)
  expect_equal(Matrix::diag(V), diag(S), tolerance = 1e-10, ignore_attr = TRUE)
  L <- Matrix::Cholesky(Q, LDL = FALSE, perm = FALSE, super = FALSE)
  expect_error(selected.inverse(L = L, pattern = M, max.threads = 1), "not contained")
  expect_error(selected.inverse(Q, pattern = Matrix::Diagonal(2), max.threads = 1), "same size")
  M <- Matrix::sparseMatrix(i = 1, j = 2, x = 1, dims = c(n, n))
  expect_error(selected.inverse(Q, pattern = M, max.threads = 1), "symmetric")
})

test_that("selected.inverse fails for invalid input", {
  expect_error(selected.inverse(), "Either Q or L")
  Q <- selinv_test_Q()
  Q[5, 5] <- -1
  expect_error(suppressWarnings(selected.inverse(Q)))
})
