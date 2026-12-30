test_that("Variances", {
  data <- integration.testdata1()
  vars <- excursions.variances(data$L, max.threads = 1)
  v <- diag(solve(data$Q))
  expect_equal(vars, v, tolerance = 1e-7)
})


test_that("Variances Q and L", {
  data <- integration.testdata1()
  v1 <- excursions.variances(L = data$L, max.threads = 1)
  v2 <- excursions.variances(Q = data$Q, max.threads = 1)
  expect_equal(v1, v2, tolerance = 1e-7)
})


test_that("Variances for the different forms of the Cholesky factor", {
  data <- testdata.spde(15)
  Q <- data$Q
  v <- diag(solve(as.matrix(Q)))

  ## Precision matrix, factorised with a fill reducing permutation
  expect_equal(excursions.variances(Q = Q, max.threads = 2), v, tolerance = 1e-10)

  ## Lower and upper triangular sparse factors without permutation
  L <- as(Matrix::Cholesky(Q, perm = FALSE, LDL = FALSE), "CsparseMatrix")
  expect_equal(L@uplo, "L")
  expect_equal(excursions.variances(L = L, max.threads = 2), v, tolerance = 1e-10)
  expect_equal(excursions.variances(L = t(L), max.threads = 2), v, tolerance = 1e-10)
  expect_equal(excursions.variances(L = chol(Q), max.threads = 2), v, tolerance = 1e-10)

  ## Supernodal factor, which may store structural zeros
  Ls <- as(Matrix::Cholesky(Q, perm = FALSE, LDL = FALSE, super = TRUE), "CsparseMatrix")
  expect_equal(excursions.variances(L = Ls, max.threads = 2), v, tolerance = 1e-10)

  ## Dense factor
  expect_equal(excursions.variances(L = chol(as.matrix(Q)), max.threads = 2), v, tolerance = 1e-10)

  ## A permuted factor gives the variances in the order of the factor
  ch <- Matrix::Cholesky(Q, perm = TRUE, LDL = FALSE)
  Lp <- as(ch, "CsparseMatrix")
  perm <- ch@perm + 1L
  expect_false(identical(perm, seq_len(data$n)))
  expect_equal(excursions.variances(L = Lp, max.threads = 2), v[perm], tolerance = 1e-10)

  ## The number of threads does not change the result
  expect_identical(
    excursions.variances(L = L, max.threads = 1),
    excursions.variances(L = L, max.threads = threads.cran(4))
  )
})

test_that("Variances for special cases", {
  ## Unit diagonal triangular factor
  L <- methods::new("dtCMatrix",
    i = c(1L, 2L, 2L), p = c(0L, 2L, 3L, 3L), x = c(0.5, -0.2, 0.3),
    Dim = c(3L, 3L), uplo = "L", diag = "U"
  )
  v <- diag(solve(as.matrix(L %*% t(L))))
  expect_equal(excursions.variances(L = L, max.threads = 2), v, tolerance = 1e-12)

  ## One node
  expect_equal(excursions.variances(Q = Matrix::Matrix(4, 1, 1, sparse = TRUE), max.threads = 2), 0.25)
  expect_equal(excursions.variances(L = Matrix::Matrix(2, 1, 1, sparse = TRUE), max.threads = 2), 0.25)

  ## Diagonal precision
  Q <- Matrix::Diagonal(5, 1:5)
  expect_equal(excursions.variances(Q = Q, max.threads = 2), 1 / (1:5))
  expect_equal(excursions.variances(L = sqrt(Q), max.threads = 2), 1 / (1:5))
})

test_that("Variances give an error for a factor without a diagonal element", {
  L <- Matrix::sparseMatrix(
    i = c(1, 2, 3), j = c(1, 1, 3), x = c(1, 0.5, 1),
    dims = c(3, 3), triangular = TRUE
  )
  expect_error(excursions.variances(L = L), "diagonal")
})

test_that("Covariances from a sparse matrix with one or both triangles", {
  S <- Matrix::sparseMatrix(i = c(1, 1, 2, 3), j = c(1, 3, 2, 3), x = c(2, 0.5, 3, 4), dims = c(3, 3))
  cov <- excursions:::private.cov.from.matrix(S)
  expect_equal(cov(c(1, 3, 1, 2), c(3, 1, 1, 1)), c(0.5, 0.5, 2, NA))
  cov <- excursions:::private.cov.from.matrix(Matrix::forceSymmetric(S, "U"))
  expect_equal(cov(c(1, 3, 2), c(3, 1, 2)), c(0.5, 0.5, 3))
})

test_that("Selected inverse from a Cholesky factor", {
  d <- testdata.spde(8)
  Q <- as(d$Q, "CsparseMatrix")
  S <- solve(as.matrix(Q))
  s1 <- excursions:::private.selected.inverse(Q, max.threads = 2)
  s2 <- excursions:::private.selected.inverse.factor(chol(Q), max.threads = 2)
  expect_equal(s1$vars, diag(S), tolerance = 1e-10)
  expect_equal(s2$vars, diag(S), tolerance = 1e-10)
  i <- c(1, 2, 9)
  j <- c(2, 10, 10)
  expect_equal(s1$cov(i, j), S[cbind(i, j)], tolerance = 1e-10)
  expect_equal(s2$cov(i, j), S[cbind(i, j)], tolerance = 1e-10)
})

test_that("Selected inverse in parallel", {
  skip_if_not(excursions:::private.openmp.info()[["openmp"]] == 1, "no OpenMP")
  ## Large enough for several tasks, and with a supernodal factor
  d <- testdata.spde(60)
  Q <- as(d$Q, "CsparseMatrix")
  ch <- Matrix::Cholesky(Q, LDL = FALSE, perm = TRUE, super = NA)
  L <- excursions:::private.factor.lower(ch)
  z1 <- .Call(excursions:::C_Qinv_selected, L@p, L@i, as.double(L@x), 1L)
  for (threads in threads.cran(c(2L, 3L, 8L))) {
    z <- .Call(excursions:::C_Qinv_selected, L@p, L@i, as.double(L@x), threads
    )
    expect_identical(z, z1)
  }
  v1 <- excursions.variances(Q = Q, max.threads = 1)
  expect_identical(excursions.variances(Q = Q, max.threads = threads.cran(4)), v1)
  ## Against the inverse of Q, also for an upper triangular factor
  S <- solve(as.matrix(Q))
  expect_equal(v1, diag(S), tolerance = 1e-10)
  expect_equal(
    excursions.variances(L = chol(Q[ch@perm + 1, ch@perm + 1]), max.threads = threads.cran(4)),
    diag(S)[ch@perm + 1],
    tolerance = 1e-10
  )
  sel <- excursions:::private.selected.inverse(Q, max.threads = threads.cran(4))
  Gt <- as(Matrix::triu(Q != 0), "TsparseMatrix")
  expect_equal(sel$cov(Gt@i + 1, Gt@j + 1), S[cbind(Gt@i + 1, Gt@j + 1)],
    tolerance = 1e-10
  )
})
