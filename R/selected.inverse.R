#' Selected inverse of a sparse precision matrix
#'
#' `selected.inverse` calculates elements of the inverse of a sparse symmetric
#' positive definite matrix `Q`, without computing the full inverse. The
#' elements are those in the sparsity pattern of the Cholesky factor of `Q`,
#' which includes the diagonal and all non-zero elements of `Q`. If `Q` is a
#' precision matrix, these are the marginal variances and the covariances
#' between neighbours.
#'
#' @param Q Precision matrix. Not used if `L` is given.
#' @param L Cholesky factor of the precision matrix, either a factorization from
#' [Matrix::Cholesky()], or a sparse triangular matrix, which is lower
#' triangular with `Q = L %*% t(L)` or upper triangular with `Q = t(L) %*% L`.
#' @param pattern Optional sparse symmetric matrix, with the same size as `Q`,
#' where the non-zero elements are the elements of the inverse to return.
#' If `Q` is given, the elements do not have to be in the pattern of `Q`, but if
#' `L` is given, they must be in the pattern of the factor.
#' @inheritParams excursions.variances
#'
#' @return A sparse symmetric matrix with the elements of the inverse, and zeros
#' for the elements that are not computed. It has the same ordering as `Q`,
#' also if `L` is a factorization from [Matrix::Cholesky()] with a permutation.
#' If `L` is a triangular matrix, it has the ordering of `L`.
#' @details The elements are computed with the Takahashi recursions, in parallel
#' over the subtrees of the elimination tree. If only the diagonal is needed,
#' use [excursions.variances()].
#' @seealso [excursions.variances()]
#' @author David Bolin \email{davidbolin@@gmail.com}
#' @export
#'
#' @examples
#' ## Create a tridiagonal precision matrix
#' n <- 21
#' Q <- Matrix(toeplitz(c(1, -0.1, rep(0, n - 2))))
#' S <- selected.inverse(Q, max.threads = 2)
#' ## The elements where Q is non-zero should be the same as in:
#' solve(Q)
#'
#' ## Use a precomputed factorization, and only compute the variances
#' L <- Cholesky(Q, LDL = FALSE)
#' diag(selected.inverse(L = L, pattern = Diagonal(n), max.threads = 2))
selected.inverse <- function(Q, L = NULL, pattern = NULL, max.threads = 0) {
  if (is.null(L) && missing(Q)) {
    stop("Either Q or L must be given.")
  }
  n <- if (is.null(L)) nrow(Q) else nrow(L)
  if (!is.null(pattern)) {
    if (!identical(as.integer(dim(pattern)), rep(as.integer(n), 2))) {
      stop("pattern must have the same size as the precision matrix.")
    }
    pattern <- as(private.as.dgCMatrix(pattern), "TsparseMatrix")
    keep <- pattern@x != 0
    pi <- pattern@i[keep] + 1L
    pj <- pattern@j[keep] + 1L
  }

  if (is.null(L)) {
    Q <- private.as.dgCMatrix(Q)
    if (!is.null(pattern)) {
      ## Add the pattern as explicit zeros, which puts it in the pattern of the
      ## Cholesky factor without changing Q.
      Qt <- as(Q, "TsparseMatrix")
      Q <- as(methods::new("dgTMatrix",
        i = c(Qt@i, pi - 1L, pj - 1L), j = c(Qt@j, pj - 1L, pi - 1L),
        x = c(Qt@x, numeric(2 * length(pi))), Dim = dim(Q)
      ), "CsparseMatrix")
    }
    L <- Matrix::Cholesky(Q, LDL = FALSE, perm = TRUE, super = NA)
  }
  if (inherits(L, "CHMfactor")) {
    perm <- L@perm + 1L
    if (length(perm) == 0) {
      perm <- seq_len(n)
    }
    ## The explicit zeros of a supernodal factor are kept, since the recursion
    ## needs the closed pattern of the factor.
    L <- private.factor.lower(L)
  } else {
    perm <- seq_len(n)
    if (inherits(L, "sparseMatrix") && !inherits(L, "triangularMatrix")) {
      L <- Matrix::drop0(L)
    }
  }
  L <- private.as.dtCMatrix(L)
  if (L@uplo == "U") {
    L <- t(L)
  }
  if (L@diag == "U") {
    L <- as(L, "generalMatrix")
  }

  z <- .Call("Qinv_selected", L@p, L@i, as.double(L@x),
    as.integer(max.threads),
    PACKAGE = "excursions"
  )
  if (!all(is.finite(z))) {
    stop("The selected inverse could not be computed. The matrix may not be ",
      "numerically positive definite.")
  }

  col <- rep.int(seq_len(n), diff(L@p))
  if (is.null(pattern)) {
    i <- perm[L@i + 1L]
    j <- perm[col]
  } else {
    ## Only the upper triangle is needed. The keys are sorted, since the
    ## elements of L are sorted by column and then by row.
    keep <- pi <= pj
    if (sum(pi < pj) != sum(pi > pj)) {
      stop("pattern must be symmetric.")
    }
    i <- pi[keep]
    j <- pj[keep]
    iperm <- integer(n)
    iperm[perm] <- seq_len(n)
    a <- iperm[i]
    b <- iperm[j]
    key <- (pmin(a, b) - 1) * n + pmax(a, b)
    keys <- (col - 1) * n + (L@i + 1L)
    ind <- findInterval(key, keys)
    if (any(ind == 0L) || any(keys[ind] != key)) {
      stop("The pattern is not contained in the pattern of the Cholesky factor.")
    }
    z <- z[ind]
  }
  Matrix::sparseMatrix(
    i = pmin(i, j), j = pmax(i, j), x = z, dims = c(n, n), symmetric = TRUE
  )
}
