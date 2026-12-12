# Input checks and the prepared data used by all functions.

#' @useDynLib manyCDM, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# Y: N x J responses (0, 1, NA); Q: J x K (0, 1). Returns integer matrices with names and a few counts.
check_data <- function(Y, Q) {
  if (is.data.frame(Y)) Y <- as.matrix(Y)
  if (is.data.frame(Q)) Q <- as.matrix(Q)
  if (!is.matrix(Y) || !is.matrix(Q)) stop("Y and Q must be matrices or data frames", call. = FALSE)
  if (!is.numeric(Y) && !is.logical(Y)) stop("Y must contain only 0, 1 and NA", call. = FALSE)
  if (!is.numeric(Q) && !is.logical(Q)) stop("Q must contain only 0 and 1", call. = FALSE)
  if (ncol(Y) != nrow(Q))
    stop(sprintf("Y has %d columns but Q has %d rows; they must both be the number of items", ncol(Y), nrow(Q)),
         call. = FALSE)
  if (!all(Y %in% c(0, 1, NA))) stop("Y must contain only 0, 1 and NA", call. = FALSE)
  if (anyNA(Q) || !all(Q %in% c(0, 1))) stop("Q must contain only 0 and 1", call. = FALSE)
  N <- nrow(Y); J <- nrow(Q); K <- ncol(Q)
  if (N < 1L || J < 1L || K < 1L) stop("Y and Q must not be empty", call. = FALSE)
  items <- if (!is.null(colnames(Y))) colnames(Y) else if (!is.null(rownames(Q))) rownames(Q) else paste0("I", seq_len(J))
  attributes <- if (!is.null(colnames(Q))) colnames(Q) else paste0("A", seq_len(K))
  persons <- rownames(Y)
  Y <- matrix(as.integer(Y), N, J); Q <- matrix(as.integer(Q), J, K)
  K_j <- rowSums(Q)
  if (any(K_j == 0L))
    stop("every item must require at least one attribute; items without any: ",
         paste(utils::head(items[K_j == 0L], 5), collapse = ", "), call. = FALSE)
  obs <- !is.na(Y)
  Y0 <- Y; Y0[!obs] <- 0L
  list(Y = Y, Q = Q, obs = obs, Y0 = Y0, K_j = K_j, N = N, J = J, K = K,
       assessed = (obs %*% Q) > 0, items = items, attributes = attributes, persons = persons)
}

# hierarchy: NULL, or two columns (prerequisite, attribute), by number or by name. Returns a K-checked integer matrix.
check_hierarchy <- function(hierarchy, K, attributes) {
  if (is.null(hierarchy)) return(matrix(0L, 0L, 2L))
  H <- hierarchy
  if (is.data.frame(H)) H <- as.matrix(H)
  if (is.null(dim(H)) && length(H) == 2L) H <- matrix(H, 1L, 2L)
  if (!is.matrix(H) || ncol(H) != 2L)
    stop("hierarchy must have two columns: the prerequisite and the attribute that needs it", call. = FALSE)
  if (is.character(H)) {
    idx <- match(H, attributes)
    if (anyNA(idx)) stop("hierarchy names an attribute that is not a column of Q: ",
                         paste(utils::head(unique(H[is.na(idx)]), 5), collapse = ", "), call. = FALSE)
    H <- matrix(idx, ncol = 2L)
  }
  if (anyNA(H) || any(H != round(H)) || any(H < 1) || any(H > K))
    stop("hierarchy must name attributes by a column number of Q or by a column name", call. = FALSE)
  H <- unique(matrix(as.integer(H), ncol = 2L))
  if (any(H[, 1L] == H[, 2L])) stop("an attribute cannot be its own prerequisite", call. = FALSE)
  reach <- matrix(FALSE, K, K); reach[H] <- TRUE          # reach[p, c]: p is a prerequisite of c
  for (k in seq_len(K)) reach <- reach | (reach[, k, drop = FALSE] %*% reach[k, , drop = FALSE] > 0)
  if (any(diag(reach))) stop("the hierarchy contains a cycle", call. = FALSE)
  H
}

check_count <- function(x, name, min = 1L, max = Inf) {
  if (length(x) != 1L || is.na(x) || x != round(x) || x < min || x > max)
    stop(sprintf("%s must be a whole number between %s and %s", name, min, max), call. = FALSE)
  as.integer(x)
}

# N x J ideal responses; attributes that were not assessed count as not mastered
ideal_response <- function(alpha, d) {
  A <- alpha; A[is.na(A)] <- 0L
  sweep(A %*% t(d$Q), 2L, d$K_j, "==")
}

# run an expression with a fixed seed and leave the random number stream of the session as it was
with_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) rm(list = ".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  expr
}
