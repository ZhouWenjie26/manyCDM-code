# Reference results by evaluating all profiles (small K only), and small simulated data sets.

sim_data <- function(N, Q, g, s, miss = 0, seed = 1, H = NULL) {
  set.seed(seed)
  J <- nrow(Q); K <- ncol(Q)
  alpha <- matrix(rbinom(N * K, 1, 0.5), N, K)
  if (!is.null(H)) for (r in seq_len(K)) for (h in seq_len(nrow(H))) alpha[, H[h, 2]] <- alpha[, H[h, 2]] * alpha[, H[h, 1]]
  eta <- (alpha %*% t(Q)) == matrix(rowSums(Q), N, J, byrow = TRUE)
  P <- ifelse(eta, matrix(1 - s, N, J, byrow = TRUE), matrix(g, N, J, byrow = TRUE))
  Y <- matrix(rbinom(N * J, 1, P), N, J)
  if (miss > 0) Y[sample(N * J, round(miss * N * J))] <- NA
  list(Y = Y, alpha = alpha)
}

random_Q <- function(J, K, seed = 1, max_attr = 3) {
  set.seed(seed)
  Q <- matrix(0L, J, K)
  for (j in seq_len(J)) Q[j, sample(K, sample(max_attr, 1))] <- 1L
  for (k in seq_len(K)) if (!any(Q[, k] == 1L)) Q[sample(J, 1), k] <- 1L
  Q
}

# For one respondent: the log-likelihood of every admissible profile of the assessed attributes.
brute_one <- function(y, Q, g, s, H = NULL) {
  K <- ncol(Q); obs <- !is.na(y)
  P <- as.matrix(expand.grid(rep(list(0:1), K))); dimnames(P) <- NULL
  if (!is.null(H)) for (h in seq_len(nrow(H))) P <- P[P[, H[h, 2]] <= P[, H[h, 1]], , drop = FALSE]
  assessed <- colSums(Q[obs, , drop = FALSE]) > 0
  if (!any(assessed)) return(list(assessed = assessed))
  P <- unique(P[, assessed, drop = FALSE])                   # admissible profiles of the assessed attributes
  Qa <- Q[obs, assessed, drop = FALSE]
  eta <- (P %*% t(Qa)) == matrix(rowSums(Qa), nrow(P), nrow(Qa), byrow = TRUE)
  pr <- ifelse(eta, matrix(1 - s[obs], nrow(P), sum(obs), byrow = TRUE), matrix(g[obs], nrow(P), sum(obs), byrow = TRUE))
  yy <- matrix(y[obs], nrow(P), sum(obs), byrow = TRUE)
  ll <- rowSums(yy * log(pr) + (1 - yy) * log(1 - pr))
  post <- exp(ll - max(ll)); post <- post / sum(post)
  margin <- prob <- rep(NA_real_, K)
  ka <- which(assessed)
  for (q in seq_along(ka)) {
    margin[ka[q]] <- max(ll[P[, q] == 1]) - max(ll[P[, q] == 0])
    prob[ka[q]] <- sum(post[P[, q] == 1])
  }
  list(P = P, ll = ll, post = post, assessed = assessed, max = max(ll), margin = margin, prob = prob)
}

# log-likelihood of a given profile (NA = not assessed) for one respondent
loglik_profile <- function(y, a, Q, g, s) {
  obs <- !is.na(y); a[is.na(a)] <- 0
  eta <- as.vector(Q %*% a) == rowSums(Q)
  pr <- ifelse(eta, 1 - s, g)
  sum((y * log(pr) + (1 - y) * log(1 - pr))[obs])
}

run_classify <- function(Y, Q, g, s, H = NULL, method = "auto", max_width = 20L, max_entries = 1e5, n_starts = 3L, start = NULL,
                         prefer = NULL) {
  d <- manyCDM:::check_data(Y, Q)
  Hc <- manyCDM:::check_hierarchy(H, d$K, d$attributes)
  ord <- elimination_order(d$Q, Hc)
  manyCDM:::classify(d, g, s, Hc, ord, method, max_width, max_entries, n_starts, 1L, 1L, start = start, final = TRUE, tie_prob = prefer)
}
