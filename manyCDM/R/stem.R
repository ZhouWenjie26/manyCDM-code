# Stochastic EM (StEM) of Ma, Wang and Xu (2026) for the DINA and R-DINA models, adapted from stEM() of
# HighDimenCDM 0.1.0 (Mei, Ma, Wang and Xu; GPL-3) as in our re-implementation stem_ma2026 (R/stem.R, stem_cdm()).
# With model = "DINA" and the same seed, fit_stem() gives the same result as stem_cdm(Y, Q, model = "DINA", seed),
# whose defaults it keeps (package M-step rules and conditional prior, eps1 = 2, eps2 = 0.4, batches of 20, window of
# 10 batches, at most 50 burn-in and 50 kept batches).

check_positive <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0) stop(name, " must be a positive number", call. = FALSE)
  x
}

# batch-means variance of every parameter over the n batches in `ip` (HighDimenCDM::batch.var)
stem_batch_var <- function(ip, n) {
  npar <- nrow(ip[[1L]])
  batch_means <- matrix(vapply(ip, rowMeans, numeric(npar)), npar)
  grand_mean <- rowMeans(do.call(cbind, ip))
  rowMeans((batch_means - grand_mean)^2) / (n - 1)
}

# mean squared Geweke z statistic of the item parameters over the batches in `ip` (0 when no z is finite)
stem_geweke <- function(ip, frac1 = 0.1, frac2 = 0.5) {
  chain <- coda::mcmc(t(do.call(cbind, ip)))
  z <- suppressWarnings(coda::geweke.diag(chain, frac1 = frac1, frac2 = frac2)$z)
  z <- z[is.finite(z)]
  if (length(z)) sum(z^2) / length(z) else 0
}

#' Fit the DINA or the R-DINA model by stochastic EM
#'
#' Classifies the respondents and estimates the item parameters by the
#' stochastic EM (StEM) algorithm of Ma, Wang and Xu (2026). The code is
#' adapted from HighDimenCDM 0.1.0 (Mei, Ma, Wang and Xu), which implements
#' the StEM algorithm of Ma, Wang and Xu (2026), to the DINA and R-DINA
#' models and to missing responses. The defaults are those of HighDimenCDM
#' 0.1.0.
#'
#' @section Algorithm:
#' Each iteration has an M-step and an S-step. The M-step sets the item
#' parameters from the current profiles. The S-step draws every attribute
#' of every respondent once, attribute by attribute, given the responses and
#' the respondent's other attributes. The prior probability of mastery is
#' the proportion of masters among the respondents who have the same other
#' attributes, the respondent included; a proportion of 0 or 1 is replaced
#' by 0.05 or 0.95. Unanswered items are left out of both steps.
#'
#' In the first profile, an attribute is mastered with probability equal to
#' the proportion correct on the answered items that require it. The first
#' `warmup` iterations are discarded. The iterations then come in batches of
#' `batch_size`. During the burn-in, a window of `window_batches` batches
#' moves forward one batch at a time until the mean squared Geweke z
#' statistic of the item parameters (first 10 percent of the window against
#' the last 50 percent) is below `geweke_bound`, or until
#' `max_burn_in_batches` batches have been added. Batches are then added to
#' the window until N times the largest batch-means variance of the item
#' parameters is below `variance_bound`, or until the window holds
#' `max_kept_batches` batches. The estimates are averages over the
#' iterations of these kept batches.
#'
#' @section M-step:
#' Under the DINA model, the guessing parameter \eqn{g_j} of item \eqn{j}
#' is the proportion correct among the answered responses of the respondents
#' who lack a required attribute, and \eqn{1 - s_j} is the proportion
#' correct among the answered responses of the other respondents. Both are
#' kept in \[1e-4, 1 - 1e-4\]. When \eqn{g_j > 1 - s_j}, both parameters are
#' set to 0.4. When nobody masters all required attributes of the item,
#' \eqn{g_j = \max(m_j, 0.3)} and \eqn{1 - s_j = \min(m_j + 0.4, 0.8)}, where
#' \eqn{m_j} is the proportion correct on the item; when everybody does,
#' \eqn{g_j = \max(m_j - 0.4, 0.1)} and \eqn{1 - s_j = \max(m_j, 0.6)}. These
#' are the rules of HighDimenCDM 0.1.0.
#'
#' Under the R-DINA model, all items share one error rate \eqn{\phi}, the
#' guessing and the slipping parameter of every item. \eqn{\phi} is the
#' number of mismatches between ideal and observed responses (correct
#' responses of respondents who lack a required attribute, incorrect
#' responses of the others) divided by the number of answered responses,
#' both summed over all items. It is kept in \[1e-4, 0.499\]; the upper bound
#' is that of [fit_cdm()]. The counts are pooled over the items, so the
#' rules for items that nobody or everybody masters are not needed, and the
#' upper bound takes the place of the rule for \eqn{g_j > 1 - s_j}.
#'
#' @section Classification:
#' An attribute is classified as mastered when it was drawn as mastered in
#' more than half of the kept iterations. Attributes that no answered item
#' of a respondent requires are drawn from the prior alone; `assessed`
#' marks the others.
#'
#' @inheritParams fit_cdm
#' @param seed Seed of the random draws. The function uses the default
#'   generator of R and leaves the random number stream of the session as
#'   it was.
#' @param warmup Number of iterations discarded before the first batch.
#' @param batch_size Number of iterations in a batch.
#' @param window_batches Number of batches in the window of the burn-in
#'   rule, and the smallest number of kept batches. At least 2.
#' @param geweke_bound Bound of the burn-in rule on the mean squared Geweke
#'   z statistic (`eps1` of HighDimenCDM; Ma et al., 2026, use 2.5 in the
#'   text).
#' @param variance_bound Bound of the length rule on N times the largest
#'   batch-means variance (`eps2` of HighDimenCDM; Ma et al., 2026, use 0.1
#'   in the text).
#' @param max_burn_in_batches Largest number of batches added during the
#'   burn-in.
#' @param max_kept_batches Largest number of kept batches.
#' @param verbose Print the progress of the burn-in and of the length rule.
#'
#' @return An object of class `fit_stem`, a list with
#' \item{alpha}{classifications, respondents by attributes, 1 = mastered,
#'   0 = not mastered}
#' \item{prob}{probability of mastery: the proportion of kept iterations in
#'   which the attribute was drawn as mastered}
#' \item{g, s}{guessing and slipping parameters; under the R-DINA model all
#'   equal to `phi`}
#' \item{phi}{error rate (R-DINA model only)}
#' \item{assessed}{`TRUE` when at least one answered item of the respondent
#'   requires the attribute}
#' \item{iterations}{number of iterations, warm-up included}
#' \item{converged}{`TRUE` when both the burn-in rule and the length rule
#'   were met}
#' \item{chain}{a list with `warmup`, `burn_in` and `kept` (numbers of
#'   iterations), `batches` (number of kept batches), `geweke` (mean squared
#'   Geweke z statistic at the end of the burn-in), `burn_in_rule_met`,
#'   `batch_variance` (N times the largest batch-means variance at the end)
#'   and `length_rule_met`}
#' \item{seconds}{computing time}
#' The object also holds the data and the settings.
#'
#' @references
#' Ma, W., Wang, K., & Xu, G. (2026). A stochastic expectation-maximization
#' algorithm for high dimensional cognitive diagnosis models.
#' *Behaviormetrika*. \doi{10.1007/s41237-026-00311-x}
#'
#' Mei, Y., Ma, W., Wang, K., & Xu, G. (2026). *HighDimenCDM: Stochastic EM
#' algorithm for high-dimensional cognitive diagnosis models* (R package
#' version 0.1.0). \url{https://CRAN.R-project.org/package=HighDimenCDM}
#'
#' Nájera, P., Abad, F. J., Chiu, C.-Y., & Sorrel, M. A. (2023). The
#' restricted DINA model: A comprehensive cognitive diagnostic model for
#' classroom-level assessments. *Journal of Educational and Behavioral
#' Statistics, 48*(6), 719-749.
#'
#' @examples
#' set.seed(1)
#' Q <- rbind(diag(4), diag(4), c(1, 1, 0, 0), c(0, 1, 1, 0), c(0, 0, 1, 1))
#' alpha <- matrix(rbinom(200 * 4, 1, 0.5), 200, 4)
#' eta <- (alpha %*% t(Q)) == matrix(rowSums(Q), 200, nrow(Q), byrow = TRUE)
#' Y <- matrix(rbinom(length(eta), 1, ifelse(eta, 0.9, 0.1)), 200)
#' fit <- fit_stem(Y, Q)
#' fit
#' fit_stem(Y, Q, model = "RDINA")$phi
#' @export
fit_stem <- function(Y, Q, model = c("DINA", "RDINA"), seed = 1L, warmup = 20L, batch_size = 20L,
                     window_batches = 10L, geweke_bound = 2, variance_bound = 0.4, max_burn_in_batches = 50L,
                     max_kept_batches = 50L, verbose = FALSE) {
  cl <- match.call()
  model <- match.arg(model)
  d <- check_data(Y, Q)
  seed <- check_count(seed, "seed", 0L, .Machine$integer.max)
  warmup <- check_count(warmup, "warmup", 0L)
  batch_size <- check_count(batch_size, "batch_size")
  window_batches <- check_count(window_batches, "window_batches", 2L)
  max_burn_in_batches <- check_count(max_burn_in_batches, "max_burn_in_batches", 0L)
  max_kept_batches <- check_count(max_kept_batches, "max_kept_batches", window_batches)
  check_positive(geweke_bound, "geweke_bound")
  check_positive(variance_bound, "variance_bound")
  if (!any(d$obs)) stop("Y has no answered responses", call. = FALSE)
  N <- d$N; J <- d$J; K <- d$K
  K_j <- as.integer(d$K_j)
  if (any(K_j > 20L)) stop("items that require more than 20 attributes are not supported", call. = FALSE)
  t0 <- proc.time()[[3L]]

  # the default generator with `seed`; the stream of the session is restored on exit
  old_seed <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old_seed)) rm(list = ".Random.seed", envir = globalenv())
          else assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

  req <- lapply(seq_len(J), function(j) which(d$Q[j, ] == 1L) - 1L)
  n_groups <- 2L^K_j
  group_offset <- as.integer(c(0, cumsum(n_groups))[seq_len(J)])
  # first profile: an attribute is mastered when the proportion correct on the answered items requiring it exceeds U(0, 1)
  num_correct <- d$Y0 %*% d$Q; num_answered <- d$obs %*% d$Q
  p_correct <- ifelse(num_answered > 0, num_correct / pmax(num_answered, 1), 0.5)
  alpha <- matrix(as.integer(p_correct >= matrix(stats::runif(N * K), N, K)), N, K)
  G <- stem_groups_cpp(alpha, req)
  P <- rep(0.5, sum(n_groups))
  mcode <- if (model == "DINA") 1L else 2L
  run <- function(n_iter) stem_iterate_cpp(d$Y, alpha, G, req, group_offset, K_j, mcode, P, n_iter)
  # alpha, G and P are updated in place by stem_iterate_cpp

  invisible(run(warmup))
  # burn-in: a window of batches moves forward until the Geweke rule is met
  ip <- sums <- vector("list", 0L)
  for (m in seq_len(window_batches)) {
    x <- run(batch_size)
    ip[[m]] <- x$ip; sums[[m]] <- x$alpha_sum
  }
  geweke <- stem_geweke(ip)
  burn_in <- 0L; m <- window_batches
  while (geweke >= geweke_bound && m < window_batches + max_burn_in_batches) {
    x <- run(batch_size)
    ip <- c(ip[-1L], list(x$ip)); sums <- c(sums[-1L], list(x$alpha_sum))
    geweke <- stem_geweke(ip)
    burn_in <- burn_in + batch_size; m <- m + 1L
    if (verbose) cat(sprintf("burn-in batch %d: mean squared Geweke z = %.3f\n", m, geweke))
  }
  # length: batches are added until the batch-means variance rule is met
  n <- window_batches
  batch_variance <- max(stem_batch_var(ip, n) * N)
  while (batch_variance >= variance_bound && n < max_kept_batches) {
    x <- run(batch_size)
    n <- n + 1L
    ip[[n]] <- x$ip; sums[[n]] <- x$alpha_sum
    batch_variance <- max(stem_batch_var(ip, n) * N)
    if (verbose) cat(sprintf("kept batch %d: N x largest batch variance = %.3f\n", n, batch_variance))
  }

  # estimates: averages over the kept iterations
  ip_all <- do.call(cbind, ip)
  est <- rowMeans(ip_all)
  kept <- ncol(ip_all)
  prob <- Reduce(`+`, sums) / kept
  alpha_hat <- (prob > 0.5) * 1L
  phi <- NULL
  if (model == "DINA") {
    g <- est[seq(1L, 2L * J, 2L)]; s <- 1 - est[seq(2L, 2L * J, 2L)]
  } else {
    phi <- est[1L]; g <- s <- rep(phi, J)
  }
  chain <- list(warmup = warmup, burn_in = burn_in, kept = kept, batches = n,
                geweke = geweke, burn_in_rule_met = geweke < geweke_bound,
                batch_variance = batch_variance, length_rule_met = batch_variance < variance_bound)
  dn <- list(d$persons, d$attributes)
  dimnames(alpha_hat) <- dimnames(prob) <- dn
  assessed <- d$assessed; dimnames(assessed) <- dn
  Yn <- d$Y; dimnames(Yn) <- list(d$persons, d$items)
  Qn <- d$Q; dimnames(Qn) <- list(d$items, d$attributes)
  structure(list(
    model = model, alpha = alpha_hat, prob = prob, g = stats::setNames(g, d$items), s = stats::setNames(s, d$items),
    phi = phi, assessed = assessed,
    iterations = warmup + burn_in + kept, converged = chain$burn_in_rule_met && chain$length_rule_met, chain = chain,
    settings = list(seed = seed, warmup = warmup, batch_size = batch_size, window_batches = window_batches,
                    geweke_bound = geweke_bound, variance_bound = variance_bound,
                    max_burn_in_batches = max_burn_in_batches, max_kept_batches = max_kept_batches),
    Y = Yn, Q = Qn, N = N, J = J, K = K, seconds = proc.time()[[3L]] - t0, call = cl),
    class = "fit_stem")
}

#' @rdname fit_stem
#' @param x A fit from `fit_stem()`.
#' @param n Largest number of table rows to print.
#' @param ... Not used.
#' @export
print.fit_stem <- function(x, n = 20L, ...) {
  ch <- x$chain
  miss <- mean(is.na(x$Y))
  cat(if (x$model == "RDINA") "R-DINA" else "DINA", " model, stochastic EM (StEM)\n", sep = "")
  print_lines(c(
    Respondents = format(x$N), Items = format(x$J), Attributes = format(x$K),
    if (miss > 0) c("Missing responses" = paste0(num(100 * miss, 1), "%")),
    Iterations = sprintf("%d (warm-up %d, burn-in %d, kept %d)", x$iterations, ch$warmup, ch$burn_in, ch$kept),
    "Burn-in rule" = sprintf("%s (mean squared Geweke z %s, bound %s)", if (ch$burn_in_rule_met) "met" else "not met",
                             num(ch$geweke, 2), format(x$settings$geweke_bound)),
    "Length rule" = sprintf("%s (N x largest batch variance %s, bound %s)", if (ch$length_rule_met) "met" else "not met",
                            num(ch$batch_variance), format(x$settings$variance_bound)),
    if (x$model == "RDINA") c("Error rate" = num(x$phi)) else c("Mean guessing" = num(mean(x$g)), "Mean slipping" = num(mean(x$s)))))
  cat("\n")
  n_assessed <- colSums(x$assessed)
  tab <- data.frame(attribute = colnames(x$alpha), assessed = n_assessed,
                    mastered = round(colSums(x$alpha * x$assessed) / n_assessed, 3), row.names = NULL,
                    stringsAsFactors = FALSE)
  print_table(tab, n, "attributes")
  invisible(x)
}
