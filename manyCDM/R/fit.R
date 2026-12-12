# Joint maximum likelihood estimation of the DINA and R-DINA models.

# Item parameters from counts, as posterior modes under the prior Beta(a + 1, b + 1) on every parameter.
#   n0, c0: answered responses of respondents classified as lacking an attribute of the item, and the correct ones
#   n1, c1: answered responses of the other respondents, and the incorrect ones
# When g + s would reach 1, the same criterion is maximized on the boundary g + s = 1 - eps (it is concave there).
update_items <- function(n0, c0, n1, c1, a, b, eps = 1e-3) {
  g <- (c0 + a) / (n0 + a + b); s <- (c1 + a) / (n1 + a + b)
  g <- pmin(pmax(g, 1e-8), 1 - 1e-8); s <- pmin(pmax(s, 1e-8), 1 - 1e-8)   # only reached without a prior
  boundary <- which(g + s > 1 - eps)
  for (j in boundary) {
    f <- function(gg) {
      ss <- 1 - eps - gg
      (c0[j] + a) * log(gg) + (n0[j] - c0[j] + b) * log(1 - gg) + (c1[j] + a) * log(ss) + (n1[j] - c1[j] + b) * log(1 - ss)
    }
    g[j] <- stats::optimize(f, c(1e-8, 1 - eps - 1e-8), maximum = TRUE, tol = 1e-12)$maximum
    s[j] <- 1 - eps - g[j]
  }
  list(g = g, s = s, boundary = boundary)
}

# Classification of all respondents at fixed item parameters (see src/classify.cpp).
# start: N x K profiles to continue from (a profile is replaced only when the new one has a larger log-likelihood);
# without it the search uses the data-based start and n_starts - 1 random starts. final: also return the margins
# and the probabilities of the sum form. margins: return the margins. tie_prob: for each attribute, the probability
# that it takes the value 1 at a tie (without it a tie keeps the attribute off); with it the best values are read
# again, so `start` is used only by the search. options(manyCDM.item_move = FALSE) switches the item move of the search off; this is not part of
# the interface and serves only to measure what the move contributes.
classify <- function(d, g, s, H, ord, method, max_width, max_entries, n_starts, seed, n_cores, start = NULL, final = FALSE,
                     margins = final, tie_prob = NULL) {
  st <- if (is.null(start)) matrix(0L, 0L, 0L) else { start[is.na(start)] <- 0L; start }
  out <- classify_cpp(d$Y, d$Q, g, s, H, ord$rank, st, match(method, c("auto", "elimination", "search")) - 1L,
                      max_width, max_entries, n_starts, seed, margins, final,
                      isTRUE(getOption("manyCDM.item_move", TRUE)), n_cores,
                      if (is.null(tie_prob)) numeric(0) else as.numeric(tie_prob))
  if (out$status != 0L)
    stop("a part of the attribute graph is wider than max_width (", max_width, ") or needs more than max_entries (",
         format(max_entries, scientific = FALSE), ") table entries; use method = \"auto\" or raise the bounds", call. = FALSE)
  out
}

#' Fit the DINA or the R-DINA model with many attributes
#'
#' Classifies the respondents and estimates the item parameters by joint
#' maximum likelihood. No step evaluates all attribute profiles, so the
#' number of attributes is not limited by the number of profiles.
#'
#' @section Classification:
#' For each respondent, the attributes required by the answered items form a
#' graph in which two attributes are joined when an answered item requires
#' both. The connected parts of this graph are classified separately. A part
#' is classified by attribute elimination, which finds the best profile,
#' when the width of the elimination order on it is at most `max_width` and
#' its tables have at most `max_entries` entries. Otherwise it is classified
#' by structured local search: single attributes
#' are changed as long as that increases the log-likelihood, and when no
#' single change helps, all missing attributes of one answered item are
#' switched on together, for the item with the largest gain. The search runs
#' from `n_starts` starting profiles and the best result is kept. The first
#' start takes an attribute as mastered when more than half of the responses
#' to the items that require it are correct; the others are random.
#'
#' @section Estimation:
#' Under the R-DINA model the classification does not depend on the error
#' rate and is the classification with the fewest mismatches between ideal
#' and observed responses. Under the DINA model the fit starts from that
#' classification and alternates two steps: the item parameters are set to
#' their posterior modes given the classifications, and every respondent is
#' classified again given the item parameters. A classification is replaced
#' only when its log-likelihood increases; after the first classification
#' the search continues from the current profile. The iteration stops when
#' no classification changes.
#'
#' @section Separated attributes and ties:
#' An attribute of a respondent is separated when the fewest mismatches
#' between ideal and observed responses that a profile with the attribute
#' can reach differ from the fewest that a profile without it can reach.
#' This count is the same under both models. In searched parts an
#' attribute is separated when changing it alone changes the number of
#' mismatches. The index marks classifications with too little evidence;
#' it is not used to classify.
#'
#' When the two classifications of an attribute have the same
#' log-likelihood, `ties` decides which one is reported, and the reported
#' profile is still a best one. With `"majority"` the attribute takes
#' the classification of the majority of the respondents for whom it is
#' separated (not mastered when the two are equally frequent or no
#' respondent is separated). With `"random"` each classification has
#' probability one half. With `"prevalence"` the attribute is taken as
#' mastered with a probability equal to the proportion of masters among
#' the respondents for whom it is separated. With `"not_mastered"` it is
#' taken as not mastered, as in version 0.2.0. The draws depend only on
#' `seed`. Under the R-DINA model a tie occurs for every attribute that
#' is not separated; under the DINA model the item parameters decide such
#' an attribute, and a tie is rare.
#'
#' @section Hierarchy:
#' With a hierarchy, only profiles in which every mastered attribute has all
#' its prerequisites are considered. A prerequisite pair joins its two
#' attributes in the graph, so a hierarchy can increase the width.
#'
#' @param Y Responses, respondents in rows and items in columns, entries 0,
#'   1 or `NA` for an item the respondent did not answer.
#' @param Q Q-matrix, items in rows and attributes in columns, entries 0
#'   and 1. Every item must require at least one attribute.
#' @param model `"DINA"` (guessing and slipping parameter for every item) or
#'   `"RDINA"` (one error rate for all items).
#' @param hierarchy Optional attribute hierarchy: two columns, the
#'   prerequisite and the attribute that needs it, by column number or column
#'   name of `Q`.
#' @param method `"auto"` chooses attribute elimination or search for each
#'   part by `max_width` and `max_entries`. `"elimination"` uses elimination
#'   for all parts and stops with an error when a part exceeds one of the
#'   two bounds. `"search"` uses the search for all parts.
#' @param max_width Largest width for which a part is classified by
#'   attribute elimination. The largest table has \eqn{2^{u + 1}} entries
#'   for width \eqn{u}, so this bound limits the memory. At most 25.
#' @param max_entries Largest number of table entries of one pass for which
#'   a part is classified by attribute elimination: the sum of
#'   \eqn{2^{u_k + 1}} over the attributes of the part, where \eqn{u_k} is
#'   the number of neighbours of attribute \eqn{k} when it is removed. The
#'   computing time is proportional to this number, so this bound limits the
#'   time. With the default, one fit takes about 30 seconds per 1000
#'   respondents on one core when every respondent reaches the bound.
#' @param ties How a tie between the two classifications of an attribute
#'   is decided: `"majority"`, `"random"`, `"prevalence"` or
#'   `"not_mastered"`; see the section on ties.
#' @param n_starts Number of starting profiles of the search.
#' @param prior The two parameters of the beta prior on every item
#'   parameter, each at least 1. The default is the Beta(1.5, 2.5) prior of
#'   Nájera et al. (2025). `c(1, 1)` gives estimates without a prior, which
#'   are kept away from 0 and 1 by 1e-8.
#' @param max_iter Largest number of iterations under the DINA model.
#' @param seed Seed of the random starts and of the random decisions of
#'   ties. The random number stream of the session is not used.
#' @param n_cores Number of threads for the classification.
#' @param verbose Print the progress of the iteration.
#'
#' @return An object of class `fit_cdm`, a list with
#' \item{alpha}{classifications, respondents by attributes, 1 = mastered,
#'   0 = not mastered, `NA` = not assessed (none of the answered items
#'   requires the attribute)}
#' \item{g, s}{guessing and slipping parameters; under the R-DINA model all
#'   equal to `phi`}
#' \item{phi}{error rate (R-DINA model only)}
#' \item{separated}{`TRUE` when the attribute is separated for the
#'   respondent, `FALSE` when it is not, `NA` when it is not assessed}
#' \item{prevalence}{for every attribute, the proportion classified as
#'   masters among the respondents for whom it is separated}
#' \item{margin}{for every assessed attribute, the log-likelihood of the
#'   best profile with the attribute minus that of the best profile without
#'   it; 0 when the two classifications fit equally well, and the
#'   attribute is then classified as `ties` says. In searched parts: the
#'   loss in log-likelihood when the
#'   attribute alone is changed, with the same sign}
#' \item{prob}{probability of mastery of every attribute given the
#'   responses, with all admissible profiles of the assessed attributes
#'   equally likely beforehand; `NA` in searched parts}
#' \item{profile_prob}{posterior probability of the reported profile; `NA`
#'   for respondents with a searched part}
#' \item{exact}{`TRUE` for attributes classified by attribute elimination,
#'   `FALSE` for attributes classified by search}
#' \item{loglik, loglik_i}{log-likelihood at the reported classifications,
#'   in total and by respondent}
#' \item{criterion}{`loglik` plus the log prior density of the item
#'   parameters, the quantity that the estimation maximizes}
#' \item{iterations, converged}{number of iterations and whether the
#'   classifications stopped changing}
#' \item{boundary}{items whose estimates lie on the boundary g + s = 1}
#' \item{order}{the result of [elimination_order()]}
#' \item{width}{width of the order on each respondent's graph (`NA` with
#'   `method = "search"`)}
#' \item{entries}{number of table entries of one pass over the parts of
#'   each respondent's graph that were classified by elimination}
#' The object also holds the data and the settings.
#'
#' @references
#' Nájera, P., Abad, F. J., Chiu, C.-Y., & Sorrel, M. A. (2023). The
#' restricted DINA model: A comprehensive cognitive diagnostic model for
#' classroom-level assessments. *Journal of Educational and Behavioral
#' Statistics, 48*(6), 719-749.
#'
#' Nájera, P., Sorrel, M. A., Chiu, C.-Y., & Abad, F. J. (2025).
#' Variable-length cognitive diagnostic computerized adaptive testing in
#' small-scale assessments. *Journal of Educational and Behavioral
#' Statistics, 51*(4), 908-937.
#'
#' @examples
#' set.seed(1)
#' Q <- rbind(diag(4), diag(4), c(1, 1, 0, 0), c(0, 1, 1, 0), c(0, 0, 1, 1))
#' alpha <- matrix(rbinom(200 * 4, 1, 0.5), 200, 4)
#' eta <- (alpha %*% t(Q)) == matrix(rowSums(Q), 200, nrow(Q), byrow = TRUE)
#' Y <- matrix(rbinom(length(eta), 1, ifelse(eta, 0.9, 0.1)), 200)
#' fit <- fit_cdm(Y, Q)
#' fit
#' coef(fit)
#' fit_cdm(Y, Q, model = "RDINA")
#' fit_cdm(Y, Q, hierarchy = cbind(1, 2))
#' @export
fit_cdm <- function(Y, Q, model = c("DINA", "RDINA"), hierarchy = NULL,
                    method = c("auto", "elimination", "search"),
                    ties = c("majority", "random", "prevalence", "not_mastered"), max_width = 20L, max_entries = 1e5,
                    n_starts = 3L, prior = c(1.5, 2.5), max_iter = 200L, seed = 1L, n_cores = 1L, verbose = FALSE) {
  call <- match.call()
  model <- match.arg(model); method <- match.arg(method); ties <- match.arg(ties)
  d <- check_data(Y, Q)
  H <- check_hierarchy(hierarchy, d$K, d$attributes)
  max_width <- check_count(max_width, "max_width", 0L, 25L)
  if (!is.numeric(max_entries) || length(max_entries) != 1L || is.na(max_entries) || max_entries < 2)
    stop("max_entries must be a number of at least 2", call. = FALSE)
  n_starts <- check_count(n_starts, "n_starts")
  max_iter <- check_count(max_iter, "max_iter")
  n_cores <- check_count(n_cores, "n_cores")
  seed <- check_count(seed, "seed", 0L, .Machine$integer.max)
  if (!is.numeric(prior) || length(prior) != 2L || anyNA(prior) || any(prior < 1))
    stop("prior must hold the two parameters of a beta distribution, each at least 1", call. = FALSE)
  a <- prior[1L] - 1; b <- prior[2L] - 1
  t0 <- proc.time()[[3L]]
  J <- d$J; eps <- 1e-3
  ord <- elimination_order(d$Q, H)
  run <- function(g, s, start = NULL, final = FALSE, ...)
    classify(d, g, s, H, ord, method, max_width, max_entries, n_starts, seed, n_cores, start, final, ...)

  # the classification under the R-DINA model, which does not depend on the error rate; its margins, in responses,
  # tell which attributes are separated (one response is worth log 4 at an error rate of 0.2)
  first <- run(rep(0.2, J), rep(0.2, J), margins = TRUE)
  alpha <- first$alpha
  separated <- abs(first$margin) > log(4) / 2
  phi <- NULL; boundary <- integer(0); iterations <- 1L; converged <- TRUE
  n_obs <- colSums(d$obs)
  if (model == "RDINA") {
    mism <- sum(d$obs & (ideal_response(alpha, d) != (d$Y0 == 1L)))
    phi <- min((mism + a) / (sum(n_obs) + a + b), 0.5 - eps)
    phi <- max(phi, 1e-8)
    g <- s <- rep(phi, J)
  } else {
    converged <- FALSE
    for (it in seq_len(max_iter)) {
      eta <- ideal_response(alpha, d)
      n1 <- colSums(eta & d$obs); n0 <- n_obs - n1
      c1 <- colSums(eta & d$obs & d$Y0 == 0L); c0 <- colSums(!eta & d$obs & d$Y0 == 1L)
      up <- update_items(n0, c0, n1, c1, a, b, eps); g <- up$g; s <- up$s; boundary <- up$boundary
      new <- run(g, s, start = alpha)$alpha
      changed <- sum(rowSums(new != alpha, na.rm = TRUE) > 0L)
      alpha <- new; iterations <- it
      if (verbose) cat(sprintf("iteration %3d  respondents reclassified %d\n", it, changed))
      if (changed == 0L) { converged <- TRUE; break }
    }
    if (!converged)
      warning("the classifications were still changing after ", max_iter, " iterations; raise max_iter", call. = FALSE)
  }

  # ties: by default the classification of the majority of the respondents for whom the attribute is separated
  n_sep <- colSums(separated, na.rm = TRUE)
  prevalence <- colSums(separated & alpha == 1L, na.rm = TRUE) / n_sep
  tie_prob <- switch(ties,
    majority = as.numeric(!is.na(prevalence) & prevalence > 0.5),
    random = rep(0.5, d$K),
    prevalence = ifelse(is.na(prevalence), 0.5, prevalence),
    not_mastered = NULL)
  fin <- run(g, s, start = alpha, final = TRUE, tie_prob = tie_prob)
  searched <- fin$parts_search > 0L
  profile_prob <- exp(fin$logpost); profile_prob[searched] <- NA_real_
  loglik <- sum(fin$loglik)
  log_prior <- if (model == "RDINA") a * log(phi) + b * log(1 - phi)
               else sum(a * log(g) + b * log(1 - g) + a * log(s) + b * log(1 - s))
  dn <- list(d$persons, d$attributes)
  for (nm in c("alpha", "margin", "prob", "exact")) dimnames(fin[[nm]]) <- dn
  dimnames(separated) <- dn
  assessed <- d$assessed; dimnames(assessed) <- dn
  Yn <- d$Y; dimnames(Yn) <- list(d$persons, d$items)
  Qn <- d$Q; dimnames(Qn) <- list(d$items, d$attributes)
  structure(list(
    model = model, alpha = fin$alpha, g = stats::setNames(g, d$items), s = stats::setNames(s, d$items), phi = phi,
    assessed = assessed, separated = separated, prevalence = stats::setNames(prevalence, d$attributes),
    margin = fin$margin, prob = fin$prob, profile_prob = profile_prob, exact = fin$exact,
    loglik = loglik, loglik_i = fin$loglik, criterion = loglik + log_prior,
    iterations = iterations, converged = converged, boundary = boundary,
    order = ord, width = fin$width, entries = fin$entries, n_parts = fin$parts, n_parts_search = fin$parts_search,
    hierarchy = if (nrow(H)) H else NULL, method = method, ties = ties, max_width = max_width, max_entries = max_entries,
    n_starts = n_starts,
    prior = prior, seed = seed, Y = Yn, Q = Qn, N = d$N, J = d$J, K = d$K,
    seconds = proc.time()[[3L]] - t0, call = call),
    class = "fit_cdm")
}
