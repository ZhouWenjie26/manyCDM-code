# Indices computed from a fitted model: accuracy and consistency of the classifications, and item fit.

#' Accuracy and consistency of the classifications
#'
#' Computes attribute-level and pattern-level accuracy and attribute-level
#' consistency from the probabilities of mastery of a fitted model.
#'
#' Let \eqn{p_{ik}} be the probability that respondent \eqn{i} masters
#' attribute \eqn{k} given the responses (`fit$prob`). The probability that
#' the reported classification is correct is \eqn{p_{ik}} for an attribute
#' reported as mastered and \eqn{1 - p_{ik}} otherwise. `accuracy` is the
#' mean of this probability over the respondents (Wang et al., 2015), and
#' `consistency` is the mean of \eqn{p_{ik}^2 + (1 - p_{ik})^2}, the
#' probability that two classifications drawn with these probabilities
#' agree. Pattern accuracy is the mean posterior probability of the reported
#' profile (`fit$profile_prob`).
#'
#' The probabilities exist only for attributes classified by attribute
#' elimination. An attribute enters for the respondents who were assessed on
#' it and for whom it was classified by elimination (column `n`); a
#' respondent enters the pattern accuracy when all parts of the respondent's
#' graph were classified by elimination.
#'
#' @param fit A fit from [fit_cdm()].
#' @return An object of class `cdm_reliability`, a list with
#'   \item{attribute}{data frame with the columns `attribute`, `n`,
#'     `accuracy` and `consistency`}
#'   \item{pattern_accuracy}{pattern-level accuracy}
#'   \item{n_pattern}{number of respondents in the pattern-level accuracy}
#' @references
#' Wang, W., Song, L., Chen, P., Meng, Y., & Ding, S. (2015). Attribute-level
#' and pattern-level classification consistency and accuracy indices for
#' cognitive diagnostic assessment. *Journal of Educational Measurement,
#' 52*(4), 457-476.
#' @examples
#' set.seed(1)
#' Q <- rbind(diag(4), diag(4), c(1, 1, 0, 0), c(0, 1, 1, 0), c(0, 0, 1, 1))
#' alpha <- matrix(rbinom(200 * 4, 1, 0.5), 200, 4)
#' eta <- (alpha %*% t(Q)) == matrix(rowSums(Q), 200, nrow(Q), byrow = TRUE)
#' Y <- matrix(rbinom(length(eta), 1, ifelse(eta, 0.9, 0.1)), 200)
#' cdm_reliability(fit_cdm(Y, Q))
#' @export
cdm_reliability <- function(fit) {
  if (!inherits(fit, "fit_cdm")) stop("fit must come from fit_cdm()", call. = FALSE)
  p <- fit$prob; a <- fit$alpha
  if (all(is.na(p)))
    stop("no attribute was classified by attribute elimination, so there are no probabilities of mastery", call. = FALSE)
  correct <- ifelse(a == 1L, p, 1 - p)
  attribute <- data.frame(attribute = colnames(a), n = colSums(!is.na(correct)),
                          accuracy = colMeans(correct, na.rm = TRUE),
                          consistency = colMeans(p^2 + (1 - p)^2, na.rm = TRUE),
                          row.names = NULL, stringsAsFactors = FALSE)
  attribute$accuracy[attribute$n == 0L] <- NA_real_; attribute$consistency[attribute$n == 0L] <- NA_real_
  structure(list(attribute = attribute, pattern_accuracy = mean(fit$profile_prob, na.rm = TRUE),
                 n_pattern = sum(!is.na(fit$profile_prob)), N = fit$N),
            class = "cdm_reliability")
}

#' @export
print.cdm_reliability <- function(x, n = 20L, ...) {
  cat("Accuracy and consistency of the classifications\n")
  print_lines(c("Respondents (pattern)" = format(x$n_pattern),
                "Pattern accuracy" = num(x$pattern_accuracy),
                "Mean accuracy" = num(mean(x$attribute$accuracy, na.rm = TRUE)),
                "Mean consistency" = num(mean(x$attribute$consistency, na.rm = TRUE))))
  cat("\n")
  tab <- x$attribute
  tab$accuracy <- round(tab$accuracy, 3); tab$consistency <- round(tab$consistency, 3)
  print_table(tab, n, "attributes")
  invisible(x)
}

#' Item fit by the residual association of item pairs
#'
#' Compares the observed association of every pair of items with the
#' association expected under the fitted model, and summarizes the residuals
#' by item and over the test.
#'
#' The expected response probability of a respondent to an item is
#' \eqn{1 - s_j} when the reported profile has all attributes of the item
#' and \eqn{g_j} otherwise. For every pair of items, the 2 x 2 table of the
#' respondents who answered both is compared with the table expected from
#' these probabilities. `r` is the residual of the transformed correlation
#' \eqn{(n_{11} n_{00} - n_{10} n_{01}) / (n_{11} n_{00} + n_{10} n_{01})}
#' and `log_or` the residual of the log odds ratio (Chen et al., 2013).
#' `srmsr` is the root mean square of `r` over the pairs.
#'
#' When respondents answer only part of the items, a pair rests on few
#' respondents and `srmsr` is large even for a correct model. `srmsr_null`
#' is therefore the mean `srmsr` of data sets simulated from the fitted
#' model with the same missing responses, and `srmsr_excess` is `srmsr`
#' minus `srmsr_null`.
#'
#' @param fit A fit from [fit_cdm()].
#' @param calibrate Whether to compute `srmsr_null`: `"auto"` (when the
#'   median number of respondents per pair is below 2000), `"yes"` or `"no"`.
#' @param n_calib Number of simulated data sets.
#' @param min_pairs Pairs answered by fewer respondents are left out.
#' @param seed Seed of the simulation. The random number stream of the
#'   session is left as it was.
#' @return An object of class `cdm_itemfit`, a list with
#'   \item{srmsr, srmsr_null, srmsr_excess}{test-level indices}
#'   \item{item}{data frame with one row per item: observed and expected
#'     proportion correct (`p_obs`, `p_exp`), largest absolute residuals
#'     (`max_log_or`, `max_r`), mean absolute `r` (`mean_r`) and the number
#'     of respondents (`n`)}
#'   \item{r, log_or}{item by item matrices of the residuals}
#'   \item{n_pair}{item by item matrix of the number of respondents}
#' @references
#' Chen, J., de la Torre, J., & Zhang, Z. (2013). Relative and absolute fit
#' evaluation in cognitive diagnosis modeling. *Journal of Educational
#' Measurement, 50*, 123-140.
#' @examples
#' set.seed(1)
#' Q <- rbind(diag(4), diag(4), c(1, 1, 0, 0), c(0, 1, 1, 0), c(0, 0, 1, 1))
#' alpha <- matrix(rbinom(200 * 4, 1, 0.5), 200, 4)
#' eta <- (alpha %*% t(Q)) == matrix(rowSums(Q), 200, nrow(Q), byrow = TRUE)
#' Y <- matrix(rbinom(length(eta), 1, ifelse(eta, 0.9, 0.1)), 200)
#' cdm_itemfit(fit_cdm(Y, Q))
#' @export
cdm_itemfit <- function(fit, calibrate = c("auto", "yes", "no"), n_calib = 2L, min_pairs = 10L, seed = 1L) {
  if (!inherits(fit, "fit_cdm")) stop("fit must come from fit_cdm()", call. = FALSE)
  calibrate <- match.arg(calibrate)
  n_calib <- check_count(n_calib, "n_calib")
  Y <- fit$Y; N <- nrow(Y); J <- ncol(Y)
  O <- !is.na(Y); Y0 <- Y; Y0[!O] <- 0L
  A <- fit$alpha; A[is.na(A)] <- 0L
  eta <- sweep(A %*% t(fit$Q), 2L, rowSums(fit$Q), "==")
  p_hat <- sweep(eta, 2L, 1 - fit$s - fit$g, "*"); p_hat <- sweep(p_hat, 2L, fit$g, "+")
  O <- O * 1
  P1 <- p_hat * O; P0 <- (1 - p_hat) * O
  e11 <- crossprod(P1); e10 <- crossprod(P1, P0); e01 <- crossprod(P0, P1); e00 <- crossprod(P0)
  n_pair <- crossprod(O)
  sparse <- n_pair < min_pairs
  ut <- upper.tri(n_pair)
  ratio <- function(n11, n10, n01, n00) { den <- n11 * n00 + n10 * n01; den[den == 0] <- 1; (n11 * n00 - n10 * n01) / den }
  r_exp <- ratio(e11, e10, e01, e00)
  residuals_of <- function(Yb) {
    Y1 <- Yb * O; Y0b <- (1 - Yb) * O
    n11 <- crossprod(Y1); n10 <- crossprod(Y1, Y0b); n01 <- crossprod(Y0b, Y1); n00 <- crossprod(Y0b)
    r <- ratio(n11, n10, n01, n00) - r_exp
    log_or <- log((n11 + 0.5) * (n00 + 0.5)) - log((n10 + 0.5) * (n01 + 0.5)) -
      (log((e11 + 0.5) * (e00 + 0.5)) - log((e10 + 0.5) * (e01 + 0.5)))
    diag(r) <- NA_real_; diag(log_or) <- NA_real_
    r[sparse] <- NA_real_; log_or[sparse] <- NA_real_
    list(r = r, log_or = log_or, srmsr = sqrt(mean(r[ut]^2, na.rm = TRUE)))
  }
  res <- residuals_of(Y0)
  row_stat <- function(M, f) apply(abs(M), 1L, function(v) if (all(is.na(v))) NA_real_ else f(v, na.rm = TRUE))
  item <- data.frame(item = colnames(Y), p_obs = colSums(Y0 * O) / colSums(O), p_exp = colSums(P1) / colSums(O),
                     max_log_or = row_stat(res$log_or, max), max_r = row_stat(res$r, max), mean_r = row_stat(res$r, mean),
                     n = as.integer(colSums(O)), row.names = NULL, stringsAsFactors = FALSE)
  median_n <- stats::median(n_pair[ut])
  do_cal <- switch(calibrate, yes = TRUE, no = FALSE, auto = is.finite(median_n) && median_n < 2000)
  srmsr_null <- NA_real_
  if (do_cal)
    srmsr_null <- with_seed(seed, mean(vapply(seq_len(n_calib), function(b)
      residuals_of(matrix(stats::rbinom(N * J, 1L, p_hat), N, J))$srmsr, numeric(1))))
  dimnames(res$r) <- dimnames(res$log_or) <- dimnames(n_pair) <- list(colnames(Y), colnames(Y))
  structure(list(srmsr = res$srmsr, srmsr_null = srmsr_null, srmsr_excess = res$srmsr - srmsr_null,
                 item = item, r = res$r, log_or = res$log_or, n_pair = n_pair,
                 median_n_pair = median_n, n_calib = if (do_cal) n_calib else 0L, min_pairs = min_pairs),
            class = "cdm_itemfit")
}

#' @export
print.cdm_itemfit <- function(x, n = 10L, ...) {
  cat("Item fit by the residual association of item pairs\n")
  print_lines(c(SRMSR = num(x$srmsr),
                if (x$n_calib > 0L) c("SRMSR null" = num(x$srmsr_null), "SRMSR excess" = num(x$srmsr_excess),
                                      "Simulated data sets" = format(x$n_calib)),
                "Median n per pair" = format(x$median_n_pair)))
  cat("\n")
  tab <- x$item[order(-x$item$max_r), ]
  for (v in c("p_obs", "p_exp", "max_log_or", "max_r", "mean_r")) tab[[v]] <- round(tab[[v]], 3)
  if (nrow(tab) > n) cat(sprintf("The %d items with the largest max_r, of %d\n", n, nrow(tab)))
  print(utils::head(tab, n), row.names = FALSE)
  invisible(x)
}
