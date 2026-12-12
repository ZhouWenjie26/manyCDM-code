# fit_stem(): identity with stem_ma2026 (DINA), recovery under the R-DINA model, input checks.
# ref_stem_ma2026.rds was written by tools/make_stem_reference.R with stem_cdm() of stem_ma2026.

test_that("fit_stem DINA is identical to stem_ma2026 with the same seed (missing responses)", {
  ref <- readRDS(test_path("ref_stem_ma2026.rds"))
  expect_true(anyNA(ref$Y))
  fit <- fit_stem(ref$Y, ref$Q, seed = ref$seed)
  expect_s3_class(fit, "fit_stem")
  expect_identical(unname(fit$alpha), ref$alpha)
  expect_identical(unname(fit$prob), ref$prob)
  expect_identical(unname(fit$g), ref$g)
  expect_identical(unname(fit$s), ref$s)
  expect_identical(fit$chain$burn_in, ref$burn_in)
  expect_identical(fit$chain$kept, ref$kept)
  expect_identical(fit$chain$batches, ref$batches)
  expect_identical(fit$chain$geweke, ref$geweke)
  expect_identical(fit$chain$batch_variance, ref$batch_variance)
  expect_identical(fit$chain$burn_in_rule_met, ref$burn_in_rule_met)
  expect_identical(fit$chain$length_rule_met, ref$length_rule_met)
  expect_identical(fit$iterations, fit$chain$warmup + fit$chain$burn_in + fit$chain$kept)
  expect_null(fit$phi)
  expect_false(any(fit$assessed[1, ]))                 # respondent 1 answered no item
})

test_that("the same seed gives the same fit and the session's random numbers are left alone", {
  ref <- readRDS(test_path("ref_stem_ma2026.rds"))
  set.seed(99); before <- .Random.seed
  a <- fit_stem(ref$Y, ref$Q, seed = 3)
  expect_identical(.Random.seed, before)
  b <- fit_stem(ref$Y, ref$Q, seed = 3)
  expect_identical(a$prob, b$prob)
  expect_identical(a$g, b$g)
  c2 <- fit_stem(ref$Y, ref$Q, seed = 4)
  expect_false(identical(a$prob, c2$prob))
})

sim_rdina <- function(N, Q, phi, miss = 0, seed = 1) {
  set.seed(seed)
  J <- nrow(Q); K <- ncol(Q)
  alpha <- matrix(rbinom(N * K, 1, 0.5), N, K)
  eta <- (alpha %*% t(Q)) == matrix(rowSums(Q), N, J, byrow = TRUE)
  Y <- matrix(rbinom(N * J, 1, ifelse(eta, 1 - phi, phi)), N, J)
  if (miss > 0) Y[sample(N * J, round(miss * N * J))] <- NA
  list(Y = Y, alpha = alpha)
}

test_that("fit_stem R-DINA recovers the error rate and the profiles", {
  K <- 5
  pairs <- t(utils::combn(K, 2))
  Q <- rbind(diag(K), diag(K), diag(K), t(apply(pairs, 1, function(p) as.integer(seq_len(K) %in% p))))
  dat <- sim_rdina(1000, Q, phi = 0.1, miss = 0.1, seed = 11)
  fit <- fit_stem(dat$Y, Q, model = "RDINA")
  expect_s3_class(fit, "fit_stem")
  expect_lt(abs(fit$phi - 0.1), 0.02)
  expect_true(all(fit$g == fit$phi) && all(fit$s == fit$phi))
  expect_gt(mean(fit$alpha == dat$alpha), 0.95)
  expect_gt(mean(rowSums(fit$alpha != dat$alpha) == 0), 0.8)
  expect_output(print(fit), "R-DINA model, stochastic EM")
})

test_that("the R-DINA error rate stays below 0.5", {
  set.seed(5)
  Q <- rbind(diag(4), diag(4), c(1, 1, 0, 0), c(0, 0, 1, 1))
  Y <- matrix(rbinom(300 * nrow(Q), 1, 0.5), 300)
  fit <- fit_stem(Y, Q, model = "RDINA", max_burn_in_batches = 5, max_kept_batches = 12)
  expect_lte(fit$phi, 0.499)
  expect_gte(fit$phi, 1e-4)
})

test_that("fit_stem checks its input", {
  ref <- readRDS(test_path("ref_stem_ma2026.rds"))
  Y <- ref$Y; Q <- ref$Q
  expect_error(fit_stem(Y, Q[-1, ]), "number of items")
  Y2 <- Y; Y2[2, 2] <- 2L
  expect_error(fit_stem(Y2, Q), "only 0, 1 and NA")
  Q2 <- Q; Q2[1, ] <- 0L
  expect_error(fit_stem(Y, Q2), "at least one attribute")
  expect_error(fit_stem(Y, Q, model = "GDINA"))
  expect_error(fit_stem(Y, Q, seed = -1), "seed")
  expect_error(fit_stem(Y, Q, seed = 1.5), "seed")
  expect_error(fit_stem(Y, Q, warmup = -1), "warmup")
  expect_error(fit_stem(Y, Q, batch_size = 0), "batch_size")
  expect_error(fit_stem(Y, Q, window_batches = 1), "window_batches")
  expect_error(fit_stem(Y, Q, max_kept_batches = 5), "max_kept_batches")
  expect_error(fit_stem(Y, Q, max_burn_in_batches = -1), "max_burn_in_batches")
  expect_error(fit_stem(Y, Q, geweke_bound = 0), "geweke_bound must be a positive number")
  expect_error(fit_stem(Y, Q, variance_bound = NA), "variance_bound must be a positive number")
  expect_error(fit_stem(matrix(NA_integer_, 5, nrow(Q)), Q), "no answered responses")
  expect_error(fit_stem(matrix(1L, 5, 1), matrix(1L, 1, 21)), "more than 20 attributes")
})

test_that("fit_stem keeps the names of the data", {
  ref <- readRDS(test_path("ref_stem_ma2026.rds"))
  Y <- ref$Y; rownames(Y) <- paste0("p", seq_len(nrow(Y)))
  fit <- fit_stem(Y, ref$Q, max_burn_in_batches = 0, max_kept_batches = 10)
  expect_identical(dimnames(fit$alpha), list(rownames(Y), colnames(ref$Q)))
  expect_identical(dimnames(fit$prob), dimnames(fit$alpha))
  expect_identical(names(fit$g), colnames(Y))
  expect_identical(fit$iterations, 20L + 200L)
  expect_output(print(fit), "DINA model, stochastic EM")
})
