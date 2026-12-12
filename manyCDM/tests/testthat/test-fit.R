make_case <- function(N = 400, K = 6, J = 30, miss = 0, seed = 21, H = NULL) {
  Q <- rbind(diag(K), diag(K), random_Q(J - 2 * K, K, seed = seed, max_attr = 3))
  set.seed(seed + 1)
  g <- runif(J, 0.05, 0.25); s <- runif(J, 0.05, 0.25)
  dat <- sim_data(N, Q, g, s, miss = miss, seed = seed + 2, H = H)
  list(Y = dat$Y, Q = Q, g = g, s = s, alpha = dat$alpha)
}

test_that("fit_cdm recovers the item parameters and the classifications", {
  cs <- make_case()
  fit <- fit_cdm(cs$Y, cs$Q)
  expect_s3_class(fit, "fit_cdm")
  expect_true(fit$converged)
  expect_gt(cor(fit$g, cs$g), 0.8)
  expect_gt(cor(fit$s, cs$s), 0.8)
  expect_gt(mean(fit$alpha == cs$alpha), 0.9)
  expect_true(all(fit$g + fit$s < 1))
  expect_equal(fit$loglik, sum(fit$loglik_i))
  expect_identical(fit$alpha, fit_cdm(cs$Y, cs$Q)$alpha)
})

test_that("the estimates are the posterior modes given the classifications (Equation 7)", {
  cs <- make_case(miss = 0.3)
  fit <- fit_cdm(cs$Y, cs$Q)
  A <- fit$alpha; A[is.na(A)] <- 0L
  eta <- (A %*% t(cs$Q)) == matrix(rowSums(cs$Q), nrow(A), nrow(cs$Q), byrow = TRUE)
  obs <- !is.na(cs$Y); Y0 <- cs$Y; Y0[!obs] <- 0
  g <- (colSums(obs & !eta & Y0 == 1) + 0.5) / (colSums(obs & !eta) + 2)
  s <- (colSums(obs & eta & Y0 == 0) + 0.5) / (colSums(obs & eta) + 2)
  free <- setdiff(seq_along(g), fit$boundary)
  expect_equal(unname(fit$g)[free], g[free], tolerance = 1e-10)
  expect_equal(unname(fit$s)[free], s[free], tolerance = 1e-10)
})

test_that("no respondent can be classified better at the final item parameters", {
  cs <- make_case(N = 150, K = 6)
  fit <- fit_cdm(cs$Y, cs$Q, method = "elimination")
  for (i in 1:40) expect_equal(fit$loglik_i[i], brute_one(cs$Y[i, ], cs$Q, fit$g, fit$s)$max, tolerance = 1e-8)
})

test_that("the R-DINA fit is the classification with the fewest mismatches", {
  cs <- make_case(N = 150, K = 6, miss = 0.2)
  fit <- fit_cdm(cs$Y, cs$Q, model = "RDINA", method = "elimination")
  expect_named(coef(fit), "phi")
  expect_true(all(fit$g == fit$phi) && all(fit$s == fit$phi))
  A <- fit$alpha; A[is.na(A)] <- 0L
  eta <- (A %*% t(cs$Q)) == matrix(rowSums(cs$Q), nrow(A), nrow(cs$Q), byrow = TRUE)
  mism <- rowSums(eta != (cs$Y == 1), na.rm = TRUE)
  expect_equal(fit$phi, (sum(mism) + 0.5) / (sum(!is.na(cs$Y)) + 2))
  for (i in 1:40) {
    b <- brute_one(cs$Y[i, ], cs$Q, rep(0.2, 30), rep(0.2, 30))
    best <- b$P[which.max(b$ll), , drop = FALSE]
    a <- rep(0, 6); a[b$assessed] <- best
    eta_b <- as.vector(cs$Q %*% a) == rowSums(cs$Q)
    expect_equal(unname(mism[i]), sum(eta_b != (cs$Y[i, ] == 1), na.rm = TRUE))
  }
})

test_that("search and elimination give the same fit on a small test, and a hierarchy is respected", {
  H <- rbind(c(1, 2), c(2, 3))
  cs <- make_case(N = 300, K = 6, H = H)
  f1 <- fit_cdm(cs$Y, cs$Q, hierarchy = H, method = "elimination")
  f2 <- fit_cdm(cs$Y, cs$Q, hierarchy = H, method = "search")
  expect_true(all(f1$alpha[, 2] <= f1$alpha[, 1]) && all(f1$alpha[, 3] <= f1$alpha[, 2]))
  expect_true(all(f2$alpha[, 2] <= f2$alpha[, 1]) && all(f2$alpha[, 3] <= f2$alpha[, 2]))
  expect_gte(f1$criterion, f2$criterion - 1e-8)
  expect_gt(mean(f1$alpha == f2$alpha), 0.95)
  colnames(cs$Q) <- paste0("skill", 1:6)
  f3 <- fit_cdm(cs$Y, cs$Q, hierarchy = cbind(c("skill1", "skill2"), c("skill2", "skill3")), method = "elimination")
  expect_equal(unname(f3$alpha), unname(f1$alpha))
  expect_identical(colnames(f3$alpha), colnames(cs$Q))
})

test_that("wrong input is reported in plain words", {
  cs <- make_case(N = 50)
  expect_error(fit_cdm(replace(cs$Y, 1, 2), cs$Q), "only 0, 1 and NA")
  expect_error(fit_cdm(cs$Y[, -1], cs$Q), "number of items")
  expect_error(fit_cdm(cs$Y, rbind(cs$Q[-1, ], 0L)), "at least one attribute")
  expect_error(fit_cdm(cs$Y, cs$Q, hierarchy = rbind(c(1, 2), c(2, 1))), "cycle")
  expect_error(fit_cdm(cs$Y, cs$Q, hierarchy = cbind(1, 9)), "column number")
  expect_error(fit_cdm(cs$Y, cs$Q, prior = c(0.5, 2)), "at least 1")
  expect_s3_class(fit_cdm(as.data.frame(cs$Y), as.data.frame(cs$Q)), "fit_cdm")
})

test_that("the indices and the print methods work", {
  cs <- make_case(N = 300, miss = 0.2)
  fit <- fit_cdm(cs$Y, cs$Q)
  rel <- cdm_reliability(fit)
  expect_true(all(rel$attribute$accuracy > 0.5 & rel$attribute$accuracy <= 1))
  expect_true(rel$pattern_accuracy > 0 && rel$pattern_accuracy <= 1)
  correct <- ifelse(fit$alpha == 1, fit$prob, 1 - fit$prob)
  expect_equal(rel$attribute$accuracy, unname(colMeans(correct, na.rm = TRUE)))
  seed_before <- if (exists(".Random.seed")) .Random.seed else NULL
  ifit <- cdm_itemfit(fit)
  expect_identical(seed_before, if (exists(".Random.seed")) .Random.seed else NULL)
  expect_true(is.finite(ifit$srmsr) && is.finite(ifit$srmsr_null))
  expect_lt(abs(ifit$srmsr_excess), 0.03)
  expect_error(cdm_reliability(fit_cdm(cs$Y, cs$Q, method = "search")), "no attribute was classified")
  for (obj in list(fit, summary(fit), rel, ifit, elimination_order(cs$Q), fit_cdm(cs$Y, cs$Q, model = "RDINA"))) {
    out <- capture.output(print(obj))
    expect_true(all(nchar(out) <= 72))
  }
})

test_that("elimination_order reports the width and the table entries", {
  Q <- rbind(diag(5), c(1, 1, 0, 0, 0), c(0, 1, 1, 0, 0), c(0, 0, 1, 1, 0))
  o <- elimination_order(Q)
  expect_equal(o$width, 1L)
  expect_equal(o$parts, 2L)
  expect_equal(o$entries, 2 + 4 + 4 + 4 + 2)
  expect_setequal(unname(o$order), 1:5)
  expect_equal(elimination_order(Q, hierarchy = cbind(4, 5))$parts, 1L)
})

test_that("separated attributes are counted in responses under both models, and ties follow the prevalence", {
  cs <- make_case(N = 300, K = 6, J = 24, miss = 0.2, seed = 41)
  r <- fit_cdm(cs$Y, cs$Q, model = "RDINA", method = "elimination")
  d <- fit_cdm(cs$Y, cs$Q, model = "DINA", method = "elimination")
  expect_identical(r$separated, d$separated)
  expect_identical(is.na(r$separated), is.na(r$alpha))
  expect_identical(r$separated, abs(r$margin) > 1e-9)        # R-DINA: separated = margin not 0
  expect_gt(sum(!r$separated, na.rm = TRUE), 20)
  for (i in 1:30) {                                          # the count against all profiles
    b <- brute_one(cs$Y[i, ], cs$Q, rep(0.2, 24), rep(0.2, 24))
    expect_identical(unname(r$separated[i, ]), abs(b$margin) > log(4) / 2)
    expect_equal(r$loglik_i[i], brute_one(cs$Y[i, ], cs$Q, r$g, r$s)$max, tolerance = 1e-8)
    expect_equal(d$loglik_i[i], brute_one(cs$Y[i, ], cs$Q, d$g, d$s)$max, tolerance = 1e-8)
  }
  for (fit in list(r, d)) {
    prev <- sapply(1:6, function(k) mean(fit$alpha[which(fit$separated[, k]), k]))
    expect_equal(unname(fit$prevalence), prev)
  }
  tied <- !r$separated & !is.na(r$separated)
  for (i in which(rowSums(tied) == 1L)) {
    k <- which(tied[i, ])
    expect_identical(unname(r$alpha[i, k]), as.integer(r$prevalence[k] > 0.5))
  }
  s <- summary(r)$attributes
  expect_identical(s$not_separated, unname(colSums(tied)))
  rs <- fit_cdm(cs$Y, cs$Q, model = "RDINA", method = "search")
  expect_equal(rs$loglik, r$loglik, tolerance = 1e-6)
  expect_identical(dim(rs$separated), dim(r$separated))
})

test_that("the rule for ties can be chosen and changes only attributes that are not separated", {
  cs <- make_case(N = 300, K = 6, J = 24, miss = 0.2, seed = 41)
  fits <- lapply(c("majority", "random", "prevalence", "not_mastered"), function(tt)
    fit_cdm(cs$Y, cs$Q, model = "RDINA", method = "elimination", ties = tt))
  sep <- fits[[1]]$separated
  for (f in fits) {
    expect_equal(f$phi, fits[[1]]$phi)
    expect_equal(f$loglik, fits[[1]]$loglik, tolerance = 1e-8)
    expect_identical(f$separated, sep)
    expect_identical(f$alpha[which(sep)], fits[[1]]$alpha[which(sep)])
    expect_equal(f$margin, fits[[1]]$margin, tolerance = 1e-8)
    expect_equal(f$prob, fits[[1]]$prob, tolerance = 1e-8)
  }
  expect_identical(fits[[2]]$ties, "random")
  expect_identical(fits[[2]]$alpha, fit_cdm(cs$Y, cs$Q, model = "RDINA", method = "elimination", ties = "random")$alpha)
  expect_false(identical(fits[[2]]$alpha, fit_cdm(cs$Y, cs$Q, model = "RDINA", method = "elimination", ties = "random", seed = 2L)$alpha))
  tied <- which(!sep)
  expect_lt(mean(fits[[4]]$alpha[tied]), mean(fits[[2]]$alpha[tied]))   # not mastered: fewest masters among the ties
  expect_error(fit_cdm(cs$Y, cs$Q, ties = "coin"), "should be one of")
  d <- fit_cdm(cs$Y, cs$Q, model = "DINA", method = "elimination", ties = "not_mastered")
  expect_equal(d$g, fit_cdm(cs$Y, cs$Q, model = "DINA", method = "elimination")$g)
})
