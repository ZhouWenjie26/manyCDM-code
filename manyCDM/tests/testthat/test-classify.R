check_against_brute <- function(Y, Q, g, s, H = NULL, out) {
  for (i in seq_len(nrow(Y))) {
    b <- brute_one(Y[i, ], Q, g, s, H)
    if (!any(b$assessed)) { expect_true(all(is.na(out$alpha[i, ]))); next }
    expect_equal(out$loglik[i], b$max, tolerance = 1e-9)
    expect_equal(loglik_profile(Y[i, ], out$alpha[i, ], Q, g, s), b$max, tolerance = 1e-9)
    expect_equal(is.na(out$alpha[i, ]), !b$assessed)
    expect_equal(out$margin[i, ], b$margin, tolerance = 1e-8)
    expect_equal(out$prob[i, ], b$prob, tolerance = 1e-8)
    row <- which(apply(b$P, 1, function(p) all(p == out$alpha[i, b$assessed])))
    expect_length(row, 1L)                                   # the reported profile is admissible
    expect_equal(exp(out$logpost[i]), b$post[row], tolerance = 1e-8)
  }
}

test_that("attribute elimination agrees with evaluating all profiles", {
  Q <- random_Q(18, 7, seed = 2)
  g <- runif(18, 0.05, 0.3); s <- runif(18, 0.05, 0.3)
  Y <- sim_data(60, Q, g, s, seed = 3)$Y
  out <- run_classify(Y, Q, g, s, method = "elimination")
  expect_true(all(out$exact))
  check_against_brute(Y, Q, g, s, out = out)
})

test_that("it agrees when responses are missing", {
  Q <- random_Q(20, 8, seed = 4)
  g <- runif(20, 0.05, 0.3); s <- runif(20, 0.05, 0.3)
  Y <- sim_data(60, Q, g, s, miss = 0.5, seed = 5)$Y
  Y[1, ] <- NA                                               # a respondent without responses
  out <- run_classify(Y, Q, g, s, method = "elimination")
  check_against_brute(Y, Q, g, s, out = out)
})

test_that("it agrees under a hierarchy, with and without missing responses", {
  Q <- random_Q(20, 7, seed = 6)
  H <- rbind(c(1, 2), c(2, 3), c(1, 4), c(5, 6))
  g <- runif(20, 0.05, 0.3); s <- runif(20, 0.05, 0.3)
  for (miss in c(0, 0.5)) {
    Y <- sim_data(50, Q, g, s, miss = miss, seed = 7, H = H)$Y
    out <- run_classify(Y, Q, g, s, H = H, method = "elimination")
    check_against_brute(Y, Q, g, s, H = H, out = out)
  }
})

test_that("the search returns admissible profiles that no single change improves", {
  Q <- random_Q(24, 8, seed = 8)
  H <- rbind(c(1, 2), c(2, 3), c(4, 5))
  g <- runif(24, 0.05, 0.3); s <- runif(24, 0.05, 0.3)
  Y <- sim_data(80, Q, g, s, miss = 0.2, seed = 9, H = H)$Y
  for (Hh in list(NULL, H)) {
    out <- run_classify(Y, Q, g, s, H = Hh, method = "search")
    expect_true(all(!out$exact, na.rm = TRUE))
    expect_true(all(is.na(out$prob)))
    hit <- 0
    for (i in seq_len(nrow(Y))) {
      b <- brute_one(Y[i, ], Q, g, s, Hh)
      if (!any(b$assessed)) next
      ll <- loglik_profile(Y[i, ], out$alpha[i, ], Q, g, s)
      expect_equal(out$loglik[i], ll, tolerance = 1e-9)
      expect_lte(ll, b$max + 1e-9)
      hit <- hit + (ll > b$max - 1e-9)
      expect_true(any(apply(b$P, 1, function(p) all(p == out$alpha[i, b$assessed]))))
      m <- out$margin[i, b$assessed]; a <- out$alpha[i, b$assessed]
      expect_true(all(m[a == 1] >= -1e-12) && all(m[a == 0] <= 1e-12))
    }
    expect_gt(hit / nrow(Y), 0.9)
  }
})

test_that("more starts never lower the log-likelihood and the result is reproducible", {
  Q <- random_Q(40, 12, seed = 10, max_attr = 4)
  g <- runif(40, 0.05, 0.3); s <- runif(40, 0.05, 0.3)
  Y <- sim_data(100, Q, g, s, seed = 11)$Y
  one <- run_classify(Y, Q, g, s, method = "search", n_starts = 1L)
  three <- run_classify(Y, Q, g, s, method = "search", n_starts = 3L)
  expect_true(all(three$loglik >= one$loglik - 1e-9))
  expect_identical(three, run_classify(Y, Q, g, s, method = "search", n_starts = 3L))
  exact <- run_classify(Y, Q, g, s, method = "elimination")
  expect_true(all(three$loglik <= exact$loglik + 1e-9))
})

test_that("parts are classified separately by their width", {
  Qa <- random_Q(14, 5, seed = 12, max_attr = 3)             # a part with joined attributes
  Qb <- diag(4)[rep(1:4, 2), ]                               # four attributes on their own
  Q <- rbind(cbind(Qa, matrix(0L, 14, 4)), cbind(matrix(0L, 8, 5), Qb))
  g <- runif(22, 0.05, 0.3); s <- runif(22, 0.05, 0.3)
  Y <- sim_data(60, Q, g, s, seed = 13)$Y
  out <- run_classify(Y, Q, g, s, method = "auto", max_width = 0L)
  expect_true(all(out$exact[, 6:9]))
  expect_true(all(!out$exact[, 1:5]))
  expect_true(all(out$parts_search == 1L))
  full <- run_classify(Y, Q, g, s, method = "elimination")
  expect_equal(out$margin[, 6:9], full$margin[, 6:9], tolerance = 1e-9)
  expect_equal(out$prob[, 6:9], full$prob[, 6:9], tolerance = 1e-9)
  expect_equal(out$alpha[, 6:9], full$alpha[, 6:9])
  expect_error(run_classify(Y, Q, g, s, method = "elimination", max_width = 0L), "wider than max_width")
  by_entries <- run_classify(Y, Q, g, s, method = "auto", max_entries = 2)   # a lone attribute has a table of 2 entries
  expect_identical(by_entries$exact, out$exact)
  expect_equal(by_entries$loglik, out$loglik)
  expect_true(all(by_entries$entries == 8))
  expect_true(all(full$entries == elimination_order(Q)$entries))
  expect_error(run_classify(Y, Q, g, s, method = "elimination", max_entries = 2), "max_entries")
})

test_that("a given profile is kept unless the new one is better", {
  Q <- random_Q(18, 7, seed = 14)
  g <- runif(18, 0.05, 0.3); s <- runif(18, 0.05, 0.3)
  Y <- sim_data(40, Q, g, s, seed = 15)$Y
  first <- run_classify(Y, Q, g, s, method = "elimination")
  again <- run_classify(Y, Q, g, s, method = "elimination", start = first$alpha)
  expect_identical(again$alpha, first$alpha)
  worse <- matrix(0L, 40, 7)
  better <- run_classify(Y, Q, g, s, method = "elimination", start = worse)
  expect_equal(better$loglik, first$loglik, tolerance = 1e-9)
})

test_that("the item move can be switched off, and the search then ends lower or equal", {
  Q <- random_Q(40, 12, seed = 10, max_attr = 4)
  g <- runif(40, 0.05, 0.3); s <- runif(40, 0.05, 0.3)
  Y <- sim_data(100, Q, g, s, seed = 11)$Y
  on <- run_classify(Y, Q, g, s, method = "search", n_starts = 1L)
  old <- options(manyCDM.item_move = FALSE)
  off <- run_classify(Y, Q, g, s, method = "search", n_starts = 1L)
  options(old)
  expect_true(all(off$loglik <= on$loglik + 1e-9))
  expect_true(any(off$loglik < on$loglik - 1e-9))
  expect_identical(on, run_classify(Y, Q, g, s, method = "search", n_starts = 1L))
})

test_that("a tie takes the preferred value and the profile stays a best one", {
  Q <- random_Q(18, 7, seed = 31)
  g <- rep(0.2, 18); s <- rep(0.2, 18)                       # equal weights, so ties are frequent
  Y <- sim_data(80, Q, g, s, miss = 0.2, seed = 32)$Y
  off <- run_classify(Y, Q, g, s, method = "elimination")
  tied <- !is.na(off$margin) & abs(off$margin) < 1e-9
  expect_gt(sum(tied), 20)
  for (pref in list(rep(1L, 7), rep(0L, 7), c(1L, 0L, 1L, 0L, 1L, 0L, 1L))) {
    out <- run_classify(Y, Q, g, s, method = "elimination", prefer = pref, start = off$alpha)
    check_against_brute(Y, Q, g, s, out = out)               # still a best profile, same margins and probabilities
    expect_identical(out$alpha[!tied], off$alpha[!tied])     # attributes that are not tied do not change
    one <- which(rowSums(tied) == 1L)                        # a single tied attribute takes the preferred value
    expect_gt(length(one), 3)
    for (i in one) { k <- which(tied[i, ]); expect_identical(out$alpha[i, k], pref[k]) }
  }
  zero <- run_classify(Y, Q, g, s, method = "elimination", prefer = rep(0L, 7))
  ones <- run_classify(Y, Q, g, s, method = "elimination", prefer = rep(1L, 7))
  expect_true(all(ones$alpha >= zero$alpha, na.rm = TRUE) || sum(ones$alpha, na.rm = TRUE) > sum(zero$alpha, na.rm = TRUE))
  expect_error(run_classify(Y, Q, g, s, prefer = c(1L, 0L)), "tie_prob")
  expect_error(run_classify(Y, Q, g, s, prefer = rep(2, 7)), "between 0 and 1")
  half <- run_classify(Y, Q, g, s, method = "elimination", prefer = rep(0.5, 7))   # random decisions
  check_against_brute(Y, Q, g, s, out = half)
  expect_identical(half, run_classify(Y, Q, g, s, method = "elimination", prefer = rep(0.5, 7)))
  expect_identical(half$alpha[!tied], off$alpha[!tied])
  share <- mean(half$alpha[tied])
  expect_true(share > 0.3 && share < 0.7)
})

test_that("in the search a tie moves to the preferred value without loss", {
  Q <- random_Q(24, 8, seed = 33)
  g <- rep(0.2, 24); s <- rep(0.2, 24)
  Y <- sim_data(80, Q, g, s, seed = 34)$Y
  off <- run_classify(Y, Q, g, s, method = "search")
  for (p in 0:1) {
    out <- run_classify(Y, Q, g, s, method = "search", prefer = rep(p, 8), start = off$alpha)
    expect_equal(out$loglik, off$loglik, tolerance = 1e-9)
    for (i in 1:20) expect_equal(loglik_profile(Y[i, ], out$alpha[i, ], Q, g, s), out$loglik[i], tolerance = 1e-9)
    expect_gte(sum(out$alpha == p), sum(off$alpha == p))
  }
  expect_gt(sum(run_classify(Y, Q, g, s, method = "search", prefer = rep(1L, 8), start = off$alpha)$alpha),
            sum(run_classify(Y, Q, g, s, method = "search", prefer = rep(0L, 8), start = off$alpha)$alpha))
})
