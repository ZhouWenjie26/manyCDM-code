# 02_fit_manyCDM.R
# Fits the DINA and the R-DINA model to the DBE-KT22 data with the R package manyCDM 0.3.1:
# joint maximum likelihood estimation with graph-based classification, package defaults.
#
# Reads Y.csv and Q.csv written by 01_prepare_data.R. Writes to the same folder, for each model:
#   alpha_<model>.csv       classifications (1 = mastered, 0 = not mastered, empty = not assessed)
#   prob_<model>.csv        mastery probabilities
#   items_<model>.csv       guessing (g) and slipping (s) parameters
#   attributes_<model>.csv  per attribute: part of the attribute graph, items, respondents classified,
#                           proportion classified as mastered, accuracy index
# and both fits in fits_manyCDM.rds, with a log in 02_fit_manyCDM_log.txt.
#
# usage: Rscript 02_fit_manyCDM.R [folder written by 01_prepare_data.R, default "output"]

library(manyCDM)

args    <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "output"
sink(file.path(out_dir, "02_fit_manyCDM_log.txt"), split = TRUE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
say("manyCDM %s, R %s", as.character(packageVersion("manyCDM")), getRversion())

## ---- data ---------------------------------------------------------------------------------------------------
# Y: respondents x items, 1 = correct, 0 = incorrect, NA = not answered. Q: items x attributes, 0/1.
Y <- as.matrix(read.csv(file.path(out_dir, "Y.csv"), row.names = 1, check.names = FALSE))
Q <- as.matrix(read.csv(file.path(out_dir, "Q.csv"), row.names = 1, check.names = FALSE))
stopifnot(identical(colnames(Y), rownames(Q)))
say("%d respondents, %d items, %d attributes; %.1f%% of the responses missing",
    nrow(Y), ncol(Y), ncol(Q), 100 * mean(is.na(Y)))

## ---- attribute graph ----------------------------------------------------------------------------------------
# Two attributes are joined when an item requires both. elimination_order() reports the number of
# connected parts, the width and the table entries of attribute elimination for the full test.
print(elimination_order(Q))
A <- crossprod(Q) > 0; diag(A) <- FALSE
say("pairs of attributes required together by an item: %d of %d", sum(A[upper.tri(A)]), choose(ncol(Q), 2))
part <- integer(ncol(Q))                  # connected part of each attribute (for the description only)
for (k in seq_along(part)) if (part[k] == 0L) {
  front <- k; part[k] <- max(part) + 1L
  while (length(front)) {
    front <- which(colSums(A[front, , drop = FALSE]) > 0 & part == 0L)
    part[front] <- part[k]
  }
}
say("sizes of the parts: %s", paste(sort(table(part), decreasing = TRUE), collapse = " "))

## ---- fits ---------------------------------------------------------------------------------------------------
# Package defaults: method = "auto" (graph-based classification: attribute elimination for every part of a
# respondent's graph within max_width = 20 and max_entries = 1e5, structured local search otherwise),
# ties = "majority", prior Beta(1.5, 2.5) on the item parameters, seed = 1.
fits <- list()
for (m in c("DINA", "RDINA")) {
  fit <- fit_cdm(Y, Q, model = m)
  fits[[m]] <- fit
  cat("\n"); print(fit)                    # size of the data, iterations, log-likelihood, one line per attribute

  a   <- fit$alpha                         # classifications; NA = no answered item requires the attribute
  p   <- fit$prob                          # mastery probabilities
  rel <- cdm_accuracy(fit)                 # accuracy index of each attribute (rel$attribute$accuracy)
  correct <- ifelse(a == 1L, p, 1 - p)     # probability that a classification is correct
  say("\n== %s: %.2f s, %d iterations, converged %s, log-likelihood %.1f",
      m, fit$seconds, fit$iterations, fit$converged, fit$loglik)
  say("all parts classified by attribute elimination: %s", all(fit$exact, na.rm = TRUE))
  say("respondent-attribute pairs: %d classified, %d without classification (%.1f%%)",
      sum(!is.na(a)), sum(is.na(a)), 100 * mean(is.na(a)))
  say("proportion classified as mastered: %.3f", mean(a, na.rm = TRUE))
  say("accuracy index: %.3f (mean over attributes), %.3f (over all classified pairs); attributes %.2f to %.2f",
      mean(rel$attribute$accuracy), mean(correct, na.rm = TRUE),
      min(rel$attribute$accuracy), max(rel$attribute$accuracy))
  if (m == "DINA") say("mean guessing %.3f, mean slipping %.3f", mean(fit$g), mean(fit$s))
  else say("error rate %.3f", fit$phi)

  tag <- tolower(m)
  write.csv(a, file.path(out_dir, paste0("alpha_", tag, ".csv")), na = "")
  write.csv(round(p, 4), file.path(out_dir, paste0("prob_", tag, ".csv")), na = "")
  write.csv(data.frame(item = colnames(Y), n_attributes = rowSums(Q), g = round(fit$g, 4), s = round(fit$s, 4)),
            file.path(out_dir, paste0("items_", tag, ".csv")), row.names = FALSE)
  write.csv(data.frame(attribute = colnames(Q), part = part, n_items = colSums(Q), n_classified = colSums(!is.na(a)),
                       mastered = round(colMeans(a, na.rm = TRUE), 4), accuracy = round(rel$attribute$accuracy, 4)),
            file.path(out_dir, paste0("attributes_", tag, ".csv")), row.names = FALSE)
}
saveRDS(fits, file.path(out_dir, "fits_manyCDM.rds"))
sink()
