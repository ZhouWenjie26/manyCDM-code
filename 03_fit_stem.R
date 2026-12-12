# 03_fit_stem.R
# Fits the DINA model to the DBE-KT22 data by the stochastic EM algorithm (StEM) of W. Ma, Wang and Xu (2026),
# with fit_stem() of manyCDM (adapted from the package HighDimenCDM to the DINA model and to missing responses)
# and its default settings, seed 1.
#
# Reads Y.csv and Q.csv written by 01_prepare_data.R. Writes to the same folder:
#   alpha_stem.csv  classifications (1 when the mean of the retained draws is above .5)
#   prob_stem.csv   mean of the retained draws of each attribute
#   items_stem.csv  guessing (g) and slipping (s) parameters
#   fit_stem.rds    the fit
# and a log in 03_fit_stem_log.txt.
#
# usage: Rscript 03_fit_stem.R [folder written by 01_prepare_data.R, default "output"]

library(manyCDM)

args    <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "output"
sink(file.path(out_dir, "03_fit_stem_log.txt"), split = TRUE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
say("manyCDM %s, R %s", as.character(packageVersion("manyCDM")), getRversion())

## ---- data ---------------------------------------------------------------------------------------------------
Y <- as.matrix(read.csv(file.path(out_dir, "Y.csv"), row.names = 1, check.names = FALSE))
Q <- as.matrix(read.csv(file.path(out_dir, "Q.csv"), row.names = 1, check.names = FALSE))
storage.mode(Y) <- "integer"; storage.mode(Q) <- "integer"
stopifnot(identical(colnames(Y), rownames(Q)))
say("%d respondents, %d items, %d attributes", nrow(Y), ncol(Y), ncol(Q))

## ---- fit ----------------------------------------------------------------------------------------------------
fit <- fit_stem(Y, Q, model = "DINA", seed = 1L)
print(fit)

say("\nfit: %.1f s", fit$seconds)
say("proportion classified as mastered: %.3f over all pairs, %.3f over the %d pairs with an answered item",
    mean(fit$alpha), mean(fit$alpha[fit$assessed]), sum(fit$assessed))
say("mean guessing %.3f, mean slipping %.3f", mean(fit$g), mean(fit$s))

write.csv(fit$alpha, file.path(out_dir, "alpha_stem.csv"))
write.csv(round(fit$prob, 4), file.path(out_dir, "prob_stem.csv"))
write.csv(data.frame(item = colnames(Y), g = round(fit$g, 4), s = round(fit$s, 4)),
          file.path(out_dir, "items_stem.csv"), row.names = FALSE)
saveRDS(fit, file.path(out_dir, "fit_stem.rds"))
sink()
