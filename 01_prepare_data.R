# 01_prepare_data.R
# From the DBE-KT22 csv files to the analysed data: responses Y (774 x 205) and Q-matrix Q (205 x 58).
#
# Steps
#   1. The first attempt of each student at each question, scored 1 = correct and 0 = incorrect.
#   2. The item-by-KC matrix of the 212 questions and the 93 knowledge components (KCs) linked to them.
#   3. The 28 merges in rules/merge_rules.csv (93 -> 65 KCs).
#   4. The 7 deletions in rules/delete_rules.csv: the KC and the one item that requires only it
#      (65 -> 58 KCs, 212 -> 205 items).
#   5. The student filter in rules/student_filter_rule.csv: students with more than half of the
#      205 items missing are removed.
#
# Writes Y.csv, Q.csv, attributes.csv, deleted_items.csv and 01_prepare_data_log.txt to the output folder.
# Base R only. Run it from the folder that holds this script, so that rules/ is found.
#
# usage: Rscript 01_prepare_data.R <folder with the DBE-KT22 csv files> [output folder, default "output"]

args    <- commandArgs(trailingOnly = TRUE)
raw_dir <- if (length(args) >= 1) args[1] else "DBE-KT22/csv"   # folder with Transaction.csv etc.
out_dir <- if (length(args) >= 2) args[2] else "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
sink(file.path(out_dir, "01_prepare_data_log.txt"), split = TRUE)
say      <- function(...) cat(sprintf(...), "\n", sep = "")
read_raw <- function(f) read.csv(file.path(raw_dir, f), stringsAsFactors = FALSE)
is_true  <- function(x) x == "true" | x == TRUE     # read.csv may read true/false as text or as logical

## ---- 0. raw files ----------------------------------------------------------------------------------------
txn <- read_raw("Transaction.csv")                 # one row per attempt
qkc <- read_raw("Question_KC_Relationships.csv")   # which KCs each question requires
kcs <- read_raw("KCs.csv")                         # KC names
say("Transaction.csv: %d rows, %d students, %d questions",
    nrow(txn), length(unique(txn$student_id)), length(unique(txn$question_id)))
say("Question_KC_Relationships.csv: %d links, %d questions, %d KCs",
    nrow(qkc), length(unique(qkc$question_id)), length(unique(qkc$knowledgecomponent_id)))

## ---- 1. first attempt and scoring ---------------------------------------------------------------------------
# Rows flagged is_hidden are kept.
q_ids <- sort(unique(qkc$question_id))
k_ids <- sort(unique(qkc$knowledgecomponent_id))
txn <- txn[txn$question_id %in% q_ids, ]
start_time <- as.POSIXct(txn$start_time, format = "%Y-%m-%d %H:%M:%OS %z", tz = "UTC")
stopifnot(!anyNA(start_time))
# order by student, question and start time; rows with the same start time keep their order in the file
txn <- txn[order(txn$student_id, txn$question_id, start_time, method = "radix"), ]
first <- txn[!duplicated(txn[, c("student_id", "question_id")]), ]
stu_ids <- sort(unique(first$student_id))
Y0 <- matrix(NA_integer_, length(stu_ids), length(q_ids),
             dimnames = list(paste0("s", stu_ids), paste0("q", q_ids)))
Y0[cbind(match(first$student_id, stu_ids), match(first$question_id, q_ids))] <- as.integer(is_true(first$answer_state))
say("\n== 1. First attempts: %d; Y %d students x %d items, %.1f%% missing",
    nrow(first), nrow(Y0), ncol(Y0), 100 * mean(is.na(Y0)))

## ---- 2. item-by-KC matrix -----------------------------------------------------------------------------------
Q0 <- matrix(0L, length(q_ids), length(k_ids), dimnames = list(paste0("q", q_ids), paste0("kc", k_ids)))
Q0[cbind(match(qkc$question_id, q_ids), match(qkc$knowledgecomponent_id, k_ids))] <- 1L
kc_name <- setNames(kcs$name, paste0("kc", kcs$id))
say("\n== 2. Item-by-KC matrix: %d items x %d KCs", nrow(Q0), ncol(Q0))

## ---- 3. merges ----------------------------------------------------------------------------------------------
merges <- read.csv("rules/merge_rules.csv", stringsAsFactors = FALSE)
stopifnot(all(c(merges$source, merges$target) %in% colnames(Q0)),
          length(intersect(merges$source, merges$target)) == 0)        # no chains of merges
Q1 <- Q0
for (r in seq_len(nrow(merges)))        # the target is required when the target or the source was required
  Q1[, merges$target[r]] <- pmax(Q1[, merges$target[r]], Q1[, merges$source[r]])
Q1 <- Q1[, !colnames(Q1) %in% merges$source]
say("\n== 3. Merges: %d source KCs into %d target KCs -> %d items x %d KCs",
    nrow(merges), length(unique(merges$target)), nrow(Q1), ncol(Q1))

## ---- 4. deletions -------------------------------------------------------------------------------------------
dels <- read.csv("rules/delete_rules.csv", stringsAsFactors = FALSE)
stopifnot(all(dels$attribute %in% colnames(Q1)))
del_items <- character(0)
for (k in dels$attribute) {             # the items that require only this KC
  it <- rownames(Q1)[Q1[, k] == 1L]
  del_items <- c(del_items, it[rowSums(Q1[it, , drop = FALSE]) == 1L])
}
Q2 <- Q1[, !colnames(Q1) %in% dels$attribute]
stopifnot(setequal(rownames(Q2)[rowSums(Q2) == 0], del_items))   # no other item loses all its KCs
Q2 <- Q2[!rownames(Q2) %in% del_items, ]
Y2 <- Y0[, rownames(Q2)]
say("\n== 4. Deletions: %d KCs and the items %s -> %d items x %d KCs",
    nrow(dels), paste(del_items, collapse = " "), nrow(Q2), ncol(Q2))

## ---- 5. student filter --------------------------------------------------------------------------------------
filt <- read.csv("rules/student_filter_rule.csv", stringsAsFactors = FALSE)
keep <- rowSums(is.na(Y2)) / ncol(Y2) <= filt$threshold
Y <- Y2[keep, ]
Q <- Q2
say("\n== 5. Student filter (more than %.0f%% of the items missing): %d before, %d removed, %d kept",
    100 * filt$threshold, nrow(Y2), sum(!keep), sum(keep))

## ---- the analysed data --------------------------------------------------------------------------------------
answered <- rowSums(!is.na(Y))
say("\n== Analysed data")
say("respondents %d, items %d, attributes %d", nrow(Y), ncol(Y), ncol(Q))
say("items by number of attributes: %s",
    paste(names(table(rowSums(Q))), table(rowSums(Q)), sep = ":", collapse = "  "))
say("items answered per respondent: median %g, min %d, max %d", median(answered), min(answered), max(answered))
say("missing responses: %.2f%% (%d of %d)", 100 * mean(is.na(Y)), sum(is.na(Y)), length(Y))
say("proportion correct of the observed responses: %.3f", mean(Y, na.rm = TRUE))

## ---- write csv files ----------------------------------------------------------------------------------------
write.csv(Y, file.path(out_dir, "Y.csv"), na = "")      # empty cell = not answered
write.csv(Q, file.path(out_dir, "Q.csv"))
sources_of <- function(k) merges$source[merges$target == k]
attrs <- data.frame(attribute = colnames(Q), kc_id = as.integer(sub("kc", "", colnames(Q))),
                    name = unname(kc_name[colnames(Q)]), n_items = colSums(Q),
                    n_items_single = colSums(Q[rowSums(Q) == 1, ]),
                    merged_from = vapply(colnames(Q), function(k) paste(sources_of(k), collapse = " "), ""),
                    merged_from_names = vapply(colnames(Q), function(k) paste(kc_name[sources_of(k)], collapse = "; "), ""),
                    row.names = NULL, stringsAsFactors = FALSE)
write.csv(attrs, file.path(out_dir, "attributes.csv"), row.names = FALSE)
write.csv(data.frame(item = del_items, question_id = as.integer(sub("q", "", del_items)),
                     kc = dels$attribute, kc_name = unname(kc_name[dels$attribute])),
          file.path(out_dir, "deleted_items.csv"), row.names = FALSE)
say("\nwritten to %s: Y.csv, Q.csv, attributes.csv, deleted_items.csv", out_dir)
sink()
