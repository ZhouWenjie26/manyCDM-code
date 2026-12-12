# The attribute graph of a Q-matrix and the order in which attribute elimination removes the attributes.

# Two attributes are joined when one item requires both, or when one is a prerequisite of the other.
attribute_graph <- function(Q, H = matrix(0L, 0L, 2L)) {
  A <- crossprod(Q) > 0
  if (nrow(H)) { A[H] <- TRUE; A[H[, 2:1, drop = FALSE]] <- TRUE }
  diag(A) <- FALSE
  A
}

#' Order of attribute elimination for a Q-matrix
#'
#' Attribute elimination removes the attributes one at a time. When an
#' attribute is removed, a table is built over the attributes it is still
#' joined to, so the cost depends on the order. This function chooses an
#' order and reports its cost. It needs only the Q-matrix.
#'
#' Two attributes are joined when one item requires both, or when one is a
#' prerequisite of the other. The order is chosen step by step: the next
#' attribute is the one whose neighbours need the fewest new joins among
#' themselves; ties go to the attribute with fewer neighbours, then to the
#' one that comes first in `Q`.
#'
#' @param Q Q-matrix, items in rows and attributes in columns, entries 0 and 1.
#' @param hierarchy Optional attribute hierarchy: two columns, the
#'   prerequisite and the attribute that needs it, by column number or column
#'   name of `Q`.
#' @return An object of class `elimination_order`, a list with
#'   \item{order}{the attributes in the order of removal}
#'   \item{width}{the largest number of neighbours an attribute has when it
#'     is removed}
#'   \item{entries}{the number of table entries of one pass, the sum of
#'     \eqn{2^{u + 1}} over the attributes, where \eqn{u} is the number of
#'     neighbours at removal}
#'   \item{neighbours}{the number of neighbours of each attribute at removal,
#'     in the order of removal}
#'   \item{parts}{the number of connected parts of the attribute graph}
#' @details The width refers to the whole Q-matrix. A respondent who
#'   answered only some of the items has a sparser graph, and
#'   [fit_cdm()] works with the graph of each respondent.
#' @examples
#' Q <- rbind(diag(4), c(1, 1, 0, 0), c(0, 1, 1, 0), c(0, 0, 1, 1))
#' elimination_order(Q)
#' @export
elimination_order <- function(Q, hierarchy = NULL) {
  if (is.data.frame(Q)) Q <- as.matrix(Q)
  if (!is.matrix(Q) || anyNA(Q) || !all(Q %in% c(0, 1))) stop("Q must be a matrix that contains only 0 and 1", call. = FALSE)
  K <- ncol(Q); J <- nrow(Q)
  attributes <- if (!is.null(colnames(Q))) colnames(Q) else paste0("A", seq_len(K))
  H <- check_hierarchy(hierarchy, K, attributes)
  Q <- matrix(as.integer(Q), J, K)
  A <- attribute_graph(Q, H)
  parts <- count_parts(A)
  alive <- rep(TRUE, K); ord <- integer(K); nb_n <- integer(K)
  for (step in seq_len(K)) {
    best <- NA_integer_; best_fill <- Inf; best_deg <- Inf
    for (k in which(alive)) {
      nb <- which(A[k, ] & alive); d <- length(nb)
      fill <- if (d < 2L) 0 else d * (d - 1) / 2 - sum(A[nb, nb]) / 2
      if (fill < best_fill || (fill == best_fill && d < best_deg)) { best <- k; best_fill <- fill; best_deg <- d }
    }
    nb <- which(A[best, ] & alive)
    if (length(nb) > 1L) { A[nb, nb] <- TRUE; diag(A) <- FALSE }
    alive[best] <- FALSE; ord[step] <- best; nb_n[step] <- length(nb)
  }
  structure(list(order = stats::setNames(ord, attributes[ord]), width = max(nb_n), entries = sum(2^(nb_n + 1)),
                 neighbours = nb_n, parts = parts, rank = match(seq_len(K), ord) - 1L,
                 n_attributes = K, n_items = J, n_pairs = nrow(H)),
            class = "elimination_order")
}

count_parts <- function(A) {
  K <- nrow(A); label <- integer(K); n <- 0L
  for (k in seq_len(K)) if (label[k] == 0L) {
    n <- n + 1L; front <- k
    while (length(front)) {
      label[front] <- n
      front <- which(colSums(A[front, , drop = FALSE]) > 0 & label == 0L)
    }
  }
  n
}

#' @export
print.elimination_order <- function(x, ...) {
  cat("Order of attribute elimination\n")
  lines <- c(Attributes = x$n_attributes, Items = x$n_items,
             if (x$n_pairs > 0L) c("Hierarchy pairs" = x$n_pairs),
             Parts = x$parts, Width = x$width, "Table entries" = x$entries)
  cat(sprintf("%-16s%s\n", names(lines), format(lines, big.mark = ",", scientific = FALSE, trim = TRUE)), sep = "")
  invisible(x)
}
