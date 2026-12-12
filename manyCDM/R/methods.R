# Methods for fitted models: print, summary, coef.

num <- function(x, digits = 3) formatC(x, format = "f", digits = digits)

print_lines <- function(lines) {
  w <- max(nchar(names(lines))) + 2L
  cat(sprintf("%-*s%s\n", w, names(lines), lines), sep = "")
}

fit_title <- function(x) paste0(if (x$model == "RDINA") "R-DINA" else "DINA", " model, joint maximum likelihood")

fit_lines <- function(x) {
  miss <- mean(is.na(x$Y))
  c(Respondents = format(x$N), Items = format(x$J), Attributes = format(x$K),
    if (miss > 0) c("Missing responses" = paste0(num(100 * miss, 1), "%")),
    if (!is.null(x$hierarchy)) c("Hierarchy pairs" = format(nrow(x$hierarchy))),
    Width = format(x$order$width),
    "By elimination" = paste0(num(100 * mean(x$exact, na.rm = TRUE), 1), "%"),
    if (x$model == "DINA") c(Iterations = format(x$iterations)),
    if (!x$converged) c(Converged = "no"),
    "Log-likelihood" = num(x$loglik, 1),
    if (x$model == "RDINA") c("Error rate" = num(x$phi)) else c("Mean guessing" = num(mean(x$g)), "Mean slipping" = num(mean(x$s))))
}

attribute_table <- function(x) {
  a <- x$alpha
  data.frame(attribute = colnames(a), assessed = colSums(!is.na(a)),
             mastered = round(colMeans(a, na.rm = TRUE), 3),
             not_separated = colSums(!x$separated, na.rm = TRUE),
             row.names = NULL, stringsAsFactors = FALSE)
}

item_table <- function(x) {
  data.frame(item = colnames(x$Y), attributes = rowSums(x$Q), answered = colSums(!is.na(x$Y)),
             g = round(unname(x$g), 3), s = round(unname(x$s), 3), row.names = NULL, stringsAsFactors = FALSE)
}

print_table <- function(tab, n, what) {
  if (nrow(tab) > n) cat(sprintf("First %d of %d %s\n", n, nrow(tab), what))
  print(utils::head(tab, n), row.names = FALSE)
}

#' Print, summarize and extract from a fitted model
#'
#' `print` shows the size of the data, how the respondents were classified
#' and one line per attribute. `summary` adds one line per item. `coef`
#' returns the item parameters.
#'
#' In the attribute table, `assessed` is the number of respondents who
#' answered at least one item that requires the attribute, `mastered` is the
#' proportion of them classified as masters, and `not_separated` is the
#' number for whom the attribute is not separated (see [fit_cdm()]).
#' `Width` is the width of the elimination order on the
#' Q-matrix. `By elimination` is the share of the classifications of
#' assessed attributes that come from attribute elimination; the rest come
#' from the search.
#'
#' @param x,object A fit from [fit_cdm()].
#' @param n Largest number of table rows to print.
#' @param ... Not used.
#' @return `print` returns its argument invisibly. `summary` returns a list
#'   with the tables `attributes` and `items`. `coef` returns a data frame
#'   with the columns `item`, `g` and `s`, or the error rate `phi` under the
#'   R-DINA model.
#' @name fit_cdm-methods
NULL

#' @rdname fit_cdm-methods
#' @export
print.fit_cdm <- function(x, n = 20L, ...) {
  cat(fit_title(x), "\n", sep = "")
  print_lines(fit_lines(x))
  cat("\n")
  print_table(attribute_table(x), n, "attributes")
  invisible(x)
}

#' @rdname fit_cdm-methods
#' @export
summary.fit_cdm <- function(object, ...) {
  structure(list(title = fit_title(object), lines = fit_lines(object), attributes = attribute_table(object),
                 items = item_table(object), model = object$model),
            class = "summary.fit_cdm")
}

#' @rdname fit_cdm-methods
#' @export
print.summary.fit_cdm <- function(x, n = 20L, ...) {
  cat(x$title, "\n", sep = "")
  print_lines(x$lines)
  cat("\n")
  print_table(x$attributes, n, "attributes")
  cat("\n")
  print_table(if (x$model == "RDINA") x$items[c("item", "attributes", "answered")] else x$items, n, "items")
  invisible(x)
}

#' @rdname fit_cdm-methods
#' @export
coef.fit_cdm <- function(object, ...) {
  if (object$model == "RDINA") return(c(phi = object$phi))
  data.frame(item = names(object$g), g = unname(object$g), s = unname(object$s), row.names = NULL, stringsAsFactors = FALSE)
}
