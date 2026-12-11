# Helpers for the precomputed website articles (sourced in a hidden chunk).

# The articles must be computed with the released code, not with another
# version of apesens that happens to be installed.
.site_version <- "1.0.1"
if (as.character(utils::packageVersion("apesens")) != .site_version)
  stop("The articles are written for apesens ", .site_version, "; found ",
       utils::packageVersion("apesens"), " in ", find.package("apesens"), ".")

# A number in running text: fixed decimals and a proper minus sign.
num <- function(x, digits = 3) {
  s <- formatC(x, format = "f", digits = digits)
  sub("^-", intToUtf8(8722L), s)
}

# A share in percent.
pct <- function(x, digits = 0) paste0(formatC(100 * x, format = "f", digits = digits), "%")

# An interval in running text.
int <- function(lo, hi, digits = 3) paste0("[", num(lo, digits), ", ", num(hi, digits), "]")

# The running text makes statements about the computed numbers. Each such
# statement is guarded: if a number moves so that the sentence is no longer
# true, knitting stops and the text has to be revised.
must <- function(cond, what) {
  if (!isTRUE(cond)) stop("The text no longer matches the computation: ", what, call. = FALSE)
  invisible(TRUE)
}

# Is `x` equal to `target` at the digits printed in the paper?
same_at <- function(x, target, digits = 3) {
  x <- as.numeric(x); target <- as.numeric(target)
  length(x) == 1L && isTRUE(all.equal(round(x, digits), round(target, digits), tolerance = 1e-12))
}
