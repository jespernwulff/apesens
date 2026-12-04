\name{apesens_aie}
\alias{apesens_aie}
\title{Removed: Benchmark-Calibrated Sensitivity Range for the Average
Interaction Effect}
\description{
\code{apesens_aie()} was removed in version 1.0.0; a call stops with a
message. Versions 0.7.0 to 0.9.3 used the name for a what-if range of the
Average Interaction Effect (AIE): the implied AIE under a hypothetical
omitted confounder \eqn{k} times as strong as a benchmark covariate.
}
\usage{
apesens_aie(...)
}
\arguments{
  \item{...}{Ignored.}
}
\details{
The function was removed, with \code{bootstrap_apesens_aie()},
\code{bootstrap_aie_envelope()} and its \code{print} and \code{summary}
methods, for these reasons:
\itemize{
  \item With a correlation prior (\code{cor_XU} other than 0) it treated
    the confounder as unrelated to the second interacted variable. Where
    the benchmark was related to that variable, the implied AIE was off by
    6 to 8 percent of the true AIE in checks against simulated truth.
  \item Its range depended on which of the two interacted variables was
    listed first.
  \item It took the benchmark's strength from a fit without the
    interaction term.
  \item The paper that accompanies the package no longer uses it.
}
The name is not given to another method in this version, so that a call
written for the old function cannot run something else by accident.

What the package offers for interactions:
\itemize{
  \item \code{\link{aie_glm_2way_cc}}: the AIE of two continuous
    regressors and its standard error.
  \item \code{\link{apesens_aie_sbi}}: a simulation-based sensitivity
    interval for the AIE. Its help page says what its simulated corpus
    covers and what it does not.
}
}
\value{
None; the call stops with an error.
}
\seealso{
\code{\link{aie_glm_2way_cc}}, \code{\link{apesens_aie_sbi}}.
}
\keyword{models}
