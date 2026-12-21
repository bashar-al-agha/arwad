\name{aw_ordinal_audit}
\alias{aw_ordinal_audit}
\title{Audit latent Kendall tau with incomplete or potentially miscoded ratings}
\usage{
aw_ordinal_audit(counts, missing = 0, errors = 0, threshold = 0,
                 confidence = 0.95)
}
\arguments{
  \item{counts}{Two-dimensional numeric matrix or table of nonnegative integer
  frequencies for complete records. Order each margin low to high.
  Do not include missing answers as an ordered category.}
  \item{missing}{Number of eligible records with one or both ratings unavailable.
  Exclude these records from \code{counts}.}
  \item{errors}{Upper bound on the number of complete records with either or
  both ratings potentially replaced. Each record counts once.}
  \item{threshold}{Predeclared comparison value in \eqn{[-1, 1]} on the
  Kendall tau scale.}
  \item{confidence}{Confidence level strictly between zero and one.}
}
\description{
Assess the target of \code{\link{aw_ordinal_bounds}} under bounded record
errors and a known number of incomplete records. This is a research diagnostic.
}
\details{
The clean eligible sample must be independent and identically distributed
with continuous latent margins and fixed nondecreasing coarsening of each
rating. Its size, including incomplete records, must be between 2 and
\eqn{2^{27}}. Missingness and replacements may depend arbitrarily on
the clean sample. The audit allows any categories for both ratings of each
affected record. It requires a known eligible sample size and does not
address clustering, weighting, unknown selection, or post hoc selection of
the variables.

For each of four pair events, subtract the smaller of the number of complete
pairs touching the error budget and the sum of the largest incident event
counts for that many records. Clamp at zero. Divide the guaranteed counts
by all eligible pairs. Monotonicity of the lower KL limits preserves the
four-limit coverage of \code{aw_ordinal_bounds} for the identified set of
the clean population. No claim about the actual error count is inferred
from the observed table.

The baseline sets the error budget to zero while keeping the number of
missing records fixed. As the budget rises the outer range expands and
the inner range shrinks. Binary search locates the last budget at which
the baseline diagnosis is still certified. A larger error budget need
not invalidate the underlying conclusion.
}
\value{
A list with these components.
\item{n, observed, missing, errors}{Eligible, complete and incomplete record
counts and the specified error budget.}
\item{pairs, observed_pairs}{Numbers of unordered pairs in the eligible and
complete samples, respectively.}
\item{threshold, confidence}{The requested settings.}
\item{guaranteed}{Lower counts for strict concordance, strict discordance
and the respective complements. Ties on either variable satisfy both
complementary events.}
\item{sample_bounds}{Conservative sample envelope for latent Kendall tau.}
\item{diagnostic_outer, diagnostic_inner}{Simultaneous outer and inner
confidence ranges for the clean population identified set. An empty inner
range has two missing endpoints.}
\item{diagnosis}{\code{"above"} or \code{"below"} for strict outer exclusion,
\code{"ambiguous"} for strict inner straddling and otherwise
\code{"inconclusive"}.}
\item{baseline_diagnosis}{The diagnosis with zero errors and unchanged
missing count.}
\item{certified_errors}{Largest budget preserving the baseline verdict, or
\code{NA} when the baseline is inconclusive. Zero means the baseline alone
passed. This conservative tolerance neither estimates the error count nor
locates the exact number of changes required to overturn a conclusion.}
}
\examples{
z <- aw_ordinal_audit(diag(100, 5), missing = 10, errors = 5)
z$diagnosis
z$certified_errors
}
