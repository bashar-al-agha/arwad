\name{aw_ordinal_bounds}
\alias{aw_ordinal_bounds}
\title{Bounds on latent Kendall tau from two ordered ratings}
\usage{
aw_ordinal_bounds(counts, threshold = 0, confidence = 0.95)
}
\arguments{
  \item{counts}{Two-dimensional numeric matrix or table of nonnegative
  integer frequencies. Order each margin low to high.
  Do not include missing answers as an ordered category. The total must be
  between 2 and \eqn{2^{27}}.}
  \item{threshold}{Predeclared comparison value in \eqn{[-1, 1]} on the
  Kendall tau scale.}
  \item{confidence}{Confidence level strictly between zero and one.}
}
\description{
Bound the population Kendall tau between two underlying variables with
continuous margins. Each observed rating is formed by fixed nondecreasing
category thresholds on its own variable. No particular copula is assumed.
}
\details{
Let \eqn{c} and \eqn{d} denote the probabilities of strict concordance and
strict discordance for two independent records. If either rating ties, the
latent pair contribution could have either sign. The range of population
values compatible with the ordinal distribution is
\eqn{[2c-1, 1-2d]}. Both endpoints are attainable under these assumptions.
The sample endpoints based on all distinct record pairs are unbiased
estimators of the respective population endpoints under independent,
identically distributed sampling.

The two-limit interval inverts a binary Kullback-Leibler concentration
bound using \eqn{m} disjoint pairs and tail probability \eqn{\alpha/2}
per event, where \eqn{\alpha} equals one minus the confidence level.
The four-limit diagnostic also bounds the respective complementary
probabilities, allocating \eqn{\alpha/4} per event. With probability
at least \code{confidence}, the inner range lies inside the population
identified set and the outer range contains that set. The two-limit and
four-limit procedures reuse the same observations. Choose a procedure
in advance. Their separate confidence statements do not provide a joint
guarantee across procedures.

The target differs from Pearson and polychoric correlations. The method
does not address clustering, weighting or selecting comparisons after
examining the data. For known numbers of incomplete records or a bound
on miscoding, see \code{\link{aw_ordinal_audit}}.
}
\value{
A list with these components.
\item{n, pairs, m}{Sample size, number of unordered distinct record pairs
and \code{floor(n / 2)}, respectively.}
\item{pair_counts}{Mutually exclusive counts of concordant, discordant,
row-only tied, column-only tied and doubly tied pairs.}
\item{ties}{Counts of pairs tied on the row, column, both or either margin.
Row and column counts here include double ties.}
\item{tau_a, tie_share}{Observed Kendall tau-a and the proportion of
distinct pairs tied on either margin.}
\item{sample_bounds}{Sharp extrema over untied latent orderings compatible
with the recorded sample.}
\item{empirical_iid_bounds}{Population bounds treating empirical relative
frequencies as probabilities and drawing with replacement.}
\item{confidence, threshold}{The requested settings.}
\item{kl_lower_probabilities}{Lower confidence limits on the strict pair
probabilities from the two-limit procedure.}
\item{kl_interval, hoeffding_interval}{Two-limit outer confidence range
and a separate outer range from Hoeffding's inequality.}
\item{status}{\code{"above"} or \code{"below"} for strict threshold
exclusion by \code{kl_interval}, otherwise \code{"unresolved"}.}
\item{diagnostic_outer, diagnostic_inner}{Simultaneous outer and inner
confidence ranges from the four-limit procedure. An empty inner range
has two missing endpoints.}
\item{diagnosis}{\code{"above"} or \code{"below"} for strict outer
exclusion, \code{"ambiguous"} for strict inner straddling, and otherwise
\code{"inconclusive"}. Ambiguity means the same ordinal population
probabilities permit latent tau values on both sides of the threshold.}
}
\examples{
a <- matrix(c(2, 1, 1, 2), nrow = 2)
aw_ordinal_bounds(a)$sample_bounds
aw_ordinal_bounds(diag(1, 20), threshold = 0.2)$diagnosis
}
