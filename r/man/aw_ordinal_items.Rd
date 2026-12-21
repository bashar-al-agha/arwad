\name{aw_ordinal_items}
\alias{aw_ordinal_items}
\title{Audit two ordered survey items with one row per eligible record}
\usage{
aw_ordinal_items(x, y, errors = 0, threshold = 0, confidence = 0.95)
}
\arguments{
\item{x, y}{Equal length ordered factors aligned by row, low to high. Use
ordinary NA for a missing response, never an explicit missing factor level.}
\item{errors}{Maximum number of complete records with a possible error.}
\item{threshold}{Prespecified latent Kendall tau threshold in [-1,1].}
\item{confidence}{Confidence level strictly between zero and one.}
}
\description{
Audit ordinal association without silently dropping eligible records.
Check unexpected labels before converting to ordered factors. Include every
eligible record even if both answers are missing.
}
\details{
The assumptions of \code{\link{aw_ordinal_audit}} apply. In particular
the eligible records must be independent and identically distributed,
with continuous latent margins and fixed ordered measurement. Partial pairs
contribute only to the number of incomplete records. The dense table is limited
to one million cells after dropping unused levels.
}
\value{
The result of \code{\link{aw_ordinal_audit}}, plus the complete frequency
table \code{counts} and \code{missing_by_item}, the numbers missing only x,
only y and both. Unobserved levels are dropped, preserving order. With no
complete observations, a single zero cell stands for the empty table.
}
\examples{
x <- ordered(c(1, 1, 2, NA, NA), levels = 1:2)
y <- ordered(c(1, 2, NA, 2, NA), levels = 1:2)
aw_ordinal_items(x, y)$missing_by_item
}
