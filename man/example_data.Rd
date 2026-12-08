\docType{data}
\name{example_data}
\alias{example_data}
\alias{example_LD}
\alias{example_overlap}
\alias{example_LD_overlap}
\alias{example_LD_overlap_intercept}
\title{Simulated data for the examples of MR2plus}
\format{
Each data set is a list with \code{betaHat_Y} (100 x 3) and \code{betaHat_X} (100 x 10, or 100 x 11 with the intercept),
the arguments \code{LD_matrix} (100 x 100) and/or \code{gencov} (a 13 x 13 x 100 array, 14 x 14 x 100 with the intercept) of \code{\link{MR2}} that
correct the corresponding source of bias, and \code{theta}, the true 10 x 3 matrix of direct effects. The data set
\code{example_LD_overlap_intercept} also has \code{mu}, the average pleiotropic effects. The code that generates them is in
\code{data-raw/simulate_examples.R} of the package sources.
}
\description{
Four small simulated data sets used in the examples of the README and of \code{\link{MR2}}. All have nIV = 100 instrumental
variables (IVs), p = 10 exposures (X1 to X10) and q = 3 responses (Y1 to Y3), in z-score units (standard errors equal to 1).
The only true direct effect is X1 -> Y1 (0.8). The IV-exposure effects are normal (standard deviation 1.5) and all the IVs have a common pleiotropic effect on the three responses (standard deviation 0.5), which
correlates the responses. The estimates are the true effects plus estimation errors.
}
\details{
\itemize{
  \item \code{example_LD}: IVs in LD (four blocks of 10, 40, 20 and 30 IVs, correlation 0.8 between consecutive IVs, decaying with the distance); the estimates inherit the LD.
\item \code{example_overlap}: independent IVs; the GWAS of the traits share participants (error correlation 0.8 between the exposures,
  0.4 between the responses and 0.1 between an exposure and a response).
  \item \code{example_LD_overlap}: LD (correlation 0.5 between consecutive IVs) and the same sample overlap together.
  \item \code{example_LD_overlap_intercept}: as \code{example_LD_overlap}, plus directional pleiotropy (a non-zero average
  pleiotropic effect, 0.6) on Y1; \code{betaHat_X} contains the column \code{Intercept} (ones) and \code{gencov} the
  corresponding row and column of zeros.
}
}
\usage{
data(example_LD)
data(example_overlap)
data(example_LD_overlap)
data(example_LD_overlap_intercept)
}
\keyword{datasets}
