\encoding{UTF-8}
\name{Thurstone}
\docType{data}
\alias{Thurstone}
\alias{box20}
\alias{box26}
\title{Thurstone Box Data}
\description{
  Factor loading matrices derived from Thurstone's box data.
}
\usage{
  data(Thurstone)
}
\details{
  Loading the data makes the following objects available:

  \code{box26} is a \eqn{26 \times 3}{26 x 3} unrotated factor loading
  matrix for 26 variables measured on a set of boxes. It appears
  frequently in the rotation literature as a dataset for
  comparing rotation criteria, particularly for assessing local minima.

  \code{box20} is a \eqn{20 \times 3}{20 x 3} unrotated factor loading
  matrix for a subset of 20 variables from the same box data. It is
  used in Jennrich (2002) to illustrate rotation criteria and local
  minima behavior.

  Both matrices are suitable as input to \code{GPForth}, \code{GPFoblq},
  and all rotation wrapper functions in \code{GPArotation}. For a richer
  collection of factor analysis datasets, see the \code{psych} package.
}
\format{
  Two numeric matrices:
  \itemize{
    \item \code{box26}: 26 x 3 matrix of unrotated factor loadings.
    \item \code{box20}: 20 x 3 matrix of unrotated factor loadings.
  }
}
\source{
  Thurstone, L.L. (1947). \emph{Multiple Factor Analysis}.
  University of Chicago Press.
}
\references{
  Jennrich, R.I. (2002). A simple general method for oblique rotation.
  \emph{Psychometrika}, \bold{67}(1), 7--19.
  \doi{10.1007/BF02294706}
}
\seealso{
  \code{\link{GPForth}},
  \code{\link{rotations}},
  \code{\link{Harman}},
  \code{\link{CCAI}},
  \code{\link{WansbeekMeijer}},
  \code{\link{GriffithMulaik}}
}
\keyword{datasets}