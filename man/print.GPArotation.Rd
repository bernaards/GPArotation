\encoding{UTF-8}
\name{print.GPArotation}
\alias{print.GPArotation}
\alias{summary.GPArotation}
\alias{print.summary.GPArotation}
\alias{.sortGPALoadings}
\title{Print and Summary Methods for GPArotation Class Objects}
\usage{
    \method{print}{GPArotation}(x, digits = 3, sortLoadings = TRUE, cutoff = 0.1,
                    rotateMat = FALSE, Table = FALSE, ...)
    \method{summary}{GPArotation}(object, digits = 3, Structure = TRUE, ...)
    \method{print}{summary.GPArotation}(x, cutoff = 0.1, ...)
}
\arguments{
    \item{x}{a \code{GPArotation} or \code{summary.GPArotation} object to print.}
    \item{object}{a \code{GPArotation} object to summarize.}
    \item{digits}{precision of printed numbers.}
    \item{sortLoadings}{logical; if \code{TRUE} (default) factors are sorted
         by descending variance explained and factor signs are adjusted so
         that the sum of loadings per factor is positive. Adapted from
         \code{factanal} sorting conventions. Use \code{sortLoadings = FALSE}
         to display the raw unsorted solution, for example when the factor
         order is meaningful as in bifactor rotation.}
    \item{cutoff}{Numeric. Absolute values strictly below this are considered 
    	  noise/hyperplane. Default is 0.1.}
    \item{rotateMat}{logical; if \code{TRUE} the rotation matrix is displayed.}
    \item{Table}{logical; if \code{TRUE} the iteration table is displayed.}
    \item{Structure}{logical; if \code{TRUE} (default) the structure matrix
         (\code{loadings \%*\% Phi}) is displayed for oblique rotations in
         \code{summary}.}
    \item{...}{further arguments passed to other methods.}
}
\value{
  \code{print.GPArotation} returns the sorted \code{GPArotation}
  object invisibly when \code{sortLoadings = TRUE}, or the unsorted
  object when \code{sortLoadings = FALSE}.
  \code{summary.GPArotation} returns a \code{summary.GPArotation} object
  with sorted loadings and, for oblique rotations, the structure matrix.
  \code{print.summary.GPArotation} returns the object invisibly.
}
\description{
Print and summary methods for objects returned by \code{GPFRSorth},
\code{GPFRSoblq}, \code{GPForth}, or \code{GPFoblq}.
Both \code{print.GPArotation} and \code{summary.GPArotation} apply
consistent factor sorting and sign correction via the internal helper
\code{.sortGPALoadings} when \code{sortLoadings = TRUE}. Factors are
ordered by descending variance explained and signs are adjusted so that
the sum of loadings per factor is positive. This convention matches
that used by \code{\link[stats]{factanal}}.
For oblique rotations, \code{summary.GPArotation} displays both the
pattern matrix (regression coefficients of items on factors, controlling
for factor intercorrelations) and the structure matrix
(\code{loadings \%*\% Phi}, correlations between items and factors)
when \code{Structure = TRUE}. The two matrices coincide for orthogonal
rotations where \eqn{\Phi = I}{Phi = I}.
Output includes contributions of factors via \code{SS loadings}
(sum of squared loadings); see Harman (1976), sections 2.4 and 12.4.
For orthogonal rotations, \code{Proportion Var} and \code{Cumulative Var}
are also shown. For oblique rotations these are suppressed as they are
not meaningful when factors are correlated.
Simple structure quality is reported via two criterion-free per-factor
measures: AUC (Liu and Moustaki, 2024) and FSI (Lorenzo-Seva, 2003).
Higher values indicate cleaner simple structure. These measures are
shown for both orthogonal and oblique rotations and can be used to
compare simple structure quality across rotation methods.
}
\details{
Factor sorting and sign correction are applied consistently in both
\code{print} and \code{summary} via the internal function
\code{.sortGPALoadings}, adapted from \code{factanal} sorting
conventions (R Core Team). This ensures that the pattern matrix shown
by \code{summary} is consistent with the loadings shown by
\code{print}.

The \code{digits} argument controls the number of decimal places
shown in the loadings, structure matrix, and Phi.

Display options such as \code{cutoff} are controlled at print time:
\code{print(summary(x), cutoff = 0.4)}, consistent with standard R
convention.

\subsection{Accessing the rotated loading matrix}{
The rotated loading matrix can be accessed directly via
\code{x\$loadings} for use in further computations. The formatted
output with factor sorting, AUC, FSI, and SS loadings is produced by
\code{print(x)} or simply by typing the object name at the console.
The \code{\link[stats]{loadings}} function from the \pkg{stats} package
can also be used but returns the unsorted matrix without simple
structure measures.
}

\subsection{Convergence and algorithm information}{
The print header reports convergence status, the algorithm used
(\code{algorithm}), and the non-monotone line search window
(\code{fwindow}). If convergence was not obtained, a diagnostic
suggestion is provided based on the algorithm currently in use.
See \code{\link{GPForth}} and \code{\link{GPFoblq}} for details on
algorithm options.
}

For examples see \code{\link{GPFRSorth}} and the package vignettes:
\code{vignette("GPA1guide", package = "GPArotation")}.
}
\references{
  Harman, H.H. (1976) \emph{Modern Factor Analysis}, 3rd ed.
    University of Chicago Press.

  Liu, X., Wallin, G., Chen, Y., and Moustaki, I. (2023). Rotation to
    sparse loadings using \eqn{L^p}{Lp} losses and related inference
    problems. \emph{Psychometrika}, \bold{88}(2), 527--553.
    \doi{10.1007/s11336-023-09911-y}  

  Lorenzo-Seva, U. (2003) A factor simplicity index.
    \emph{Psychometrika}, \bold{68}(1), 49--60.
    \doi{10.1007/BF02296652}
}
\seealso{
  \code{\link{GPFRSorth}},
  \code{\link{GPForth}},
  \code{\link[stats]{factanal}},
  \code{\link[base]{summary}}
}
\examples{
  data(Harman, package = "GPArotation")
  res <- oblimin(Harman8, normalize = TRUE, randomStarts = 100)

  # Print sorted loadings (default)
  print(res)

  # Print unsorted loadings
  print(res, sortLoadings = FALSE)

  # Summary with pattern and structure matrices
  summary(res, Structure = TRUE)

  # Summary without structure matrix
  summary(res, Structure = FALSE)

  # Print with iteration table
  print(res, Table = TRUE)
}
\concept{rotation}
\keyword{multivariate}