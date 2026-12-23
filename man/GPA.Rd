\encoding{UTF-8}
\name{GPA}
\alias{GPFRSorth}
\alias{GPFRSoblq}
\alias{GPForth}
\alias{GPFoblq}
\alias{GPForth.legacy}
\alias{GPFoblq.legacy}
\alias{.GPA_RS_engine}

\title{Core Algorithms and Random-Start Wrappers}
\usage{
    GPForth(A, Tmat=diag(ncol(A)), normalize=FALSE, eps=1e-5, maxit=2000, 
       method="varimax", methodArgs=NULL, algorithm = "bb", fwindow = NULL,
       control = NULL)
    GPFoblq(A, Tmat=diag(ncol(A)), normalize=FALSE, eps=1e-5, maxit=2000, 
       method="quartimin", methodArgs=NULL, algorithm = "bb", fwindow = NULL,
       control = NULL)

    GPFRSorth(A, Tmat=NULL, normalize=FALSE, eps=1e-5, maxit=2000, method="varimax", 
       methodArgs=NULL, randomStarts=0, algorithm = "bb", fwindow = NULL, ...)
    GPFRSoblq(A, Tmat=NULL, normalize=FALSE, eps=1e-5, maxit=2000, method="quartimin", 
       methodArgs=NULL, randomStarts=0, algorithm = "bb", fwindow = NULL, ...)
    }
\arguments{
    \item{A}{initial factor loadings matrix for which the rotation 
             criterion is to be optimized.}
    \item{Tmat}{initial rotation matrix.}
    \item{normalize}{see details.}
    \item{eps}{convergence is assumed when the norm of the gradient is smaller
         than \code{eps}.}
    \item{maxit}{maximum number of iterations allowed in the main loop.}
    \item{method}{rotation objective criterion.}
    \item{methodArgs}{a list of additional arguments passed to the rotation objective.}
    \item{randomStarts}{number of random starts (\code{GPFRSorth} and 
         \code{GPFRSoblq} only).}
    \item{algorithm}{Line-search strategy used to calculate step size alpha.}
    \item{fwindow}{integer. Number of previous criterion values used in the 
         non-monotone line search. The default \code{NULL} gives 1 for
         \code{algorithm = "legacy"} and 10 for \code{"bb"} and \code{"cayley"}.}
    \item{control}{an optional list with elements
         \describe{
           \item{\code{alpha0}}{starting step size (default 1). Mainly useful
             when GPA is run repeatedly from the previous solution, as in
             \code{\link{lpT}} and \code{\link{lpQ}}: passing the
             \code{alpha} returned by the previous call avoids searching
             for the step size again.}
           \item{\code{max_halvings}}{maximum number of times the step size
             is halved in one line search (default 10, so at most 11 trial
             steps). If no trial step is accepted, the algorithm stops with
             \code{convergence = FALSE} and a warning.}
         }
         Elements not given take their default values. Can also be passed
         through \code{GPFRSorth}, \code{GPFRSoblq} and the rotation
         functions such as \code{\link{geominQ}}.}
    \item{...}{additional arguments passed to \code{GPForth} or \code{GPFoblq},
         such as \code{eps}, \code{maxit} and \code{control} when calling via
         \code{GPFRSorth} or \code{GPFRSoblq}.}
}
\value{
  A \code{GPArotation} object which is a list with elements:
  \item{loadings}{The rotated loadings matrix, one column per factor.
       If random starts were requested, this is the solution with the
       lowest criterion value.}
  \item{Th}{The rotation matrix, satisfying
       \code{loadings \%*\% t(Th) = A} for orthogonal rotation and
       \code{loadings = A \%*\% solve(t(Th))} for oblique rotation.}
  \item{Table}{A matrix recording the iteration history: iteration
       number, criterion value, log10 of the gradient norm, and step
       size (alpha).}
  \item{method}{A string indicating the rotation criterion.}
  \item{orthogonal}{A logical indicating if the rotation is orthogonal.}
  \item{convergence}{A logical indicating if convergence was obtained.
       \code{FALSE} if \code{maxit} was reached, if the line search found
       no acceptable step (the algorithm then stops with a warning), or, for
       oblique rotation, if factors collapsed.}
  \item{nEval}{The number of criterion and gradient evaluations.}
  \item{Phi}{\code{t(Th) \%*\% Th}, the covariance matrix of the rotated
       factors. Omitted (\code{NULL}) for orthogonal rotations.}
  \item{Gq}{The gradient of the criterion at the rotated loadings.}
  \item{alpha}{Step size of the last accepted step (\code{alpha0} if no
       step was taken). Can be passed as \code{control = list(alpha0 = alpha)}
       to a subsequent call.}
  \item{lineSearchFailed}{A logical indicating if the algorithm stopped
       because no trial step in the line search was accepted. In that case
       \code{convergence} is \code{FALSE}.}
  \item{randStartChar}{A named vector summarising random start results:
       \code{randomStarts}, \code{Converged}, \code{atMinimum},
       \code{localMins}. Only present when \code{randomStarts > 1}.}
}
\description{
  Gradient projection rotation optimization routines for orthogonal and
  oblique factor rotation. These functions can be used directly to rotate
  a loadings matrix, or indirectly through a rotation objective passed to
  a factor estimation routine such as \code{\link[stats]{factanal}}.
}\details{
The \code{GPFRSorth} and \code{GPFRSoblq} functions serve as the primary user 
interfaces for orthogonal and oblique rotations, respectively. They act as wrappers 
for the core GP algorithms (\code{GPForth} for orthogonal rotation and \code{GPFoblq} 
for oblique rotation), extending them with the ability to perform multiple random starts. 
Any additional arguments provided to these wrappers are passed directly down to the 
underlying GP algorithms. While the wrappers are generally recommended, the core 
functions \code{GPForth} and \code{GPFoblq} can also be invoked directly.

All of these functions require an initial loadings matrix, \code{A}, which fixes 
the equivalence class over which the optimization is performed. This matrix must be 
the solution to an orthogonal factor analysis problem, such as one obtained from 
\code{factanal} or another factor estimation routine.

Mathematically, a general rotation of a matrix \code{A} is defined as 
\code{A \%*\% solve(t(Th))}. In the case of orthogonal rotation, 
the initial rotation matrix \code{Tmat} is orthonormal, which simplifies the 
rotation formula to \code{A \%*\% Th}. In all scenarios, the final rotation 
matrix \code{Th} is computed by the GP rotation algorithm.

An accessible introduction to gradient projection algorithms for
factor rotation is provided in Mansolf and Reise (2016).

\subsection{The \code{normalize} argument}{
The \code{normalize} argument specifies whether and how the loadings matrix 
should be normalized prior to rotation, and subsequently denormalized after rotation.

\itemize{
  \item If \code{FALSE} (the default), no normalization is performed.
  \item If \code{TRUE}, Kaiser normalization is applied so that the 
  squared row entries of the normalized matrix \code{A} sum to 1.0. 
  This procedure is sometimes referred to as Horst normalization.
  \item If provided as a \strong{vector} (which must have a length equal to 
  the number of indicators, i.e., the number of rows in \code{A}), 
  the columns of \code{A} are divided by this vector before rotation and multiplied by it afterward.
  \item If provided as a \strong{function}, it can be used to apply a 
  custom normalization scheme. The function must take \code{A} as an 
  argument and return a vector, which is then applied in the same manner 
  as the vector input described above. See \code{\link{NormalizingWeight}} 
  for an example implementing Cureton-Mulaik normalization.
}

For a detailed investigation into how normalization affects factor rotations, 
including its potential impact on the qualitative interpretation of loadings, see Nguyen and Waller (2022).
}

\subsection{The \code{method} argument}{
The \code{method} argument takes a string specifying the rotation objective function. 
By default, oblique rotations use \code{"quartimin"}, while orthogonal rotations 
default to \code{"varimax"}. The package supports a comprehensive suite of rotation 
objectives: \code{"oblimin"}, \code{"quartimin"}, \code{"target"}, \code{"pst"}, 
\code{"oblimax"}, \code{"entropy"}, \code{"quartimax"}, \code{"Varimax"}, 
\code{"simplimax"}, \code{"bentler"}, \code{"tandemI"}, \code{"tandemII"}, 
\code{"geomin"}, \code{"cf"}, \code{"infomax"}, \code{"mccammon"}, \code{"bifactor"}, 
\code{"lp"}, and \code{"varimin"}.

Internally, this string is prefixed with \code{"vgQ."} to invoke the actual 
calculation function (see \code{\link{vgQ}} for underlying mathematical details). 
It is important to note that several rotation criteria --- specifically \code{"oblimin"}, 
\code{"target"}, \code{"pst"}, \code{"simplimax"}, \code{"geomin"}, \code{"cf"}, and 
\code{"lp"} --- require one or more supplementary arguments. These additional arguments 
can be seamlessly passed via the \code{methodArgs} list in the wrapper functions. 
Default values and direct usage examples for these arguments can be found in the 
\code{\link{rotations}} documentation.
}

\subsection{The \code{randomStarts} argument}{
Because factor rotation criteria frequently suffer from local minima, 
trying multiple starting configurations can help identify a superior solution. 
The \code{randomStarts} argument, available exclusively in the \code{GPFRSorth} 
and \code{GPFRSoblq} wrappers, facilitates this robust search approach.

\itemize{
  \item By default, \code{randomStarts = 0}, which defaults to using the 
  identity matrix as the initial rotation matrix \code{Tmat}. The initial 
  rotation matrix \code{Tmat} can also be set by the user.
  \item Setting \code{randomStarts = 1} initializes \code{Tmat} with a single random matrix.
  \item Setting \code{randomStarts > 1} attempts multiple random starts and 
  returns the rotated loadings matrix that achieved the lowest criterion value 
  \code{f} across all attempts. Note that this returned solution is technically 
  still a local minimum, and is not guaranteed to be the global minimum. 
  Users are encouraged to review the random start diagnostics detailed in the package examples.
}

Under the hood, an internal, unexported engine named \code{.GPA_RS_engine} 
safely manages the random start loop, tracks convergence diagnostics, and handles 
factor correlation matrix naming.

While the core algorithms \code{GPForth} and \code{GPFoblq} do not support the 
\code{randomStarts} argument directly, users can manually supply a single random 
initial rotation matrix to them using \code{Tmat = \link{Random.Start}(ncol(A))}.
}

\subsection{The \code{algorithm} argument}{
The \code{algorithm} argument controls how the step size \eqn{\alpha} is initialized
at each iteration of the gradient projection loop. Three options are available:

\describe{
  \item{\code{"legacy"}}{The original Bernaards and Jennrich (2005) heuristic:
    \eqn{\alpha} is doubled at the start of each iteration and halved until the
    Armijo sufficient decrease condition is satisfied. Simple and reliable,
    particularly for smooth orthogonal criteria. This is the default for all
    orthogonal rotations and for target and PST rotations.}

  \item{\code{"bb"}}{Barzilai-Borwein (BB) step size initialization. Uses the
    ratio of successive changes in the rotation matrix and projected gradient to
    estimate a good starting step size automatically:
    \deqn{\alpha_{BB} = \frac{\|\Delta T\|^2}{|\langle \Delta T, \Delta G_p \rangle|}}
    where \eqn{\Delta T = T_k - T_{k-1}} and \eqn{\Delta G_p = G_{p,k} - G_{p,k-1}}
    are the changes in the rotation matrix and projected gradient between consecutive
    iterations. The BB estimate is then used as the starting point for the Armijo
    line search. Benchmarking shows meaningful speedups for oblique rotation criteria
    on larger matrices (50 variables or more) with many random starts, particularly
    for non-smooth criteria such as \code{simplimax}. This is the default for all
    oblique rotations except target and PST.}

  \item{\code{"cayley"}}{The Cayley transform retraction for orthogonal rotations
    (Wen and Yin, 2013).
    Instead of projecting back onto the orthogonal manifold via SVD, the Cayley
    transform produces an exactly orthogonal update in closed form:
    \deqn{T_{k+1} = \left(I + \frac{\alpha}{4} W\right)^{-1}
                    \left(I - \frac{\alpha}{4} W\right) T_k}
    where \eqn{W = G_p T_k^T - T_k G_p^T} is a skew-symmetric matrix derived
    from the projected gradient. Because \eqn{W T_k = 2 G_p}, the factor
    \eqn{\alpha/4} makes the Cayley step agree with the SVD step
    \eqn{T_k - \alpha G_p} to first order in \eqn{\alpha}. The Cayley transform avoids the SVD decomposition
    at each iteration and can be faster for larger orthogonal problems. Available
    for orthogonal rotations only.}
}

\itemize{
  \item \code{algorithm = "bb"} with \code{fwindow = 10} is the default
    for all rotation criteria.
  \item \code{algorithm = "cayley"} is available for orthogonal rotations
    and can be specified explicitly by the user.
  \item \code{algorithm = "legacy"} (with the default \code{fwindow},
    which is then 1) reproduces the step size and monotone line search of
    Jennrich (2001, 2002).
}

In all algorithms, a trial step is accepted only if it satisfies the
line search condition below. The step size is halved at most
\code{control$max_halvings} times (default 10); if no acceptable step is found, the algorithm stops with a warning and
\code{convergence = FALSE}; the returned loadings, rotation matrix and
criterion value all refer to the last accepted iterate.

Users can override the default by passing \code{algorithm} explicitly to any
rotation function or directly to \code{GPForth} and \code{GPFoblq}.
}

\subsection{The \code{fwindow} argument}{
The \code{fwindow} argument controls the width of the non-monotone line search
window (Zhang and Hager, 2004). At each iteration, the Armijo sufficient decrease
condition is evaluated against the maximum criterion value over the last
\code{fwindow} iterations rather than just the immediately preceding value:

\deqn{f(T_{k+1}) < \max_{j \in W_k} f(T_j) - 0.5\, s^2\, \alpha}

where \eqn{W_k} is the window of the last \code{fwindow} iterates and \eqn{s}
is the projected gradient norm.

\itemize{
  \item \code{fwindow = 1} (default for \code{"legacy"}) reduces to the standard
    monotone Armijo condition --- the criterion must decrease at every iteration.
  \item \code{fwindow > 1} allows temporary increases in the criterion value,
    which can help the algorithm escape flat regions and shallow local minima.
    This is particularly beneficial in combination with \code{algorithm = "bb"}.
  \item \code{fwindow = 10} is the default for \code{algorithm = "bb"} and
    \code{algorithm = "cayley"}.
  \item The default \code{fwindow = NULL} selects 1 or 10 according to
    \code{algorithm}.
}

Benchmarking across matrix sizes and rotation criteria suggests that
\code{fwindow = 10} with \code{algorithm = "bb"} provides the best balance
of speed and solution quality for oblique rotations on larger models.
For orthogonal rotations with \code{algorithm = "legacy"}, \code{fwindow = 1}
is recommended as larger windows can slow convergence.
}

\subsection{Legacy functions}{
The original implementations authored by Bernaards and Jennrich (2005) have been 
retained as \code{GPForth.legacy} and \code{GPFoblq.legacy}. These functions are 
kept purely for historical reference and backward compatibility for reproducibility. 
They are not exported into the package namespace, meaning they must be explicitly 
invoked using the triple-colon operator:
\preformatted{
GPArotation:::GPForth.legacy(A, method = "varimax")
GPArotation:::GPFoblq.legacy(A, method = "quartimin")
}
The results generated by these legacy functions should be numerically identical 
to those produced by the current implementations when \code{algorithm = "legacy"}
and \code{fwindow = 1} are used, except in the rare case where the line search
finds no acceptable step: the legacy functions then accept the last trial step,
as in the original code, whereas the current implementations stop.
}
}

\seealso{
   \code{\link{rotations}},
   \code{\link{Random.Start}},
   \code{\link[stats]{factanal}},
   \code{\link{Harman8}},
   \code{\link{box26}},
   \code{\link{CCAI}},
   \code{\link{NetherlandsTV}}
}
\examples{
  # --- Basic rotation calls ---
  data(Harman, package = "GPArotation")           # 8 physical variables
  quartimax(Harman8)                              # direct rotation call
  GPFRSorth(Harman8, method = "quartimax")        # equivalent via wrapper
  GPFRSoblq(Harman8, method = "quartimin", normalize = TRUE)
  loadings(quartimin(Harman8, normalize = TRUE))  # extract loadings directly

  # --- Passing criterion arguments via methodArgs ---
  # Crawford-Ferguson family: kappa selects the criterion.
  # For box26: p = 26 variables, m = 3 factors.
  # Equamax:  kappa = m / (2 * p) = 3 / 52
  # Parsimax: kappa = (m - 1) / (p + m - 2) = 2 / 27
  data(Thurstone, package = "GPArotation") # 26 variable box problem 
  GPFRSoblq(box26, method = "cf", methodArgs = list(kappa = 3/52))  # Equamax
  GPFRSoblq(box26, method = "cf", methodArgs = list(kappa = 2/27))  # Parsimax
  
  # --- Two-step vs single-step factanal for oblique rotation ---
  #
  # The recommended approach for oblique rotation is the two-step procedure:
  # (1) obtain unrotated loadings from factanal, then
  # (2) rotate separately using GPArotation.
  # This gives full control over the rotation, including random starts.
  #
  # Prior to R 4.5.1, the single-step approach (rotation inside factanal)
  # had a bug in factor reordering after oblique rotation. 
  # This was fixed by the R core team in R 4.5.1.

  data("WansbeekMeijer", package = "GPArotation")

  # Step 1: unrotated 3-factor solution
  fa.unrotated <- factanal(factors = 3, covmat = NetherlandsTV,
                           normalize = TRUE, rotation = "none")

  # Step 2: oblique Crawford-Ferguson rotation with kappa = 0.3
  # (non-standard kappa, not corresponding to any named special case)
  set.seed(44)
  fa.cf <- cfQ(fa.unrotated, kappa = 0.3, normalize = TRUE, randomStarts = 100)
  fa.cf

  # Single-step via factanal - correct in R >= 4.5.1
  if (getRversion() >= "4.5.1") {
    set.seed(44)
    fa.factanal <- factanal(factors = 3, covmat = NetherlandsTV, rotation = "cfQ",
      control = list(rotate = list(normalize = TRUE, kappa = 0.3, randomStarts = 100)))
    # The two approaches should agree after sorting
    fa.sorted <- print(fa.cf, sortLoadings = TRUE)
    cat("Maximum difference in loadings between two-step and single-step:\n")
    print(max(abs(abs(fa.sorted$loadings) - abs(fa.factanal$loadings))))
  } else {
    cat("Single-step factanal oblique rotation requires R >= 4.5.1.\n")
    cat("Use the two-step procedure above for correct results.\n")
  }

  # --- Displaying rotation output ---
  origdigits <- options("digits")
  data("CCAI", package = "GPArotation")
  fa.unrotated <- factanal(factors = 3, covmat = CCAI_R, n.obs = 461, rotation = "none")
  res <- oblimin(fa.unrotated, gam = -0.5, randomStarts = 20)
                                    # gam = -0.5: more orthogonal than quartimin
  res                               # default print
  print(res)                        # equivalent to above
  print(res, Table = TRUE)          # include iteration table
  print(res, rotateMat = TRUE)      # include rotating matrix
  print(res, digits = 2)            # rounded to 2 decimal places
  summary(res)                      # pattern and structure matrices for oblique rotation
  summary(res, Structure = FALSE)   # pattern matrix only
  options(digits = origdigits$digits)
  
  \donttest{
  # --- Random start diagnostics ---
  # When randomStarts > 1, the output includes randStartChar which summarizes
  # the random start results:
  #   randomStarts : number of random starts attempted
  #   Converged    : number of starts that converged
  #   atMinimum    : number of starts at the same lowest minimum
  #   localMins    : number of distinct local minima found
  data(Thurstone, package = "GPArotation")
  res <- GPFRSoblq(box26, method = "geomin", normalize = TRUE, randomStarts = 50)
  res$randStartChar

  # --- Factor ordering ---
  # Raw GPArotation output is unsorted — factors may appear in any order
  # depending on the starting matrix. Use print() to obtain sorted loadings.
  # Once sorted, repeated calls to print() are stable.
  set.seed(334)
  xusl <- quartimin(Harman8, normalize = TRUE, randomStarts = 100)

  loadings(xusl)                                        # unsorted raw output
  max(abs(print(xusl)$loadings - xusl$loadings)) == 0  # FALSE: print() reorders
  xsl <- print(xusl)                                    # capture sorted result
  max(abs(print(xsl)$loadings - xsl$loadings)) == 0    # TRUE: already sorted
  
  # --- Normalization ---
  # Kaiser normalization
  data("CCAI", package = "GPArotation")
  fa.unrotated <- factanal(factors = 3, covmat = CCAI_R, n.obs = 461, rotation = "none")
  oblimin(fa.unrotated, normalize = TRUE, randomStarts = 100)
    data("CCAI", package = "GPArotation")
  res.u <- factanal(covmat = CCAI_R, factors = 4, rotation = "none",
                    n.obs = 461)

  # TandemI --- non-smooth orthogonal, BB and Cayley both faster
  res.t1l <- tandemI(res.u, algorithm = "legacy", fwindow =  1, maxit = 10000)
  res.t1b <- tandemI(res.u, algorithm = "bb",     fwindow = NULL)
  res.t1c <- tandemI(res.u, algorithm = "cayley", fwindow = 10)
  cat("TandemI   legacy:", nrow(res.t1l$Table) - 1, "iterations\n")
  cat("TandemI   bb:    ", nrow(res.t1b$Table) - 1, "iterations",
      " max diff:", format(max(abs(res.t1l$loadings - res.t1b$loadings)),
                           scientific = TRUE, digits = 2), "\n")
  cat("TandemI   cayley:", nrow(res.t1c$Table) - 1, "iterations",
      " max diff:", format(max(abs(res.t1l$loadings - res.t1c$loadings)),
                           scientific = TRUE, digits = 2), "\n")

  # Entropy --- orthogonal, BB and Cayley both faster
  res.t2l <- entropy(res.u, algorithm = "legacy", fwindow =  1, maxit = 10000)
  res.t2b <- entropy(res.u, algorithm = "bb",     fwindow = NULL)
  res.t2c <- entropy(res.u, algorithm = "cayley", fwindow = 10)
  cat("Entropy   legacy:", nrow(res.t2l$Table) - 1, "iterations\n")
  cat("Entropy   bb:    ", nrow(res.t2b$Table) - 1, "iterations",
      " max diff:", format(max(abs(res.t2l$loadings - res.t2b$loadings)),
                           scientific = TRUE, digits = 2), "\n")
  cat("Entropy   cayley:", nrow(res.t2c$Table) - 1, "iterations",
      " max diff:", format(max(abs(res.t2l$loadings - res.t2c$loadings)),
                           scientific = TRUE, digits = 2), "\n")

  # Oblimin --- smooth oblique, BB faster, same solution
  res.ol <- oblimin(res.u, algorithm = "legacy", fwindow =  1, maxit = 10000)
  res.ob <- oblimin(res.u, algorithm = "bb",     fwindow = NULL)
  cat("Oblimin   legacy:", nrow(res.ol$Table) - 1, "iterations\n")
  cat("Oblimin   bb:    ", nrow(res.ob$Table) - 1, "iterations",
      " max diff:", format(max(abs(res.ol$loadings - res.ob$loadings)),
                           scientific = TRUE, digits = 2), "\n")

  # Simplimax --- non-smooth oblique with many local minima.
  # BB finds a substantially better solution in fewer iterations.
  # Difference in loadings reflects different local minima, not noise.
  res.sl <- simplimax(res.u, algorithm = "legacy", fwindow =  1, maxit = 10000)
  res.sb <- simplimax(res.u, algorithm = "bb",     fwindow = NULL)
  cat("Simplimax legacy:", nrow(res.sl$Table) - 1, "iterations",
      " f =", round(res.sl$Table[nrow(res.sl$Table), 2], 6), "\n")
  cat("Simplimax bb:    ", nrow(res.sb$Table) - 1, "iterations",
      " f =", round(res.sb$Table[nrow(res.sb$Table), 2], 6), "\n")
  cat("BB found a lower criterion value --- better solution quality.\n")
  }
}
\author{Coen A. Bernaards and Robert I. Jennrich
        with some R modifications by Paul Gilbert}
\references{
Barzilai, J. and Borwein, J.M. (1988) Two-point step size gradient
    methods. \emph{IMA Journal of Numerical Analysis}, \bold{8}, 141--148.
    \doi{10.1093/imanum/8.1.141}

Bernaards, C.A. and Jennrich, R.I. (2005) Gradient Projection Algorithms
    and Software for Arbitrary Rotation Criteria in Factor Analysis.
    \emph{Educational and Psychological Measurement}, \bold{65}, 676--696.
    \doi{10.1177/0013164404272507}

Jennrich, R.I. (2001) A simple general procedure for orthogonal rotation.
    \emph{Psychometrika}, \bold{66}, 289--306.
    \doi{10.1007/BF02294840}

Jennrich, R.I. (2002) A simple general method for oblique rotation.
    \emph{Psychometrika}, \bold{67}(1), 7--20.
    \doi{10.1007/BF02294706}

Mansolf, M. and Reise, S.P. (2016) Exploratory Bifactor Analysis:
    The Schmid-Leiman Orthogonalization and Jennrich-Bentler Analytic Rotations.
    \emph{Multivariate Behavioral Research}, \bold{51}(5), 698--717.
    \doi{10.1080/00273171.2016.1215898}

Nguyen, H.V. and Waller, N.G. (2023) Local minima and factor rotations
    in exploratory factor analysis. \emph{Psychological Methods},
    \bold{28}(5), 1122--1141.
    \doi{10.1037/met0000467}
    
Wen, Z. and Yin, W. (2013) A feasible method for optimization with
  orthogonality constraints. \emph{Mathematical Programming}, \bold{142},
  397--434. \doi{10.1007/s10107-012-0584-1}

Zhang, H. and Hager, W.W. (2004) A nonmonotone line search technique
  and its application to unconstrained optimization.
  \emph{SIAM Journal on Optimization}, \bold{14}(4), 1043--1056.
  \doi{10.1137/S1052623403428208}

   }
\concept{rotation}
\keyword{multivariate}
