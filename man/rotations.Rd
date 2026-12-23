\encoding{UTF-8}
\name{rotations}
\alias{rotations}
\alias{oblimin}
\alias{quartimin}
\alias{targetT}
\alias{targetQ}
\alias{pstT}
\alias{pstQ}
\alias{oblimax}
\alias{entropy}
\alias{quartimax}
\alias{Varimax}
\alias{simplimax}
\alias{bentlerT}
\alias{bentlerQ}
\alias{tandemI}
\alias{tandemII}
\alias{geominT}
\alias{geominQ}
\alias{bigeominT}
\alias{bigeominQ}
\alias{cfT}
\alias{cfQ}
\alias{equamax}
\alias{parsimax}
\alias{infomaxT}
\alias{infomaxQ}
\alias{mccammon}
\alias{varimin}
\alias{binormamin}
\alias{bifactorT}
\alias{bifactorQ}
\alias{lpT}
\alias{lpQ}

\title{Rotations Functions Using Gradient Projection Algorithms}
\usage{
    oblimin(A, Tmat = NULL, gam=0, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    quartimin(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    targetT(A, Tmat = NULL, Target = NULL, normalize = FALSE, randomStarts = 0, 
        algorithm = "bb", fwindow = NULL, ...) 
    targetQ(A, Tmat = NULL, Target = NULL, normalize = FALSE, randomStarts = 0, 
        algorithm = "bb", fwindow = NULL, ...)
    pstT(A, Tmat = NULL, W = NULL, Target = NULL, normalize = FALSE,
        randomStarts = 0, algorithm = "bb", fwindow = NULL, ...)
    pstQ(A, Tmat = NULL, W = NULL, Target = NULL, normalize = FALSE,
        randomStarts = 0, algorithm = "bb", fwindow = NULL, ...)
    oblimax(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    entropy(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    quartimax(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    Varimax(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    simplimax(A, Tmat = NULL, k = NULL, normalize=FALSE, 
        randomStarts=0, algorithm = "bb", fwindow = NULL,...)
    bentlerT(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    bentlerQ(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    tandemI(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    tandemII(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    geominT(A, Tmat = NULL, delta=0.01, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    geominQ(A, Tmat = NULL, delta=0.01, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    bigeominT(A, Tmat = NULL, delta=0.01, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    bigeominQ(A, Tmat = NULL, delta=0.01, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    cfT(A, Tmat = NULL, kappa=0, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    cfQ(A, Tmat = NULL, kappa=0, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    equamax(A, Tmat = NULL, kappa=NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    parsimax(A, Tmat = NULL, kappa=NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    infomaxT(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    infomaxQ(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    mccammon(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    binormamin(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    varimin(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    bifactorT(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    bifactorQ(A, Tmat = NULL, normalize=FALSE, randomStarts=0, 
        algorithm = "bb", fwindow = NULL, ...)
    lpT(A, Tmat=diag(ncol(A)), p=1, normalize=FALSE, eps=1e-05, maxit=2000, 
            randomStarts=0, gpaiter=5, control=NULL) 
    lpQ(A, Tmat=diag(ncol(A)), p=1, normalize=FALSE, eps=1e-05, maxit=2000, 
        randomStarts=0, gpaiter=5, control=NULL)
    }
    
\arguments{
    \item{A}{an initial loadings matrix to be rotated.}
    \item{Tmat}{initial rotation matrix.}
    \item{gam}{See details. Obliqueness parameter (\eqn{\gamma} in the mathematical definition).
          0=Quartimin, .5=Biquartimin, 1=Covarimin. }
    \item{Target}{rotation target for objective calculation.}
    \item{W}{weighting of each element in target.}
    \item{k}{number of close to zero loadings.}
    \item{delta}{constant added to \eqn{\Lambda^2}{Lambda^2} in the objective calculation.}
    \item{kappa}{see details.}
    \item{normalize}{parameter passed to optimization routine (GPForth or GPFoblq).}
    \item{eps}{convergence tolerance passed to \code{GPForth} or \code{GPFoblq} via \code{...}.
         Convergence is assumed when the norm of the gradient is smaller than \code{eps}.
         Default is \code{1e-5}.}
    \item{maxit}{maximum number of iterations passed to \code{GPForth} or \code{GPFoblq} 
         via \code{...}. Default is \code{2000}.}
    \item{randomStarts}{parameter passed to optimization routine (GPFRSorth or GPFRSoblq).}
    \item{algorithm}{Line-search strategy used to calculate step size alpha.}    
    \item{fwindow}{integer. Number of previous criterion values used in the 
         non-monotone line search. The default \code{NULL} gives 1 for
         \code{algorithm = "legacy"} and 10 for \code{"bb"} and \code{"cayley"}.}
    \item{p}{Component-wise \eqn{L^p}{Lp}, where 0 < p \eqn{=<}{=<} 1. }
	  \item{gpaiter}{Maximum iterations for GPA rotation loop in \eqn{L^p}{Lp} rotation.}
    \item{control}{For \code{lpT} and \code{lpQ}: an optional list with
         \code{alpha0} and \code{max_halvings} (default 20 for
         \eqn{L^p}{Lp}); see \code{\link{GPForth.lp}}.}
    \item{...}{additional arguments passed to \code{GPForth} or \code{GPFoblq}, 
         including \code{eps}, \code{maxit} and \code{control} (see
         \code{\link{GPForth}}).}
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
  \item{convergence}{A logical indicating if convergence was obtained.}
  \item{Phi}{\code{t(Th) \%*\% Th}, the covariance matrix of the rotated
       factors. Omitted (\code{NULL}) for orthogonal rotations.}
  \item{Gq}{The gradient of the criterion at the rotated loadings.}
  \item{randStartChar}{A named vector summarising random start results:
       \code{randomStarts}, \code{Converged}, \code{atMinimum},
       \code{localMins}. Only present when \code{randomStarts > 1}.}
}
\description{
   Optimize factor loading rotation objective.
}

\details{
These functions optimize a rotation objective. They can be used directly or the
function name can be passed to factor analysis functions like \code{factanal}.
Several of the function names end in T or Q, which indicates if they are
orthogonal or oblique rotations (using \code{GPFRSorth} or \code{GPFRSoblq}
respectively). The gradient projection algorithms are described in
Bernaards and Jennrich (2005).
    \tabular{lll}{
 \code{oblimin}   \tab oblique    \tab oblimin family; \code{gam} controls obliqueness \cr
 \code{quartimin} \tab oblique    \tab oblimin with \code{gam = 0} \cr
 \code{targetT}   \tab orthogonal \tab rotation towards a target matrix \cr
 \code{targetQ}   \tab oblique    \tab rotation towards a target matrix \cr
 \code{pstT}      \tab orthogonal \tab partially specified target rotation \cr
 \code{pstQ}      \tab oblique    \tab partially specified target rotation \cr
 \code{oblimax}   \tab oblique    \tab maximizes overall kurtosis of loadings \cr
 \code{entropy}   \tab orthogonal \tab minimizes entropy of squared loadings \cr
 \code{quartimax} \tab orthogonal \tab maximizes variance of squared loadings within variables \cr
 \code{Varimax}   \tab orthogonal \tab maximizes variance of squared loadings within factors \cr
 \code{simplimax} \tab oblique    \tab minimizes the k smallest squared loadings \cr
 \code{bentlerT}  \tab orthogonal \tab invariant pattern simplicity \cr
 \code{bentlerQ}  \tab oblique    \tab invariant pattern simplicity \cr
 \code{tandemI}   \tab orthogonal \tab factors share high loadings on same variables \cr
 \code{tandemII}  \tab orthogonal \tab factors do not share high loadings on same variables \cr
 \code{geominT}   \tab orthogonal \tab minimizes geometric mean of squared loadings \cr
 \code{geominQ}   \tab oblique    \tab minimizes geometric mean of squared loadings \cr
 \code{bigeominT} \tab orthogonal \tab geomin with a general factor in column 1 \cr
 \code{bigeominQ} \tab oblique    \tab geomin with a general factor in column 1 \cr
 \code{cfT}       \tab orthogonal \tab Crawford-Ferguson family; \code{kappa} controls complexity \cr
 \code{cfQ}       \tab oblique    \tab Crawford-Ferguson family; \code{kappa} controls complexity \cr
 \code{equamax}   \tab orthogonal \tab Crawford-Ferguson with \code{kappa = m/(2p)} \cr
 \code{parsimax}  \tab orthogonal \tab Crawford-Ferguson with \code{kappa = (m-1)/(p+m-2)} \cr
 \code{infomaxT}  \tab orthogonal \tab infomax information criterion \cr
 \code{infomaxQ}  \tab oblique    \tab infomax information criterion \cr
 \code{mccammon}  \tab orthogonal \tab minimizes entropy ratio across factors \cr
 \code{binormamin}\tab oblique 	  \tab minimizes cross-factor covariation of squared loadings \cr
 \code{varimin}   \tab orthogonal \tab minimizes variance of squared loadings within factors \cr
 \code{bifactorT} \tab orthogonal \tab bifactor; general factor in column 1 \cr
 \code{bifactorQ} \tab oblique    \tab biquartimin; general factor in column 1 \cr
 \code{lpT}       \tab orthogonal \tab \eqn{L^p}{Lp} sparsity rotation \cr
 \code{lpQ}       \tab oblique    \tab \eqn{L^p}{Lp} sparsity rotation \cr
 }
 
 The \code{Varimax} implementation in the list uses the gradient projection algorithm 
 applied to \code{vgQ.varimax}. This implementation is different that the 
 \code{varimax} rotation defined in the \code{stats} package. Additionally, 
 \code{varimax} does Kaiser normalization by default whereas 
 \code{GPArotation::Varimax} does not.
 
 The argument \code{gam} in oblimin rotation sets obliqueliness. 
  0=Quartimin, .5=Biquartimin, 1=Covarimin. For an \eqn{m}-factor
  rotation, values exceeding \eqn{(2m-3)/(m-1)^2} leave the oblimin
  criterion unbounded below (Jennrich, 1979) and may result in collapsed factors; 
  \code{oblimin} warns when \code{gam} exceeds this bound.
      
 The argument \code{kappa} parameterizes the family for the Crawford-Ferguson 
 method. If \code{m} is the number of factors and \code{p} is the number of 
 indicators then \code{kappa} values having special names are \eqn{0=}{0=}Quartimax, 
 \eqn{1/p=}{1/p=}Varimax, \eqn{m/(2*p)=}{m/(2*p)=}Equamax, 
 \eqn{(m-1)/(p+m-2)=}{(m-1)/(p+m-2)=}Parsimax, \eqn{1=}{1=}Factor parsimony.
 
 Bifactor rotations, bifactorT and bifactorQ are called bifactor and
 biquartimin in Jennrich and Bentler (2011). For a
  comparison of exploratory bifactor analysis algorithms including
  those implemented here, see Garcia-Garzon, Abad and Garrido (2021).
      
 The argument \code{p} is needed for \eqn{L^p}{Lp} rotation. See 
 \link{Lp rotation} for details on the rotation method.
 
 \code{update} follows standard R convention — use it to modify arguments 
 (e.g. \code{randomStarts}, \code{normalize}) not to change the rotation 
 criterion. To re-rotate with a different criterion, use 
 \code{GPFRSorth} or \code{GPFRSoblq} with \code{attr(object, "A_unrotated")}.

 }  
  \examples{
  set.seed (2026)
  # For extended examples see the vignettes:
  # vignette("GPA1guide",    package = "GPArotation")
  # vignette("GPA2local",    package = "GPArotation")
  # vignette("GPA3bifactor", package = "GPArotation")

  # --- Accessing rotated loadings ---
  data("Harman", package = "GPArotation") # 8 physical variables
  qHarman <- quartimax(Harman8)
  loadings(qHarman)                              # via extractor (recommended)
  qHarman$loadings                               # via direct list access
  all.equal(loadings(qHarman), qHarman$loadings) # identical

  # --- Rotating factanal loadings ---
  data("WansbeekMeijer", package = "GPArotation") # Netherlands TV viewership
  fa.unrotated <- factanal(factors = 2, covmat = NetherlandsTV,
                           normalize = TRUE, rotation = "none")
  quartimax(fa.unrotated, normalize = TRUE)
  geominQ(fa.unrotated, normalize = TRUE, randomStarts = 100)

  # --- Passing rotation to factanal ---
  # CCAI:Climate-Friendly Purchasing Choices domain of the Climate Change Action Inventory
  data("CCAI", package = "GPArotation") 
  factanal(factors = 3, covmat = CCAI_R, n.obs = 461, rotation = "infomaxT")
  factanal(factors = 3, covmat = CCAI_R, n.obs = 461, rotation = "infomaxT",
           control = list(rotate = list(normalize = TRUE, eps = 1e-6)))
           
  # --- Target rotation ---
  # Orthogonal target rotation of two varimax rotated matrices 
  # towards each other. Data from Fischer and Fontaine (2010).
  # See vignette("GPA1guide", package = "GPArotation") for further analyses.
  trBritain <- matrix(c(.783, -.163, .811, .202, .724, .209, .850, .064,
                       -.031, .592, -.028, .723, .388, .434, .141, .808,
                       .215, .709), byrow = TRUE, ncol = 2)

  trGermany <- matrix(c(.778, -.066, .875, .081, .751, .079, .739, .092,
                       .195, .574, -.030, .807, -.135, .717, .125, .738,
                       .060, .691), byrow = TRUE, ncol = 2)
  trx <- targetT(trGermany, Target = trBritain)
  print(trx$loadings - trBritain, cutoff = 0, digits = 3)  # difference from target

  # Plot discrepancy from target --- steelblue = below target, firebrick = above
  plot(trx, type = "target", Target = trBritain)

  \donttest{
  # --- Promax via targetQ, vs. stats::promax ---
  # targetQ enforces the oblique normalization throughout the fit,
  # rather than correcting for it afterward as stats::promax does;
  # this reaches a lower value of the fitting criterion on the
  # identical target.
  data("Harman", package = "GPArotation")
  xv     <- unclass(loadings(Varimax(Harman8)))
  target <- xv * abs(xv)^(4 - 1)
  res.pq <- targetQ(Harman8, Target = target)
  res.pm <- promax(Harman8)
  sum((unclass(res.pq$loadings) - target)^2)          # targetQ
  sum((unclass(res.pm$loadings) - target)^2)           # stats::promax
  
  # --- Partially specified target rotation ---
  # See vignette("GPA1guide", package = "GPArotation") for full context.
  # Unrotated loadings matrix A and partially specified target SPA.
  # NA entries in SPA are unspecified --- rotation is free there.
  # Numeric entries are the target values the rotation aims towards.
  A <- matrix(c(.664, .688, .492, .837, .705, .82, .661, .457, .765, .322,
                .248, .304, -0.291, -0.314, -0.377, .397, .294, .428,
                -0.075, .192, .224, .037, .155, -.104, .077, -.488, .009), ncol = 3)
  SPA <- matrix(c(rep(NA, 6), .7, .0, .7, rep(0, 3), rep(NA, 7),
                  0, 0, NA, 0, rep(NA, 4)), ncol = 3)
  comparison <- cbind(round(A, 3), rep(NA, nrow(A)), SPA)
  colnames(comparison) <- c("A.F1", "A.F2", "A.F3", "|", "T.F1", "T.F2", "T.F3")
  cat("Unrotated loadings (A) and partially specified target (SPA):\n")
  print(comparison, na.print = "NA")

  res.t <- targetT(A, Target = SPA)
  print(res.t)

  # Discrepancy from target --- specified elements only
  plot(res.t, type = "target", Target = SPA)
  
  # --- Random starts and Update calls ---
  # CCAI Climate-Friendly Purchasing Choices domain, 14 items, 3 oblique factors.
  # High factor intercorrelations make oblimin the natural choice.
  # Note: factanal uses MLE extraction; results differ somewhat from
  # PCA-based extraction used in Bi and Barchard (2023).
  data("CCAI", package = "GPArotation")
  fa.unrotated <- factanal(factors = 3, covmat = CCAI_R, n.obs = 461, rotation = "none")
  # Single random start via Tmat
  res.o <- oblimin(fa.unrotated, Tmat = Random.Start(3))
  res.o <- oblimin(fa.unrotated, randomStarts = 1)  # equivalent using randomStarts = 1
  res.o <- oblimin(fa.unrotated, randomStarts = 100) # multiple random starts 
  # Update arguments without re-specifying the full call
  res.o2 <- update(res.o, randomStarts = 250)  # randomStarts = 250
  res.o3 <- update(res.o, gam = -0.5) # gam = -0.5, randomStarts = 100
  res.o4 <- update(res.o, normalize = TRUE) # normalize = TRUE, randomStarts = 100
   
  # To change rotation criterion, use A_unrotated directly
  A <- attr(res.o, "A_unrotated")
  res.qt <- GPFRSoblq(A, method = "quartimin")

  # Directly via factanal call 
  factanal(factors = 3, covmat = CCAI_R, n.obs = 461, rotation = "oblimin",
      control = list(rotate = list(normalize = TRUE, gam = -0.1, randomStarts = 10)))
  
  # --- Assessing local minima ---
  # For detailed investigation of local minima across all random starts
  # see vignette("GPA2local", package = "GPArotation").
  data(Thurstone, package = "GPArotation")
  infomaxQ(box26, normalize = TRUE, randomStarts = 150)
  geominQ(box26,  normalize = TRUE, randomStarts = 150)
  }
}
\seealso{
   \code{\link[stats]{factanal}}, 
   \code{\link{GPFRSorth}}, 
   \code{\link{GPFRSoblq}}, 
   \code{\link{vgQ}},
   \code{\link{Harman8}}, 
   \code{\link{NetherlandsTV}}, 
   \code{\link{CCAI}}, 
   \code{\link{box26}} 
}
\references{
  Bernaards, C.A. and Jennrich, R.I. (2005) Gradient Projection Algorithms
    and Software for Arbitrary Rotation Criteria in Factor Analysis.
    \emph{Educational and Psychological Measurement}, \bold{65}, 676--696.
    \doi{10.1177/0013164404272507}
  
  Bi, Y. and Barchard, K.A. (2023). Purchasing choices that reduce
  climate change: An exploratory factor analysis.
  \emph{Spectra Undergraduate Research Journal}, \bold{3}(2), 8--14.
  \doi{10.9741/2766-7227.1028}
    
  Fischer, R., & Fontaine, J. (2010). Methods for investigating structural 
    equivalence. In D. Matsumoto & F. van de Vijver (Eds.), 
    Cross-Cultural Research Methods in Psychology (pp. 179--215). 
    Cambridge University Press. \doi{10.1017/CBO9780511779381.010}

  Garcia-Garzon, E., Abad, F.J. and Garrido, L.E. (2021). On omega
    hierarchical estimation: A comparison of exploratory bi-factor
    analysis algorithms. \emph{Multivariate Behavioral Research},
    \bold{56}(1), 101--119.
	\doi{10.1080/00273171.2020.1736977}

  Jennrich, R.I. (1979). Admissible values of \eqn{\gamma} in direct
    oblimin rotation. \emph{Psychometrika}, \bold{44}, 173--177.
    \doi{10.1007/BF02293969}

  Jennrich, R.I. and Bentler, P.M. (2011). Exploratory bi-factor analysis.
    \emph{Psychometrika}, \bold{76}(4), 537--549.
    \doi{10.1007/s11336-011-9218-4}
    

For references to individual rotation criteria see
  \code{vignette("GPA1guide", package = "GPArotation")}.  } 
\author{Coen A. Bernaards and Robert I. Jennrich
        with some R modifications by Paul Gilbert.}
\concept{rotation}
\keyword{multivariate}


