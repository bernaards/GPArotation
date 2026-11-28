\encoding{UTF-8}
\name{plot.GPArotation}
\alias{plot.GPArotation}
\title{Plot Method for GPArotation Objects}
\description{
  Produces visual summaries of a rotated factor solution. Ten plot
  types are available, covering loading patterns, factor geometry,
  convergence diagnostics, target rotation fit, and residual analysis.
}
\usage{
\method{plot}{GPArotation}(x,
     type = c("salient", "pairs", "profile", "vector",
              "target", "heatmap", "trajectory", "axes", "diagnostics",
              "residuals"),
     hide_hyperplane = FALSE, salient = 0.40, cutoff = 0.1,
     R = NULL, factors = c(1, 2), items = NULL, main = NULL,
     every = NULL, structure = NULL, \dots)
}
\arguments{
  \item{x}{an object of class \code{"GPArotation"}.}
  \item{type}{character string indicating the plot type. One of:
    \describe{
      \item{\code{"salient"}}{APA-style table showing the pattern matrix
        with shading by loading magnitude. For oblique rotations also
        shows the structure matrix and factor correlation matrix.}
      \item{\code{"pairs"}}{scatter matrix of factor loadings with
        histograms on the diagonal and factor correlations in the
        upper triangle.}
      \item{\code{"profile"}}{bar chart of loadings per factor,
        with salient loadings highlighted and hyperplane counts shown.}
      \item{\code{"vector"}}{vector plot of loadings in factor space
        for all pairs of factors, with factor correlations as panel
        titles.}
      \item{\code{"target"}}{two-panel plot for target rotation.
        Left panel shows item trajectories from pre-rotation to
        post-rotation positions with target points marked. Right
        panel shows a heatmap of the discrepancy (rotated minus
        target). Requires \code{Target} to be supplied via \code{...},
        with the same number of rows and columns as \code{x$loadings}.
        For partially specified targets, the left panel shows a
        message when too few rows are fully specified.}
      \item{\code{"heatmap"}}{continuous color heatmap of the
        pattern matrix using a blue-white-red diverging palette.
        For oblique rotations also shows the structure matrix and
        factor correlation matrix.}
      \item{\code{"trajectory"}}{factor migration path plot showing
        how items move through factor space during optimization.
        Crosses mark starting positions; filled circles mark
        final positions. Requires \code{Tinit} and
        \code{A_unrotated} to be stored in the object (automatic
        when using \code{GPForth} or \code{GPFoblq}).}
      \item{\code{"axes"}}{factor axes plot: the items are fixed
        points and the factor axes move during optimization. Dashed
        arrows mark the starting axes, bold arrows the final axes.
        The legend gives the correlation between the two factors and
        the angle between their axes. See Details.}
      \item{\code{"diagnostics"}}{three-panel convergence profile:
        criterion gap \eqn{\log_{10}(f - f_{\min})}, simple structure
        emergence (orthogonal) or factor redundancy trace (oblique),
        and gradient norm \eqn{\log_{10}(s)}.}
      \item{\code{"residuals"}}{two-panel residual analysis: heatmap
        of the residual correlation matrix \eqn{R - \hat{R}} and a
        sorted absolute residuals bar chart, color-coded by severity.
        Requires the observed correlation matrix, taken from
        \code{x$correlation} if available or supplied via \code{R}.}
    }
  }
  \item{hide_hyperplane}{logical. If \code{TRUE}, suppresses display
    of loadings below \code{cutoff} in the \code{"salient"} and
    \code{"profile"} plots. Default \code{FALSE}.}
  \item{salient}{numeric. Loadings with absolute value at or above
    this threshold are highlighted as salient. Default 0.40.}
  \item{cutoff}{numeric. Loadings with absolute value strictly below
    this threshold are considered hyperplane loadings. Used in
    \code{"salient"}, \code{"profile"}, and \code{"residuals"} plots.
    Default 0.1.}
  \item{R}{observed correlation matrix, used only for
    \code{type = "residuals"}. If \code{NULL} (default), taken from
    \code{x$correlation}, which is stored automatically when rotating
    a \code{factanal} object.}
  \item{factors}{integer vector of length 2 giving the pair of
    factors to display. Used by \code{type = "trajectory"} and
    \code{type = "axes"}. Default
    \code{c(1, 2)}.}
  \item{items}{integer vector selecting which items (rows) to plot
    in \code{type = "trajectory"} and \code{type = "axes"}. If \code{NULL}
    (default), all items are plotted.}
  \item{main}{character string overriding the default plot title,
    where applicable (\code{"trajectory"}, \code{"axes"}, \code{"diagnostics"},
    \code{"residuals"}, \code{"target"}). Pass \code{main = ""} to
    suppress the title entirely. Default \code{NULL} uses the
    built-in title.}
  \item{every}{used by \code{type = "axes"}: the factor axes are drawn
    at the start and at every \code{every}-th iteration. \code{0} draws
    only the starting and final axes. Default \code{NULL} draws about
    eight intermediate steps. The legend states which iterations are
    drawn. To compare plots, use the same \code{every} for each.}
  \item{structure}{used by \code{type = "axes"}: integer vector of
    items for which the structure coefficients are shown, as dotted
    perpendiculars from the item to the final factor axes. Default
    \code{NULL} shows none.}
  \item{\dots}{additional arguments passed to base plotting functions.
    For \code{type = "target"}, \code{Target} must be supplied here,
    matching the dimensions of \code{x$loadings}. \code{f1}/\code{f2}
    may be used to select which factor pair to display
    (default 1 and 2).}
}
\details{
  All plot types use base R graphics. The \code{"salient"} and
  \code{"heatmap"} types reset the plotting layout after drawing.

  For \code{type = "residuals"}, the residual matrix
  \eqn{e_{ij} = r_{ij} - \hat{r}_{ij}}, where
  \eqn{\hat{R} = L \Phi L'}, is rotation-invariant: identical
  residuals are produced regardless of which rotation method was
  applied to the same unrotated solution. The residual plot therefore
  diagnoses the extraction (number of factors), not the rotation. See
  \code{GPArotation:::audit_residuals} for a text-based summary with
  flagged item pairs.

  For \code{type = "trajectory"}, migration paths are reconstructed
  by re-running the optimization using the stored \code{Tinit},
  \code{methodName}, \code{algorithm}, and \code{fwindow}.

  The \code{"trajectory"} and \code{"axes"} types show the same
  rotation from two sides. The trajectory plot keeps the factor axes
  fixed and moves the items: each iteration is drawn in the
  coordinates of its own factors. The axes plot keeps the items fixed
  in the space of the unrotated loadings \eqn{A}{A} and moves the
  factor axes, which are the columns of the rotation matrix
  \eqn{T}{T} at each iteration (see \code{\link{GPForth}} and
  \code{\link{GPFoblq}}). For an orthogonal rotation the axes turn as
  a rigid pair; for an oblique rotation they also close, and the
  angle between the final axes is \eqn{\arccos(\phi_{12})}{acos(phi_12)},
  where \eqn{\phi_{12}}{phi_12} is the correlation between the two
  factors. The structure coefficient of an item on a factor is the
  perpendicular projection of the item onto that factor axis. With two
  factors the axes plot is exact. With more factors, items and axes
  are projected onto the plane of the two final axes selected by
  \code{factors}. The final axes and the structure coefficients are
  then still exact, but intermediate axes that lie outside this plane
  are drawn shorter than unit length, and items are drawn at their
  projections. With Kaiser normalization (\code{normalize = TRUE}) the
  items are drawn at their unrotated loadings, not the normalized ones;
  the rotation, and so the axes, are the same.
}
\value{
  Invisibly returns the original \code{x} object.
}
\seealso{
  \code{\link{summary.GPArotation}},
  \code{\link{print.GPArotation}}
}
\examples{
  data("CCAI", package = "GPArotation")
  fa.un  <- factanal(factors = 3, covmat = CCAI_R, n.obs = 461,
                     rotation = "none")
  res.ob <- oblimin(fa.un, randomStarts = 100)

  ## Loading pattern plots
  plot(res.ob, type = "salient")
  plot(res.ob, type = "heatmap")
  plot(res.ob, type = "pairs")
  plot(res.ob, type = "profile")
  plot(res.ob, type = "vector")

  ## Convergence diagnostics
  plot(res.ob, type = "diagnostics")

  ## Factor migration trajectory
  plot(res.ob, type = "trajectory")
  plot(res.ob, type = "trajectory", items = 1:5, main = "First 5 Items")

  ## Factor axes: items fixed, axes move
  plot(res.ob, type = "axes")
  plot(res.ob, type = "axes", every = 0, structure = 9)

  ## Residual analysis (correlation stored automatically from factanal input)
  plot(res.ob, type = "residuals")

  ## Target rotation plot --- CCAI has 14 items and 3 factors
  Target <- CCAI_pattern
  Target[abs(Target) < 0.3] <- 0
  Target[abs(Target) >= 0.3] <- NA
  trx <- targetQ(fa.un, Target = Target, randomStarts = 100)
  plot(trx, type = "target", Target = Target)

  ## GriffithMulaik: 6-factor oblique solution
  data("GriffithMulaik", package = "GPArotation")
  fa.gm  <- factanal(factors = 6, covmat = GriffithMulaik,
                     n.obs = 523, rotation = "none")
  res.gm <- oblimin(fa.gm, randomStarts = 100)
  plot(res.gm, type = "residuals")
}
\keyword{multivariate}
\keyword{hplot}