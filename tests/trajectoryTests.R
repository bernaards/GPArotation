# Tests for the trajectory reconstruction used by the plot functions
# (GPArotation 2027.1-1). The trajectory is recomputed by calling GPForth
# or GPFoblq, so it must reproduce the original run exactly:
#  1. one rotation matrix per row of Table, starting at Tinit
#  2. the criterion and the norm of the projected gradient at each
#     reconstructed iterate equal Table[, "f"] and Table[, "log10(s)"]
#  3. for a converged run, the last iterate equals Th

library("GPArotation")

data("Harman", package = "GPArotation")
data("CCAI",   package = "GPArotation")

all.ok <- TRUE
check <- function(ok, label) {
  if (!isTRUE(ok)) {
    cat("FAILED:", label, "\n")
    all.ok <<- FALSE
  }
}

fa.ccai <- factanal(covmat = CCAI_R, factors = 3, n.obs = 461,
                    rotation = "none")
ns <- asNamespace("GPArotation")

check_traj <- function(r, label) {
  tr <- GPArotation:::.reconstruct_trajectory(r)
  A  <- attr(r, "A_unrotated")
  check(length(tr) == nrow(r$Table), paste(label, "- one iterate per Table row"))
  check(identical(tr[[1]], r$Tinit), paste(label, "- starts at Tinit"))
  fs <- t(sapply(tr, function(Ti) {
    L <- if (r$orthogonal) A %*% Ti else A %*% t(solve(Ti))
    q <- do.call(get(paste0("vgQ.", r$methodName), envir = ns),
                 c(list(L), r$methodArgs))
    if (r$orthogonal) {
      G  <- crossprod(A, q$Gq)
      M  <- crossprod(Ti, G)
      Gp <- G - Ti %*% ((M + t(M)) / 2)
    } else {
      G  <- -t(t(L) %*% q$Gq %*% solve(Ti))
      Gp <- G - Ti %*% diag(colSums(Ti * G))
    }
    c(f = q$f, log10s = log10(sqrt(sum(Gp^2))))
  }))
  check(max(abs(fs[, "f"] - r$Table[, "f"])) < 1e-12,
        paste(label, "- f matches Table"))
  check(max(abs(fs[, "log10s"] - r$Table[, "log10(s)"])) < 1e-8,
        paste(label, "- log10(s) matches Table"))
  if (r$convergence)
    check(max(abs(tr[[length(tr)]] - r$Th)) < 1e-12,
          paste(label, "- ends at Th"))
}

for (alg in c("legacy", "bb", "cayley"))
  check_traj(quartimax(Harman8, algorithm = alg),
             paste("quartimax Harman8", alg))
for (alg in c("legacy", "bb"))
  check_traj(oblimin(fa.ccai, algorithm = alg),
             paste("oblimin CCAI", alg))
check_traj(Varimax(fa.ccai, normalize = TRUE), "Varimax CCAI normalized")

# Factor axes plot (plot type "axes"): runs without warnings, and the
# structure coefficients and the factor correlation agree with the
# rotated solution, with the factors ordered and signed as printed
pdf(NULL)
check_axes <- function(r, label, ...) {
  out <- withCallingHandlers(
    GPArotation:::plot_axes(r, ...),
    warning = function(w) {
      cat("warning in", label, ":", conditionMessage(w), "\n")
      all.ok <<- FALSE
      invokeRestart("muffleWarning")
    })
  f <- list(...)$factors
  if (is.null(f)) f <- c(1, 2)
  rs <- GPArotation:::.sortGPALoadings(r)
  L <- unclass(rs$loadings)
  S <- if (r$orthogonal) L else L %*% rs$Phi
  check(max(abs(out$structure - S[, f])) < 1e-8,
        paste(label, "- structure coefficients"))
  phi <- if (r$orthogonal) 0 else rs$Phi[f[1], f[2]]
  check(abs(out$phi - phi) < 1e-8, paste(label, "- factor correlation"))
}
check_axes(quartimax(Harman8, algorithm = "bb"), "axes quartimax Harman8",
           every = 1)
check_axes(oblimin(fa.ccai, algorithm = "bb"), "axes oblimin CCAI",
           structure = 9)
check_axes(oblimin(fa.ccai, algorithm = "legacy"), "axes oblimin CCAI 1-3",
           factors = c(1, 3), every = 0)
check_axes(Varimax(fa.ccai, normalize = TRUE), "axes Varimax CCAI normalized")
check(inherits(try(GPArotation:::plot_axes(oblimin(fa.ccai), factors = c(1, 1)),
                   silent = TRUE), "try-error"), "axes - bad factors gives error")
invisible(dev.off())

if (!all.ok) stop("some trajectoryTests failed.")
cat("All trajectoryTests passed.\n")
