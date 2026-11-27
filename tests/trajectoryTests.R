# Tests for the trajectory reconstruction used by the plot functions
# (GPArotation 2027.1-1). The trajectory is recomputed by calling GPForth
# or GPFoblq, so it must reproduce the original run exactly:
#  1. one rotation matrix per row of Table, starting at Tinit
#  2. the criterion at each reconstructed iterate equals Table[, "f"]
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
  f <- sapply(tr, function(Ti) {
    L <- if (r$orthogonal) A %*% Ti else A %*% t(solve(Ti))
    do.call(get(paste0("vgQ.", r$methodName), envir = ns),
            c(list(L), r$methodArgs))$f
  })
  check(max(abs(f - r$Table[, "f"])) < 1e-12,
        paste(label, "- f matches Table"))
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

if (!all.ok) stop("some trajectoryTests failed.")
cat("All trajectoryTests passed.\n")
