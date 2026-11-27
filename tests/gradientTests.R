# Gradient tests for all rotation criteria (vgQ.* functions).
#
# Each vgQ function returns a criterion value f and its gradient Gq with
# respect to the loadings L. Here Gq is compared with a central
# finite-difference approximation,
#
#     dF/dL[i,j]  ~  (f(L + h E_ij) - f(L - h E_ij)) / (2 h),   h = 1e-6,
#
# using the relative error  max|Gq - numeric| / max(1, max|numeric|).
# A correct gradient typically agrees to about 1e-8; an incorrect one is
# usually off by order 1. The tolerance is 1e-5.
#
# Weighted criteria (pst, lp.wls) are tested with 0/1 and with non-binary
# weights. Random loadings are drawn from +/- (0.1, 0.9) so that no loading
# is near zero (entropy uses log(L^2)) and ties are unlikely (simplimax
# and bifactor are not differentiable where loadings tie).

library("GPArotation")
data("Thurstone", package = "GPArotation")

set.seed(20271)
tol <- 1e-5
h   <- 1e-6
all.ok <- TRUE

numgrad <- function(fun, L, args) {
  G <- L * 0
  for (i in seq_along(L)) {
    Lp <- L; Lp[i] <- Lp[i] + h
    Lm <- L; Lm[i] <- Lm[i] - h
    G[i] <- (do.call(fun, c(list(Lp), args))$f -
             do.call(fun, c(list(Lm), args))$f) / (2 * h)
  }
  G
}

check_grad <- function(name, L, args = list(), label = "") {
  fun <- get(paste0("vgQ.", name), envir = asNamespace("GPArotation"))
  v   <- do.call(fun, c(list(L), args))
  num <- numgrad(fun, L, args)
  err <- max(abs(v$Gq - num)) / max(1, max(abs(num)))
  if (!is.finite(err) || err > tol) {
    cat(sprintf("FAILED: vgQ.%s %s [%dx%d]  relative error = %.3g\n",
                name, label, nrow(L), ncol(L), err))
    all.ok <<- FALSE
  }
  invisible(err)
}

rand_L <- function(p, m)
  matrix(runif(p * m, 0.1, 0.9) * sample(c(-1, 1), p * m, replace = TRUE), p, m)

mats <- list(rand_L(8, 2), rand_L(12, 3), unclass(box26))

for (L in mats) {
  p <- nrow(L); m <- ncol(L)
  W01 <- matrix(sample(0:1, p * m, replace = TRUE), p, m)
  Wnb <- matrix(runif(p * m, 0.2, 1), p, m)
  Tg  <- matrix(round(runif(p * m)), p, m)

  # criteria without extra arguments
  for (nm in c("quartimin", "entropy", "infomax", "mccammon", "bifactor",
               "tandemI", "tandemII", "oblimax", "bentler", "quartimax",
               "varimax", "binormamin", "varimin", "simplimax"))
    check_grad(nm, L)

  # criteria with extra arguments
  for (g in c(0, 0.5, 1))
    check_grad("oblimin", L, list(gam = g), paste0("gam=", g))
  for (k in c(0, 0.3))
    check_grad("cf", L, list(kappa = k), paste0("kappa=", k))
  check_grad("geomin",   L, list(delta = 0.01), "delta=0.01")
  check_grad("bigeomin", L, list(delta = 0.01), "delta=0.01")
  check_grad("target",   L, list(Target = Tg))
  check_grad("pst",      L, list(W = W01, Target = Tg), "binary W")
  check_grad("pst",      L, list(W = Wnb, Target = Tg), "non-binary W")
  check_grad("lp.wls",   L, list(W = W01), "binary W")
  check_grad("lp.wls",   L, list(W = Wnb), "non-binary W")
}

if (!all.ok) stop("some gradient tests FAILED")
cat("All gradient tests passed.\n")
