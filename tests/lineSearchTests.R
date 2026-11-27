# Tests for the line search, argument handling and returned elements of
# GPForth and GPFoblq (GPArotation 2027.1-1).
#
#  1. Returned loadings are consistent with the returned rotation matrix
#  2. algorithm = "legacy" with the default fwindow is monotone (fwindow = 1)
#  3. Default fwindow is 10 for "bb" and "cayley"
#  4. algorithm is case-insensitive; unknown algorithms give an error
#  5. A line search that finds no acceptable step stops, with
#     convergence = FALSE and a consistent result
#  6. nEval is returned and is at least the number of iterations + 1
#  7. control$max_halvings: a small limit makes real criteria fail the
#     line search (warning, convergence = FALSE, last accepted iterate
#     returned); the default limit converges on the same problems
#  8. Invalid control arguments give an error

library("GPArotation")

data("Harman", package = "GPArotation")
data("Thurstone", package = "GPArotation")

fuzz <- 1e-8
all.ok <- TRUE
check <- function(ok, label) {
  if (!isTRUE(ok)) {
    cat("FAILED:", label, "\n")
    all.ok <<- FALSE
  }
}

# --- 1. Loadings consistent with rotation matrix ---------------------------
for (alg in c("legacy", "bb", "cayley")) {
  r <- GPForth(box26, method = "quartimax", algorithm = alg)
  check(max(abs(unclass(r$loadings) - box26 %*% r$Th)) < fuzz,
        paste("GPForth L = A T,", alg))
  check(max(abs(crossprod(r$Th) - diag(ncol(box26)))) < 1e-10,
        paste("GPForth T orthogonal,", alg))
}
for (alg in c("legacy", "bb")) {
  r <- GPFoblq(box26, method = "quartimin", algorithm = alg)
  check(max(abs(unclass(r$loadings) - box26 %*% t(solve(r$Th)))) < fuzz,
        paste("GPFoblq L = A t(T)^-1,", alg))
  check(max(abs(colSums(r$Th^2) - 1)) < 1e-10,
        paste("GPFoblq columns of T unit length,", alg))
}

# --- 2. Legacy default is monotone -----------------------------------------
r <- GPForth(Harman8, method = "quartimax", algorithm = "legacy")
check(r$fwindow == 1, "GPForth legacy default fwindow = 1")
check(all(diff(r$Table[, "f"]) <= 0), "GPForth legacy f non-increasing")

r <- GPFoblq(box26, method = "quartimin", algorithm = "legacy")
check(r$fwindow == 1, "GPFoblq legacy default fwindow = 1")
check(all(diff(r$Table[, "f"]) <= 0), "GPFoblq legacy f non-increasing")

r <- quartimin(box26, algorithm = "legacy")
check(r$fwindow == 1, "wrapper legacy default fwindow = 1")

r <- quartimin(box26, algorithm = "legacy", fwindow = 5)
check(r$fwindow == 5, "wrapper explicit fwindow kept")

# --- 3. Default fwindow for bb and cayley ----------------------------------
check(GPForth(Harman8, algorithm = "bb")$fwindow == 10,
      "GPForth bb default fwindow = 10")
check(GPForth(Harman8, algorithm = "cayley")$fwindow == 10,
      "GPForth cayley default fwindow = 10")
check(GPFoblq(Harman8)$fwindow == 10, "GPFoblq default fwindow = 10")
check(Varimax(Harman8)$fwindow == 10, "wrapper default fwindow = 10")

# --- 4. Algorithm names -----------------------------------------------------
r <- GPForth(Harman8, method = "quartimax", algorithm = "Cayley")
check(r$algorithm == "cayley", "GPForth algorithm case-insensitive")
r <- quartimin(box26, algorithm = "BB")
check(r$algorithm == "bb", "wrapper algorithm case-insensitive")

check(inherits(try(GPForth(Harman8, algorithm = "newton"), silent = TRUE),
               "try-error"), "GPForth unknown algorithm is an error")
check(inherits(try(GPFoblq(Harman8, algorithm = "newton"), silent = TRUE),
               "try-error"), "GPFoblq unknown algorithm is an error")
check(inherits(try(GPFoblq(Harman8, algorithm = "Cayley"), silent = TRUE),
               "try-error"), "GPFoblq Cayley is an error")

# --- 5. Line search failure -------------------------------------------------
# A criterion whose "gradient" has the wrong sign: every trial step moves
# uphill, so no step can satisfy the line search condition.
vgQ.uphill <- function(L) {
  v <- GPArotation:::vgQ.quartimax(L)
  list(Gq = -v$Gq, f = v$f, Method = "uphill (test only)")
}

w <- NULL
r <- withCallingHandlers(
  GPForth(box26, method = "uphill", algorithm = "legacy"),
  warning = function(cond) {
    w <<- conditionMessage(cond)
    invokeRestart("muffleWarning")
  })
check(!r$convergence, "GPForth line search failure: convergence = FALSE")
check(nrow(r$Table) == 1, "GPForth line search failure: stopped at iteration 0")
check(grepl("line search", w), "GPForth line search failure: warning given")
check(max(abs(unclass(r$loadings) - box26 %*% r$Th)) < fuzz,
      "GPForth line search failure: L = A T")
check(abs(r$Table[1, "f"] - GPArotation:::vgQ.quartimax(box26)$f) < fuzz,
      "GPForth line search failure: f is that of the start")

w <- NULL
vgQ.uphillQ <- function(L) {
  v <- GPArotation:::vgQ.quartimin(L)
  list(Gq = -v$Gq, f = v$f, Method = "uphill (test only)")
}
r <- withCallingHandlers(
  GPFoblq(box26, method = "uphillQ", algorithm = "bb"),
  warning = function(cond) {
    w <<- conditionMessage(cond)
    invokeRestart("muffleWarning")
  })
check(!r$convergence, "GPFoblq line search failure: convergence = FALSE")
check(grepl("line search", w), "GPFoblq line search failure: warning given")
check(max(abs(unclass(r$loadings) - box26 %*% t(solve(r$Th)))) < fuzz,
      "GPFoblq line search failure: L = A t(T)^-1")

# --- 6. nEval ---------------------------------------------------------------
for (alg in c("legacy", "bb", "cayley")) {
  r <- GPForth(box26, method = "varimax", algorithm = alg)
  check(is.integer(r$nEval) && r$nEval >= nrow(r$Table),
        paste("GPForth nEval,", alg))
}
r <- GPFoblq(box26, method = "quartimin")
check(is.integer(r$nEval) && r$nEval >= nrow(r$Table), "GPFoblq nEval")

# --- 7. control$max_halvings on real criteria ------------------------------
# With too few halvings allowed, the line search fails on ordinary
# criteria. The rotation stops with a warning (not an error), returns
# convergence = FALSE and lineSearchFailed = TRUE, and the result is the
# last accepted iterate. With the default limit the same problems converge.
run_w <- function(expr) {
  w <- character(0)
  r <- withCallingHandlers(expr, warning = function(cond) {
    w <<- c(w, conditionMessage(cond))
    invokeRestart("muffleWarning")
  })
  list(r = r, w = w)
}

# Orthogonal: varimax on Harman8, legacy. With max_halvings = 1 one step
# is accepted and the second line search fails.
x <- run_w(GPForth(Harman8, method = "varimax", algorithm = "legacy",
                   control = list(max_halvings = 1)))
r <- x$r
check(!r$convergence, "GPForth max_halvings = 1: convergence = FALSE")
check(isTRUE(r$lineSearchFailed), "GPForth max_halvings = 1: lineSearchFailed")
check(any(grepl("line search", x$w)), "GPForth max_halvings = 1: warning given")
check(nrow(r$Table) >= 2, "GPForth max_halvings = 1: at least one step accepted")
check(abs(r$Table[nrow(r$Table), "f"] -
          GPArotation:::vgQ.varimax(unclass(r$loadings))$f) < fuzz,
      "GPForth max_halvings = 1: f is that of the returned loadings")
check(max(abs(unclass(r$loadings) - Harman8 %*% r$Th)) < fuzz,
      "GPForth max_halvings = 1: L = A T")
check(r$Table[nrow(r$Table), "f"] < r$Table[1, "f"],
      "GPForth max_halvings = 1: f below the start")

x <- run_w(GPForth(Harman8, method = "varimax", algorithm = "legacy"))
check(x$r$convergence && !x$r$lineSearchFailed && length(x$w) == 0,
      "GPForth default max_halvings converges")

# Oblique: quartimin on box26, legacy. Fails at the first line search
# with max_halvings = 3.
x <- run_w(GPFoblq(box26, method = "quartimin", algorithm = "legacy",
                   control = list(max_halvings = 3)))
r <- x$r
check(!r$convergence, "GPFoblq max_halvings = 3: convergence = FALSE")
check(isTRUE(r$lineSearchFailed), "GPFoblq max_halvings = 3: lineSearchFailed")
check(any(grepl("line search", x$w)), "GPFoblq max_halvings = 3: warning given")
check(max(abs(unclass(r$loadings) - box26 %*% t(solve(r$Th)))) < fuzz,
      "GPFoblq max_halvings = 3: L = A t(T)^-1")

x <- run_w(GPFoblq(box26, method = "quartimin", algorithm = "legacy"))
check(x$r$convergence && !x$r$lineSearchFailed && length(x$w) == 0,
      "GPFoblq default max_halvings converges")

# control reaches GPForth/GPFoblq through the rotation functions
x <- run_w(geominQ(box26, control = list(max_halvings = 0)))
check(!x$r$convergence && any(grepl("line search", x$w)),
      "geominQ passes control on")
x <- run_w(Varimax(Harman8, algorithm = "legacy",
                   control = list(max_halvings = 1)))
check(!x$r$convergence && any(grepl("line search", x$w)),
      "Varimax passes control on")

# --- 8. Invalid control arguments -------------------------------------------
bad <- list(list(max_halvings = -1), list(max_halvings = 2.5),
            list(max_halvings = NA), list(alpha0 = 0), list(alpha0 = Inf),
            list(alpha0 = c(1, 2)), list(maxhalvings = 20), list(20))
for (b in bad) {
  check(inherits(try(GPForth(Harman8, control = b), silent = TRUE), "try-error"),
        paste("GPForth control error:", deparse(b)))
  check(inherits(try(GPFoblq(Harman8, control = b), silent = TRUE), "try-error"),
        paste("GPFoblq control error:", deparse(b)))
}

if (!all.ok) stop("some lineSearchTests failed.")
cat("All lineSearchTests passed.\n")
