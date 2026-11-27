# Tests for singular Tmat rejection and factor collapse detection in GPFoblq.
# Addresses a bug where safe_inverse() substituted a pseudo-inverse for
# singular trial steps, breaking the rotation identity A = L t(T) and
# allowing collapsed solutions to report convergence = TRUE with no warning.
#
# Bug identified via comparison with lavaan's lav_mat_rotate, which rejects
# singular trial steps and detects factor collapse explicitly.

require("GPArotation")

all.ok <- TRUE

# --- Test data: a real case where oblique GPA runs into singular T ---
# 12-variable, 4-factor problem (over-extracted).
A <- structure(c(
    0.530584,  0.655888,  0.480959,  0.451999,  0.559636,  0.580279,
    0.460996,  0.573095,  0.995810,  0.534748,  0.732725,  0.487605,
    0.547267,  0.378100,  0.252191,  0.500040,  0.197410,  0.488058,
    0.555027,  0.718011, -0.057798,  0.473996,  0.463778,  0.418104,
    0.243128,  0.243079, -0.068711,  0.103745,  0.143493,  0.436358,
   -0.041112, -0.252644, -0.004739,  0.152185,  0.086443, -0.062111,
   -0.072844,  0.271878,  0.068615, -0.200732,  0.242670,  0.020261,
   -0.202710,  0.057495, -0.000724,  0.034422, -0.202352,  0.047419),
   dim = c(12L, 4L))

gam <- 0.8  # oblimin unbounded below with gam > 0


# --- Test 1: singular initial Tmat throws informative error ---

Tsing <- diag(4); Tsing[, 2] <- Tsing[, 1]  # rcond(Tsing) = 0

err_caught <- tryCatch({
  GPFoblq(A, Tmat = Tsing, method = "oblimin",
          methodArgs = list(gam = gam), maxit = 100)
  FALSE
}, error = function(e) {
  grepl("singular", conditionMessage(e), ignore.case = TRUE)
})

if (!err_caught) {
  cat("Test 1 FAILED: singular initial Tmat should throw an informative error\n")
  all.ok <- FALSE
}


# --- Test 2: identity start collapses during iteration, is detected ---

g1_warn <- character(0)
g1 <- withCallingHandlers(
  GPFoblq(A, Tmat = diag(4), method = "oblimin",
          methodArgs = list(gam = gam), maxit = 10000),
  warning = function(w) {
    g1_warn <<- c(g1_warn, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)

if (g1$convergence) {
  cat("Test 2 FAILED: collapsed solution should have convergence = FALSE\n")
  all.ok <- FALSE
}

# The run must stop with a warning: either factor collapse is detected, or
# the line search fails as the factors approach collapse (which one comes
# first depends on max_halvings and on platform floating point).
if (!any(grepl("collapsed|line search", g1_warn, ignore.case = TRUE))) {
  cat("Test 2 FAILED: expected a collapse or line search warning\n")
  cat("got:", paste(g1_warn, collapse = " | "), "\n")
  all.ok <- FALSE
}

max_phi <- max(abs(g1$Phi[lower.tri(g1$Phi)]))
if (max_phi < 0.99) {
  cat("Test 2 FAILED: expected factors near collapse (|phi_ij| > 0.99), got",
      round(max_phi, 4), "\n")
  all.ok <- FALSE
}


# --- Test 3: rotation identity A = L t(T) holds for the returned solution ---
# (even though the solution is collapsed, whatever T is returned must
#  still satisfy the identity --- no pseudo-inverse substitution)

L_check <- unclass(g1$loadings) %*% t(g1$Th)
identity_gap <- max(abs(A - L_check))

if (identity_gap > 1e-6) {
  cat("Test 3 FAILED: rotation identity A = L t(T) violated, gap =",
      identity_gap, "\n")
  all.ok <- FALSE
}


# --- Test 4: bounded criterion (quartimin) is unaffected ---

gen_start <- function(m) qr.Q(qr(matrix(rnorm(m * m), m, m)))
set.seed(1)
g2 <- GPFoblq(A, Tmat = gen_start(4), method = "quartimin", maxit = 10000)

if (!g2$convergence) {
  cat("Test 4 FAILED: quartimin should converge cleanly\n")
  all.ok <- FALSE
}

f_diff <- abs(min(g2$Table[, 2]) - 0.10825540)
if (f_diff > 1e-4) {
  cat("Test 4 FAILED: quartimin f does not match expected value\n")
  cat("got:", min(g2$Table[, 2]), "expected: 0.10825540\n")
  all.ok <- FALSE
}


# --- Test 5: random starts on an unbounded, over-extracted criterion. ---
# gam = 0.8 with m = 4 factors exceeds the Jennrich (1979) admissible
# bound (2m-3)/(m-1)^2 = 0.5556, so oblimin should warn about that on
# its own, in addition to whatever .GPA_RS_engine reports about the
# individual starts. .GPA_RS_engine prefers a converged start; if none
# converge it falls back to the best non-collapsed (but unconverged)
# start and warns; only if every single start collapses does it stop
# with an error. 10 random starts are enough to demonstrate the
# behaviour.

warn_msgs <- character(0)
err_msg   <- NULL

res <- tryCatch(
  withCallingHandlers(
    oblimin(A, gam = gam, randomStarts = 10),
    warning = function(w) {
      warn_msgs <<- c(warn_msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  ),
  error = function(e) {
    err_msg <<- conditionMessage(e)
    NULL
  }
)

# The gam admissibility warning should fire regardless of outcome ---
# gam = 0.8 exceeds the bound for m = 4 whether or not the rotation
# itself converges.
if (!any(grepl("exceeds the admissible bound", warn_msgs, ignore.case = TRUE))) {
  cat("Test 5 FAILED: gam admissibility warning did not fire\n")
  cat("got:", paste(warn_msgs, collapse = " | "), "\n")
  all.ok <- FALSE
}

if (is.null(res)) {
  # Every one of the 10 starts collapsed --- engine correctly stopped.
  if (!grepl("collapsed", err_msg, ignore.case = TRUE)) {
    cat("Test 5 FAILED: error message does not describe factor collapse\n")
    cat("got:", err_msg, "\n")
    all.ok <- FALSE
  }
} else {
  # At least one start was usable --- engine returned a result and
  # should have warned about any discarded starts, since this
  # criterion/matrix combination is known to be unstable.
  if (!any(grepl("collapsed or failed to converge and were discarded",
                 warn_msgs, ignore.case = TRUE))) {
    cat("Test 5 FAILED: discard-summary warning did not fire\n")
    cat("got:", paste(warn_msgs, collapse = " | "), "\n")
    all.ok <- FALSE
  }
  # A returned result on this pathological matrix should never claim
  # clean convergence --- it is at best the least-bad available start.
  if (isTRUE(res$convergence)) {
    cat("Test 5 FAILED: result should not report convergence = TRUE",
        "for this unstable criterion/matrix combination\n")
    all.ok <- FALSE
  }
}


# --- Test 6: random starts with quartimin produce no collapse warnings ---

warn_msgs2 <- character(0)
res2 <- withCallingHandlers(
  quartimin(A, randomStarts = 10),
  warning = function(w) {
    warn_msgs2 <<- c(warn_msgs2, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)

if (length(warn_msgs2) > 0) {
  cat("Test 6 FAILED: quartimin random starts should produce no warnings\n")
  cat("got:", length(warn_msgs2), "warnings\n")
  all.ok <- FALSE
}

if (!res2$convergence) {
  cat("Test 6 FAILED: quartimin random starts should converge\n")
  all.ok <- FALSE
}


cat("Singular Tmat / collapse detection tests completed.\n")
if (!all.ok) stop("some tests FAILED")
