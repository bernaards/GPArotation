# Main wrapper functions for GPForth and GPFoblq with random start functionality.
# Overhauled as part of 2026.4-1

.GPA_RS_engine <- function(A, Tmat, normalize = FALSE, eps = 1e-5, maxit = 2000,
                            method = NULL, methodArgs = NULL, randomStarts = 0,
                            orthogonal = TRUE, L = NULL, algorithm = "bb",
                            fwindow = NULL, control = NULL, call = NULL, ...) {
  # Internal engine implementing random-start gradient projection rotation.
  #
  # Args:
  #   A            : Unrotated factor loading matrix (p x k)
  #   Tmat         : Initial rotation/transformation matrix
  #   normalize    : Kaiser normalization - logical or weight matrix
  #   eps          : Convergence tolerance (default 1e-5)
  #   maxit        : Maximum iterations (default 2000)
  #   method       : Rotation criterion name
  #   methodArgs   : Additional arguments passed to the vgQ criterion function
  #   randomStarts : Number of random starts (0 = use Tmat as-is)
  #   orthogonal   : TRUE for orthogonal (GPForth), FALSE for oblique (GPFoblq)
  #   L            : Deprecated alias for A
  #   algorithm    : Algorithm used for step size alpha
  #   fwindow      : width of the non-monotone line search window;
  #                  NULL gives 1 for legacy and 10 for bb and cayley
  #   control      : optional list passed to GPForth/GPFoblq (alpha0,
  #                  max_halvings)
  #   call         : call from named wrapper function
  #
  # Returns:
  #   A GPArotation object from the best converged start. If no start
  #   converged, the best non-collapsed start is returned (with a
  #   warning). The function stops with an error only if every start
  #   collapsed.

  # --- Deprecation ---
  if (!is.null(L)) {
    warning("Argument 'L' is deprecated; using 'A' instead.", call. = FALSE)
    A <- L
  }

  # --- Accept factanal object ---
  extracted   <- .extract_A(A)
  A           <- extracted$A
  n.obs       <- extracted$n.obs
  correlation <- extracted$correlation

  # --- Default Tmat now that A is a plain matrix ---
  if (is.null(Tmat))
    Tmat <- diag(ncol(A))

  # --- Validation ---
  if (ncol(A) <= 1)
    stop("Rotation does not make sense for single-factor models.")

  valid_algos <- c("legacy", "bb", "cayley")
  algorithm   <- tolower(algorithm)

  if (!(algorithm %in% valid_algos))
    stop(paste("Invalid algorithm choice. Please select from:",
               paste(valid_algos, collapse = ", ")))

  if (algorithm == "cayley" && !orthogonal)
    stop("cayley implemented only in orthogonal rotation.")

  if (is.null(fwindow))
    fwindow <- switch(algorithm,
                      "legacy" = 1,
                      "bb"     = 10,
                      "cayley" = 10)
  fwindow <- max(1, round(fwindow))

  # --- Setup ---
  engine        <- if (orthogonal) GPForth else GPFoblq
  actual_starts <- max(1, randomStarts)
  Qvalues       <- numeric(actual_starts)
  Qconverged    <- logical(actual_starts)

  # best_res    : best result among converged starts (preferred)
  # best_stable : best result among non-collapsed starts, converged or not
  #               (fallback --- preserves long-standing behaviour where a
  #               non-converged-but-stable result, e.g. pstT/pstQ, is
  #               still returned with a warning)
  best_res     <- NULL
  best_f       <- Inf
  best_stable  <- NULL
  best_f_stable <- Inf

  n_collapsed    <- 0L
  n_nonconverged <- 0L

  # --- Execution loop ---
  for (i in 1:actual_starts) {
    current_Tmat <- if (randomStarts > 0) Random.Start(ncol(A)) else Tmat

    if (randomStarts > 1) {
      # Per-start warnings are suppressed here; failed starts are
      # counted below from each result and reported once.
      res <- suppressWarnings(
        engine(A, Tmat = current_Tmat, normalize = normalize, eps = eps,
               maxit = maxit, method = method, methodArgs = methodArgs,
               algorithm = algorithm, fwindow = fwindow, control = control)
      )
    } else {
      res <- engine(A, Tmat = current_Tmat, normalize = normalize, eps = eps,
                    maxit = maxit, method = method, methodArgs = methodArgs,
                    algorithm = algorithm, fwindow = fwindow, control = control)
    }

    Qvalues[i]    <- res$Table[nrow(res$Table), 2]
    Qconverged[i] <- res$convergence

    # Is this start collapsed? (factor correlations near-perfectly extreme)
    is_collapsed <- FALSE
    if (!orthogonal && !is.null(res$Phi) && ncol(res$Phi) > 1) {
      max_cor <- max(abs(res$Phi[lower.tri(res$Phi)]))
      is_collapsed <- max_cor > 0.999
    }
    # Count each failed start once
    if (is_collapsed)
      n_collapsed    <- n_collapsed + 1L
    else if (!res$convergence)
      n_nonconverged <- n_nonconverged + 1L

    if (res$convergence && Qvalues[i] < best_f) {
      best_res <- res
      best_f   <- Qvalues[i]
    }
    if (!is_collapsed && Qvalues[i] < best_f_stable) {
      best_stable   <- res
      best_f_stable <- Qvalues[i]
    }
  }

  # --- Select result: prefer converged, fall back to stable-but-unconverged ---
  if (!is.null(best_res)) {
    # at least one clean convergence --- use it
  } else if (!is.null(best_stable)) {
    best_res <- best_stable
  } else {
    # every single start collapsed --- nothing usable to return
    stop("GPFoblq/GPForth: none of the ", actual_starts, " rotation start(s) ",
         "produced a usable result --- all collapsed (|phi_ij| > 0.999).\n",
         "No usable result to return.\n\n",
         "Most likely cause: too many factors extracted for this data.\n",
         "Suggestions:\n",
         "  - Reduce the number of factors\n",
         "  - Try a bounded criterion (e.g. quartimin, oblimin with gam = 0)\n",
         "  - Increase maxit or try algorithm = \"bb\" with fwindow = 10\n",
         "  - Check model fit statistics (RMSEA, SRMR) for the appropriate k",
         call. = FALSE)
  }

  # --- Warn if some starts were discarded (collapsed and/or non-converged) ---
  if (randomStarts > 1 && (n_collapsed > 0 || n_nonconverged > 0)) {
    n_bad <- n_collapsed + n_nonconverged
    warning(n_bad, " of ", actual_starts, " random start(s) collapsed or ",
            "failed to converge and were discarded.\n",
            if (n_collapsed > 0)
              paste0("  - ", n_collapsed, " start(s) had collapsed factors ",
                     "(|phi_ij| > 0.999)\n"),
            if (n_nonconverged > 0)
              paste0("  - ", n_nonconverged, " start(s) did not converge\n"),
            "Best available start is used.",
            call. = FALSE)
  }

  # --- Random start diagnostics ---
  if (randomStarts > 1) {
    Q_conv <- Qvalues[Qconverged]
    if (length(Q_conv) > 0) {
      Q_round    <- round(Q_conv / eps) * eps
      Qmin_round <- min(Q_round)
      best_res$randStartChar <- c(
        randomStarts = randomStarts,
        Converged    = sum(Qconverged),
        atMinimum    = sum(Q_round == Qmin_round),
        localMins    = length(unique(Q_round))
      )
    } else {
      best_res$randStartChar <- c(
        randomStarts = randomStarts,
        Converged    = 0L,
        atMinimum    = NA_integer_,
        localMins    = NA_integer_
      )
    }
  }

  # --- Finalize for S3 print/summary ---
  if (!orthogonal)
    dimnames(best_res$Phi) <- list(colnames(A), colnames(A))

  best_res$n.obs       <- n.obs
  best_res$correlation <- correlation
  best_res$call        <- call
  best_res$methodName  <- method
  best_res$methodArgs  <- methodArgs
  best_res
}

.extract_A <- function(A) {
  # Accept a factanal object or raw matrix/loadings.
  # Returns a named list: A (plain matrix), n.obs, correlation.
  if (inherits(A, "factanal")) {
    list(
      A           = unclass(A$loadings),  # strip "loadings" class -> plain matrix
      n.obs       = A$n.obs,
      correlation = A$correlation
    )
  } else {
    list(
      A           = unclass(A),           # also strips "loadings" if passed directly
      n.obs       = NULL,
      correlation = NULL
    )
  }
}

.GPA_control <- function(control) {
  # Defaults and checks for the control argument of GPForth and GPFoblq.
  #   alpha0       : starting step size (positive number, default 1).
  #                  Callers that run GPA repeatedly from the previous
  #                  solution (lpT, lpQ) pass the alpha returned by the
  #                  previous call.
  #   max_halvings : maximum number of halvings of the step size in one
  #                  line search (non-negative integer, default 10).
  ctrl <- list(alpha0 = 1, max_halvings = 10L)
  if (is.null(control)) return(ctrl)
  if (!is.list(control) || is.null(names(control)) || any(names(control) == ""))
    stop("control must be a named list.", call. = FALSE)
  unknown <- setdiff(names(control), names(ctrl))
  if (length(unknown))
    stop("unknown control element(s): ", paste(unknown, collapse = ", "),
         ". Valid: alpha0, max_halvings.", call. = FALSE)
  ctrl[names(control)] <- control
  a <- ctrl$alpha0
  if (!is.numeric(a) || length(a) != 1 || !is.finite(a) || a <= 0)
    stop("control$alpha0 must be a single positive number.", call. = FALSE)
  m <- ctrl$max_halvings
  if (!is.numeric(m) || length(m) != 1 || !is.finite(m) || m < 0 || m != round(m))
    stop("control$max_halvings must be a single non-negative integer.", call. = FALSE)
  ctrl$max_halvings <- as.integer(m)
  ctrl
}

GPFRSorth <- function(A, Tmat = NULL, normalize = FALSE, eps = 1e-5,
                      maxit = 2000, method = "varimax", methodArgs = NULL,
                      randomStarts = 0, algorithm = "bb", fwindow = NULL, ...) {
  # Orthogonal rotation with optional random starts. Wrapper for .GPA_RS_engine.
  #
  # Args:
  #   A            : Unrotated factor loading matrix (p x k)
  #   Tmat         : Initial rotation matrix (default: identity)
  #   normalize    : Kaiser normalization - logical or weight matrix
  #   eps          : Convergence tolerance (default 1e-5)
  #   maxit        : Maximum iterations (default 2000)
  #   method       : Rotation criterion (default "varimax")
  #   methodArgs   : Additional arguments passed to the vgQ criterion function
  #   randomStarts : Number of random starts (0 = use Tmat as-is)
  #   algorithm	   : Engine used for step size alpha
  #   fwindow      : width of the non-monotone line search window;
  #                  NULL gives 1 for legacy and 10 for bb and cayley
  
  mc <- match.call()
  .GPA_RS_engine(A = A, Tmat = Tmat, normalize = normalize, eps = eps,
                 maxit = maxit, method = method, methodArgs = methodArgs,
                 randomStarts = randomStarts, orthogonal = TRUE, call = mc, 
                 algorithm = algorithm, fwindow = fwindow, ...)
}

GPFRSoblq <- function(A, Tmat = NULL, normalize = FALSE, eps = 1e-5,
                      maxit = 2000, method = "quartimin", methodArgs = NULL,
                      randomStarts = 0, algorithm = "bb", fwindow = NULL, ...) {
  # Oblique rotation with optional random starts. Wrapper for .GPA_RS_engine.
  #
  # Args:
  #   A            : Unrotated factor loading matrix (p x k)
  #   Tmat         : Initial transformation matrix (default: identity)
  #   normalize    : Kaiser normalization - logical or weight matrix
  #   eps          : Convergence tolerance (default 1e-5)
  #   maxit        : Maximum iterations (default 2000)
  #   method       : Rotation criterion (default "quartimin")
  #   methodArgs   : Additional arguments passed to the vgQ criterion function
  #   randomStarts : Number of random starts (0 = use Tmat as-is)
  #   algorithm	   : Engine used for step size alpha
  #   fwindow      : width of the non-monotone line search window;
  #                  NULL gives 1 for legacy and 10 for bb and cayley


  mc <- match.call()
  .GPA_RS_engine(A = A, Tmat = Tmat, normalize = normalize, eps = eps,
                 maxit = maxit, method = method, methodArgs = methodArgs,
                 randomStarts = randomStarts, orthogonal = FALSE, call = mc, 
                 algorithm = algorithm, fwindow = fwindow, ...)
}
