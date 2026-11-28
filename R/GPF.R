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

GPForth <- function(A,
                    Tmat       = diag(ncol(A)),
                    normalize  = FALSE,
                    eps        = 1e-05,
                    maxit      = 2000,
                    method     = "varimax",
                    methodArgs = NULL,
                    algorithm  = "bb",
                    fwindow    = NULL,
                    control    = NULL) {
  # Gradient Projection Algorithm for orthogonal rotation (Bernaards & Jennrich, 2005).
  #
  # Args:
  #   A          : Unrotated factor loading matrix (p x k)
  #   Tmat       : Initial rotation matrix (default: identity)
  #   normalize  : Kaiser normalization - logical or weight matrix
  #   eps        : Convergence tolerance on gradient norm (default 1e-5)
  #   maxit      : Maximum iterations (default 2000)
  #   method     : Rotation criterion, e.g. "varimax", "quartimin" (default "varimax")
  #   methodArgs : Additional arguments passed to the vgQ criterion function
  #   algorithm  : Algorithm used for step size alpha
  #   control    : optional list with alpha0 (starting step size, default 1)
  #                and max_halvings (maximum halvings of the step size per
  #                line search, default 10); see .GPA_control()
  #   fwindow    : width of the non-monotone line search
  #
  # Returns:
  #   A GPArotation object with:
  #     loadings    - rotated loading matrix
  #     Th          - final rotation matrix
  #     Table       - iteration history (iter, f, log10(gradient norm), alpha)
  #     method      - method label from criterion function
  #     orthogonal  - TRUE (orthogonal rotation)
  #     convergence - TRUE if converged within maxit (FALSE if the line
  #                   search found no acceptable step)
  #     nEval       - number of criterion/gradient evaluations
  #     Gq          - final gradient matrix

  # --- Accept factanal object ---
  extracted   <- .extract_A(A)
  A           <- extracted$A
  n.obs       <- extracted$n.obs
  correlation <- extracted$correlation

  # --- Kaiser normalization ---
  if ((!is.logical(normalize)) || normalize) {
    Wnormal   <- NormalizingWeight(A, normalize = normalize)
    normalize <- TRUE
    A         <- A / Wnormal
  }

  if (ncol(A) < 2)
    stop("Rotation does not make sense for single-factor models.")

  A_unrotated <- A

  # --- Validation ---
  algorithm <- tolower(algorithm)
  if (!(algorithm %in% c("legacy", "bb", "cayley")))
    stop("Invalid algorithm choice. Please select from: legacy, bb, cayley",
         call. = FALSE)
  # fwindow = NULL (default): 1 for legacy (monotone, Jennrich 2001),
  # 10 for bb and cayley (non-monotone)
  if (is.null(fwindow)) fwindow <- ifelse(algorithm == "legacy", 1, 10)
  fwindow <- max(1, round(fwindow))
  ctrl    <- .GPA_control(control)

  # --- Initialization ---
  Tinit  <- Tmat
  vgQfun <- paste("vgQ", method, sep = ".")
  alpha  <- ctrl$alpha0
  alpha_last <- alpha          # step size of the last accepted step
  Tmat_prev <- NULL
  Gp_prev    <- NULL
  L      <- A %*% Tmat
  VgQ    <- do.call(vgQfun, append(list(L), methodArgs))
  nEval  <- 1L                 # number of criterion/gradient evaluations
  f      <- VgQ$f
  G      <- crossprod(A, VgQ$Gq)
  VgQt   <- VgQ                # value at the start, in case Tmat is already a solution
  ls_failed <- FALSE
  # At most max_halvings halvings of alpha per iteration (default 10, as in
  # Bernaards & Jennrich 2005); 11 trial steps in total.
  max_halvings <- ctrl$max_halvings
  Table  <- matrix(NA_real_, nrow = maxit + 1, ncol = 4,
                   dimnames = list(NULL, c("iter", "f", "log10(s)", "alpha")))

  # --- Main loop ---
  for (iter in 0:maxit) {

    M  <- crossprod(Tmat, G)
    S  <- (M + t(M)) / 2
    Gp <- G - Tmat %*% S
    s  <- sqrt(sum(Gp^2))

    Table[iter + 1, ] <- c(iter, f, log10(s), alpha)

    if (s < eps) break

    # --- Barzilai-Borwein step size ---
    if (algorithm %in% c("bb", "cayley") && !is.null(Tmat_prev)) {
      dT       <- Tmat - Tmat_prev
      dGp      <- Gp    - Gp_prev
      bb_denom <- abs(sum(dT * dGp))
      if (bb_denom > 1e-14) {
        alpha <- sum(dT^2) / bb_denom              # standard BB
        alpha <- max(1e-10, min(alpha, 20))
      }
      # BB sets alpha directly - enter line search without doubling;
      # if the denominator is ~0, the previous alpha is kept
    } else {
      alpha <- 2 * alpha  # original behaviour
    }

    fwindow_range <- max(1, (iter + 1) - fwindow + 1):(iter + 1)
    target_f <- max(Table[fwindow_range ,2], na.rm = TRUE)

    # --- Line search ---
    # Trial values are kept separate from the current state and copied
    # over only when a step is accepted.
    if (algorithm == "cayley") {
      W <- Gp %*% t(Tmat) - Tmat %*% t(Gp)
      I <- diag(ncol(Tmat))
    }
    accepted <- FALSE
    for (i in 0:max_halvings) {
      if (algorithm == "cayley") {
        # Cayley retraction. Since W %*% Tmat = 2 Gp, the factor alpha/4
        # makes the step agree with the SVD step, Tmat - alpha * Gp, to
        # first order in alpha.
        Tmat_try <- solve(I + (alpha / 4) * W, (I - (alpha / 4) * W) %*% Tmat)
      } else {
        # SVD retraction
        UDV      <- svd(Tmat - alpha * Gp)
        Tmat_try <- UDV$u %*% t(UDV$v)
      }
      L_try   <- A %*% Tmat_try
      VgQ_try <- do.call(vgQfun, append(list(L_try), methodArgs))
      nEval   <- nEval + 1L
      if ((target_f - VgQ_try$f) > 0.5 * s^2 * alpha) {
        accepted   <- TRUE
        alpha_last <- alpha
        break
      }
      alpha <- alpha / 2
    }

    # No acceptable step: stop with the current (consistent) state
    if (!accepted) {
      ls_failed <- TRUE
      break
    }

    Tmat_prev <- Tmat
    Gp_prev   <- Gp
    Tmat      <- Tmat_try
    L         <- L_try
    VgQt      <- VgQ_try
    f         <- VgQt$f
    G         <- crossprod(A, VgQt$Gq)
  }
  
  # --- Convergence check ---
  convergence <- (s < eps)
  if (ls_failed) {
    warning("GPForth: line search found no acceptable step at iteration ",
            iter, " (s = ", signif(s, 4), ", target eps = ", eps, ").\n",
            "Stopping early; convergence = FALSE.", call. = FALSE)
  } else if (iter == maxit && !convergence) {
    conv_gap <- paste0("Algorithm stopped at s = ", signif(s, 4),
                       " (target eps = ", eps, ").")
    suggestion <- if (algorithm == "legacy")
      "Consider: increase maxit or try algorithm = \"bb\" with fwindow = 10."
    else if (algorithm == "bb")
      "Consider: increase maxit, increase fwindow, or try algorithm = \"cayley\"."
    else if (algorithm == "cayley")
      "Consider: increase maxit or try algorithm = \"bb\" with fwindow = 10."
    warning("Convergence not obtained in GPForth. ", maxit, " iterations used.\n",
            conv_gap, "\n", suggestion)
  }

  # --- Trim Table ---
  Table <- Table[1:(iter + 1), , drop = FALSE]

  # --- Undo normalization ---
  if (normalize)
    L <- L * Wnormal

  dimnames(L) <- dimnames(A)

  class(L) <- "loadings"
  attr(L, "covariance") <- diag(ncol(L))

  r <- list(
    loadings    = L,
    Th          = Tmat,
    Tinit       = Tinit,
    Table       = Table,
    method      = VgQ$Method,
    methodName  = method,
    methodArgs  = methodArgs,
    orthogonal  = TRUE,
    convergence = convergence,
    algorithm   = algorithm,
    fwindow     = fwindow,
    nEval       = nEval,
    alpha       = alpha_last,
    lineSearchFailed = ls_failed,
    Gq          = VgQt$Gq,
    n.obs       = n.obs,
    correlation = correlation
  )
  attr(r, "A_unrotated") <- A_unrotated
  class(r) <- "GPArotation"
  r
}

GPFoblq <- function(A,
                    Tmat       = diag(ncol(A)),
                    normalize  = FALSE,
                    eps        = 1e-05,
                    maxit      = 2000,
                    method     = "quartimin",
                    methodArgs = NULL,
                    algorithm  = "bb",
                    fwindow    = NULL,
                    control    = NULL) {
  # Gradient Projection Algorithm for oblique rotation (Bernaards & Jennrich, 2005).
  #
  # Args:
  #   A          : Unrotated factor loading matrix (p x k)
  #   Tmat       : Initial transformation matrix (default: identity)
  #   normalize  : Kaiser normalization - logical or weight matrix
  #   eps        : Convergence tolerance on gradient norm (default 1e-5)
  #   maxit      : Maximum iterations (default 2000)
  #   method     : Rotation criterion, e.g. "quartimin" (default "quartimin")
  #   methodArgs : Additional arguments passed to the vgQ criterion function
  #   algorithm  : Algorithm used for step size alpha
  #   control    : optional list with alpha0 (starting step size, default 1)
  #                and max_halvings (maximum halvings of the step size per
  #                line search, default 10); see .GPA_control()
  #   fwindow    : width of the non-monotone line search
  #
  # Returns:
  #   A GPArotation object with:
  #     loadings    - rotated loading matrix
  #     Phi         - factor correlation matrix (t(Tmat) %*% Tmat)
  #     Th          - final transformation matrix
  #     Table       - iteration history (iter, f, log10(gradient norm), alpha)
  #     method      - method label from criterion function
  #     orthogonal  - FALSE (oblique rotation)
  #     convergence - TRUE if converged within maxit without factor collapse
  #     Gq          - final gradient matrix
  #     n.obs       - n.obs from factanal; NULL if not from factanal
  #     correlation - correlation matrix from factanal; NULL if not from factanal

  # --- Accept factanal object ---
  extracted   <- .extract_A(A)
  A           <- extracted$A
  n.obs       <- extracted$n.obs
  correlation <- extracted$correlation

  if (ncol(A) < 2)
    stop("Rotation does not make sense for single-factor models.")

  # --- Kaiser normalization ---
  if ((!is.logical(normalize)) || normalize) {
    Wnormal   <- NormalizingWeight(A, normalize = normalize)
    normalize <- TRUE
    A         <- A / Wnormal
  }

  A_unrotated <- A

  # --- Validation ---
  algorithm <- tolower(algorithm)
  if (algorithm == "cayley")
    stop("algorithm = \"cayley\" is only available for orthogonal rotation. ",
         "Use GPForth or an orthogonal rotation wrapper.", call. = FALSE)
  if (!(algorithm %in% c("legacy", "bb")))
    stop("Invalid algorithm choice for oblique rotation. ",
         "Please select from: legacy, bb", call. = FALSE)

  # fwindow = NULL (default): 1 for legacy (monotone, Jennrich 2002),
  # 10 for bb (non-monotone)
  if (is.null(fwindow)) fwindow <- ifelse(algorithm == "legacy", 1, 10)
  fwindow <- max(1, round(fwindow))
  ctrl    <- .GPA_control(control)

  # --- Initialization ---
  # Check initial Tmat is invertible
  Tmat_inv <- tryCatch(
    solve(Tmat),
    error = function(e)
      stop("GPFoblq: initial Tmat is singular and cannot be inverted.\n",
           "Supply a non-singular starting matrix.", call. = FALSE)
  )

  Tinit     <- Tmat
  vgQfun    <- paste("vgQ", method, sep = ".")
  alpha     <- ctrl$alpha0
  alpha_last <- alpha          # step size of the last accepted step
  Tmat_prev <- NULL
  Gp_prev   <- NULL
  L         <- A %*% t(Tmat_inv)
  VgQ       <- do.call(vgQfun, append(list(L), methodArgs))
  f         <- VgQ$f
  nEval     <- 1L              # number of criterion/gradient evaluations
  G         <- -t(t(L) %*% VgQ$Gq %*% Tmat_inv)
  VgQt      <- VgQ             # value at the start, in case Tmat is already a solution
  ls_failed <- FALSE           # TRUE if no acceptable step was found
  ls_singular <- FALSE         # TRUE if every trial step was singular
  max_halvings <- ctrl$max_halvings   # see GPForth
  Table     <- matrix(NA_real_, nrow = maxit + 1, ncol = 4,
                      dimnames = list(NULL, c("iter", "f", "log10(s)", "alpha")))

  # --- Main loop ---
  for (iter in 0:maxit) {

    Gp <- G - Tmat %*% diag(colSums(Tmat * G))
    s  <- sqrt(sum(Gp^2))

    Table[iter + 1, ] <- c(iter, f, log10(s), alpha)

    if (s < eps) break

    # --- Barzilai-Borwein step size ---
    if (algorithm == "bb" && !is.null(Tmat_prev)) {
      dT       <- Tmat - Tmat_prev
      dGp      <- Gp   - Gp_prev
      bb_denom <- abs(sum(dT * dGp))
      if (bb_denom > 1e-14) {
        alpha <- sum(dT^2) / bb_denom              # standard BB
        alpha <- max(1e-10, min(alpha, 20))
      }
      # if the denominator is ~0, the previous alpha is kept
    } else {
      alpha <- 2 * alpha
    }

    fwindow_range <- max(1, (iter + 1) - fwindow + 1):(iter + 1)
    target_f      <- max(Table[fwindow_range, 2], na.rm = TRUE)

    # --- Line search ---
    # Trial values are kept separate from the current state and copied
    # over only when a step is accepted. Singular trial steps are
    # rejected (alpha halved and retried) rather than substituting a
    # pseudo-inverse.
    accepted  <- FALSE
    n_regular <- 0L
    for (i in 0:max_halvings) {
      X        <- Tmat - alpha * Gp
      Tmat_try <- X %*% diag(1 / sqrt(colSums(X^2)))

      Tinv_try <- tryCatch(solve(Tmat_try), error = function(e) NULL)
      if (is.null(Tinv_try)) {
        alpha <- alpha / 2
        next
      }
      n_regular <- n_regular + 1L

      L_try   <- A %*% t(Tinv_try)
      VgQ_try <- do.call(vgQfun, append(list(L_try), methodArgs))
      nEval   <- nEval + 1L
      if ((target_f - VgQ_try$f) > 0.5 * s^2 * alpha) {
        accepted   <- TRUE
        alpha_last <- alpha
        break
      }
      alpha <- alpha / 2
    }

    # No acceptable step: stop with the current (consistent) state
    if (!accepted) {
      ls_failed   <- TRUE
      ls_singular <- (n_regular == 0L)
      break
    }

    Tmat_prev <- Tmat
    Gp_prev   <- Gp
    Tmat      <- Tmat_try
    Tmat_inv  <- Tinv_try
    L         <- L_try
    VgQt      <- VgQ_try
    f         <- VgQt$f
    G         <- -t(t(L) %*% VgQt$Gq %*% Tmat_inv)
  }

  # --- Convergence and collapse check ---
  convergence <- (s < eps)
  Phi         <- t(Tmat) %*% Tmat
  max_cor     <- if (ncol(Tmat) > 1)
                   max(abs(Phi[lower.tri(Phi)])) else 0

  # Factor collapse: detected regardless of convergence status.
  # When factors collapse (|phi_ij| ~ 1), the rotation identity
  # A = L t(T) is violated and results are meaningless.
  if (max_cor > 0.999) {
    warning("GPFoblq: factors have collapsed (max |phi_ij| = ",
            round(max_cor, 4), ").\n",
            "The rotation identity A = L t(T) is violated ",
            "and results are not trustworthy.\n",
            "This almost always indicates factor over-extraction. ",
            "Try reducing the number of extracted factors.",
            call. = FALSE)
    convergence <- FALSE
  } else if (ls_failed) {
    warning("GPFoblq: line search found no acceptable step at iteration ",
            iter, if (ls_singular) " (all trial steps were singular)",
            " (s = ", signif(s, 4), ", target eps = ", eps, ").\n",
            "Stopping early; convergence = FALSE.", call. = FALSE)
  } else if (iter == maxit && !convergence) {
    conv_gap   <- paste0("Algorithm stopped at s = ", signif(s, 4),
                         " (target eps = ", eps, ").")
    suggestion <- if (algorithm == "legacy")
      "Consider: increase maxit or try algorithm = \"bb\" with fwindow = 10."
    else
      "Consider: increase maxit or increase fwindow."
    if (max_cor > 0.85) {
      warning("Convergence not obtained in GPFoblq. ", maxit, " iterations used.\n",
              conv_gap, "\n",
              "DIAGNOSTIC: Extreme factor correlations detected (Max = ",
              round(max_cor, 3), ").\n",
              "This almost always indicates factor over-extraction. ",
              "Try reducing the number of extracted factors.")
    } else {
      warning("Convergence not obtained in GPFoblq. ", maxit, " iterations used.\n",
              conv_gap, "\n", suggestion)
    }
  }

  # --- Trim Table ---
  Table <- Table[1:(iter + 1), , drop = FALSE]

  # --- Undo normalization ---
  if (normalize)
    L <- L * Wnormal

  dimnames(L) <- dimnames(A)

  # --- covariance attribute for print.loadings ---
  class(L) <- "loadings"
  attr(L, "covariance") <- Phi

  r <- list(
    loadings    = L,
    Phi         = Phi,
    Th          = Tmat,
    Tinit       = Tinit,
    Table       = Table,
    method      = VgQ$Method,
    methodName  = method,
    methodArgs  = methodArgs,
    orthogonal  = FALSE,
    convergence = convergence,
    algorithm   = algorithm,
    fwindow     = fwindow,
    nEval       = nEval,
    alpha       = alpha_last,
    lineSearchFailed = ls_failed,
    Gq          = VgQt$Gq,
    n.obs       = n.obs,
    correlation = correlation
  )
  attr(r, "A_unrotated") <- A_unrotated
  class(r) <- "GPArotation"
  r
}



###########################################################################
# Legacy functions - retained for historical reference and reproducibility.
# Original implementations from Bernaards & Jennrich (2005).
# Superseded by the updated GPForth and GPFoblq above (GPArotation 2026.4-1).
# Note: commented-out lines are preserved intentionally as part of the
# original development history.
###########################################################################


GPForth.legacy <- function(A,
                           Tmat       = diag(ncol(A)),
                           normalize  = FALSE,
                           eps        = 1e-05,
                           maxit      = 1000,
                           method     = "varimax",
                           methodArgs = NULL) {
  # Legacy implementation of GPForth (Bernaards & Jennrich, 2005).
  # Retained for historical reference and reproducibility.
  # Superseded by GPForth in GPArotation 2026.4-1.
  if((!is.logical(normalize)) || normalize) {
     W <- NormalizingWeight(A, normalize=normalize)
     normalize <- TRUE
     A <- A/W
     }
 if(1 >= ncol(A)) stop("rotation does not make sense for single factor models.")
 al <- 1
 L <- A %*% Tmat
 #Method <- get(paste("vgQ",method,sep="."))
 #VgQ <- Method(L, ...)
 Method <- paste("vgQ",method,sep=".")
 VgQ <- do.call(Method, append(list(L), methodArgs))
 G <- crossprod(A,VgQ$Gq)
 f <- VgQ$f
 Table <- NULL
 #set initial value for the unusual case of an exact initial solution 
 VgQt <- do.call(Method, append(list(L), methodArgs))   
 for (iter in 0:maxit){
   M <- crossprod(Tmat,G)
   S <- (M + t(M))/2
   Gp <- G - Tmat %*% S
   s <- sqrt(sum(diag(crossprod(Gp))))
   Table <- rbind(Table, c(iter, f, log10(s), al))
   if (s < eps)  break
   al <- 2*al
   for (i in 0:10){
     X <- Tmat - al * Gp
     UDV <- svd(X)
     Tmatt <- UDV$u %*% t(UDV$v)
     L <- A %*% Tmatt
     #VgQt <- Method(L, ...)
     VgQt <- do.call(Method, append(list(L), methodArgs))
     if (VgQt$f < (f - 0.5*s^2*al)) break
     al <- al/2
     }
   Tmat <- Tmatt
   f <- VgQt$f
   G <- crossprod(A,VgQt$Gq)
   }
 convergence <- (s < eps)
 if ((iter == maxit) & !convergence)
     warning("convergence not obtained in GPForth. ", maxit, " iterations used.")
 if(normalize) L <- L * W
 dimnames(L) <- dimnames(A)
 r <- list(loadings=L, Th=Tmat, Table=Table, 
        method=VgQ$Method, orthogonal=TRUE, convergence=convergence, Gq=VgQt$Gq)
 class(r) <- "GPArotation"
 r
}

GPFoblq.legacy <- function(A,
                           Tmat       = diag(ncol(A)),
                           normalize  = FALSE,
                           eps        = 1e-05,
                           maxit      = 1000,
                           method     = "quartimin",
                           methodArgs = NULL) {
  # Legacy implementation of GPFoblq (Bernaards & Jennrich, 2005).
  # Retained for historical reference and reproducibility.
  # Superseded by GPFoblq in GPArotation 2026.4-1.
  
 if(1 >= ncol(A)) stop("rotation does not make sense for single factor models.")
 if((!is.logical(normalize)) || normalize) {
     W <- NormalizingWeight(A, normalize=normalize)
     normalize <- TRUE
     A <- A/W
     }
 al <- 1
 L <- A %*% t(solve(Tmat))
 #Method <- get(paste("vgQ",method,sep="."))
 #VgQ <- Method(L, ...)
 Method <- paste("vgQ",method,sep=".")
 VgQ <- do.call(Method, append(list(L), methodArgs))
 G <- -t(t(L) %*% VgQ$Gq %*% solve(Tmat))
 f <- VgQ$f
 Table <- NULL
 #Table <- c(-1,f,log10(sqrt(sum(diag(crossprod(G))))),al)
 #set initial value for the unusual case of an exact initial solution 
 VgQt <- do.call(Method, append(list(L), methodArgs))   
 for (iter in 0:maxit){
   Gp <- G - Tmat %*% diag(c(rep(1,nrow(G)) %*% (Tmat*G)))
   s <- sqrt(sum(diag(crossprod(Gp))))
   Table <- rbind(Table,c(iter,f,log10(s),al))
   if (s < eps) break
   al <- 2*al
   for (i in 0:10){
     X <- Tmat - al*Gp
     v <- 1/sqrt(c(rep(1,nrow(X)) %*% X^2))
     Tmatt <- X %*% diag(v)
     L <- A %*% t(solve(Tmatt))
     #VgQt <- Method(L, ...)
     VgQt <- do.call(Method, append(list(L), methodArgs))
     improvement <- f - VgQt$f 
     if (improvement >  0.5*s^2*al) break
     al <- al/2
     }
   Tmat <- Tmatt
   f <- VgQt$f
   G <- -t(t(L) %*% VgQt$Gq %*% solve(Tmatt))
   }
 convergence <- (s < eps)
 if ((iter == maxit) & !convergence)
     warning("convergence not obtained in GPFoblq. ", maxit, " iterations used.")
 if(normalize) L <- L * W
 dimnames(L) <- dimnames(A)

 # N.B. renaming Lh to loadings in specificific rotations 
 #   uses fact that  Lh is first.
 r <- list(loadings=L, Phi=t(Tmat) %*% Tmat, Th=Tmat, Table=Table,
      method=VgQ$Method, orthogonal=FALSE, convergence=convergence, Gq=VgQt$Gq)
 class(r) <- "GPArotation"
 r
}