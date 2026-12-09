
plot_trajectory <- function(res, factors = c(1, 2), items = NULL, main = NULL) {

  trajectory_data <- .reconstruct_trajectory(res)

  # Order and signs of the factors as in print() and summary() (see
  # .sortGPALoadings), applied to every iterate, so that 'factors' refers
  # to the factors as printed
  L_fin <- unclass(res$loadings)
  vx    <- if (res$orthogonal) colSums(L_fin^2) else diag(res$Phi %*% crossprod(L_fin))
  ord   <- order(vx, decreasing = TRUE)
  sgn   <- ifelse(colSums(L_fin[, ord, drop = FALSE]) < 0, -1, 1)
  trajectory_data <- lapply(trajectory_data, function(Ti)
    Ti[, ord, drop = FALSE] %*% diag(sgn, length(sgn)))

  A_unrotated <- attr(res, "A_unrotated")
  p <- nrow(A_unrotated)
  if (is.null(items)) items <- 1:p

  # Build main title
  if (is.null(main)) {
    main_title <- paste("Factor Migration Trajectory:", res$method)
  } else {
    main_title <- main  # "" suppresses title, any string overrides
  }

  plot(NULL, xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1), 
       xlab = paste("Factor", factors[1]),
       ylab = paste("Factor", factors[2]),
       main = main_title)

  # Draw manifold (Unit Circle)
  theta <- seq(0, 2*pi, length.out = 100)
  lines(cos(theta), sin(theta), col = "gray90")
  abline(h = 0, v = 0, col = "gray94", lty = 2)

  cols <- rainbow(length(items))

  for (i in seq_along(items)) {
    var_idx <- items[i]

    trajectory_coords <- t(sapply(trajectory_data, function(Ti) {
      if (res$orthogonal) {
        L_step <- A_unrotated %*% Ti
      } else {
        L_step <- A_unrotated %*% t(solve(Ti))
      }
      return(L_step[var_idx, factors])
    }))

##    points(trajectory_coords[1, 1], trajectory_coords[1, 2],
##           col = cols[i], pch = 4, cex = 0.5)
##    lines(trajectory_coords[, 1], trajectory_coords[, 2],
##          col = cols[i], lwd = 1)
##    points(trajectory_coords[nrow(trajectory_coords), 1],
##           trajectory_coords[nrow(trajectory_coords), 2],
##           col = cols[i], pch = 16, cex = 0.8)
##    text(trajectory_coords[nrow(trajectory_coords), 1],
##         trajectory_coords[nrow(trajectory_coords), 2],
##         labels = var_idx, pos = 3, cex = 0.7, col = cols[i])

    points(trajectory_coords[1, 1], trajectory_coords[1, 2],
           col = "black", pch = 4, cex = 0.5)
    lines(trajectory_coords[, 1], trajectory_coords[, 2],
          col = cols[i], lwd = 1)
    points(trajectory_coords[nrow(trajectory_coords), 1],
           trajectory_coords[nrow(trajectory_coords), 2],
           col = "black", pch = 16, cex = 0.8)
    text(trajectory_coords[nrow(trajectory_coords), 1],
         trajectory_coords[nrow(trajectory_coords), 2],
         labels = var_idx, pos = 3, cex = 0.7, col = "black")
  }

  stats_text <- paste0(
    "Algorithm: ", res$algorithm, "\n",
    "fwindow: ", res$fwindow, "\n",
    "Iterations: ", nrow(res$Table) - 1, "\n",
    "Final f: ", signif(res$Table[nrow(res$Table), 2], 3), "\n",
    "Final s: ", signif(res$Table[nrow(res$Table), 3], 3)
  )
  legend("topleft", legend = stats_text, bty = "n", cex = 0.8,
         adj = c(0, 0.5), inset = c(0, -0.05))
}

#############################################
## diagnostics plot
#############################################

plot_gpa_diagnostics <- function(res, trajectory_history = .reconstruct_trajectory(res), main = NULL) {
    # --- Input validation ---
    if (missing(res) || is.null(res))
        stop("'res' must be a GPArotation object.", call. = FALSE)
    if (!inherits(res, "GPArotation"))
        stop("'res' must be a GPArotation object, got: ", class(res), call. = FALSE)
    if (is.null(res$Table))
        stop("'res$Table' is missing - was this object created by GPForth or GPFoblq?",
             call. = FALSE)
    if (is.null(attr(res, "A_unrotated")))
        stop("'A_unrotated' attribute missing - object may have been created by a legacy function.",
             call. = FALSE)

    tab         <- data.frame(res$Table)
    A_unrotated <- attr(res, "A_unrotated")

    if (res$orthogonal) {
        mid_metric <- sapply(trajectory_history, function(Ti) {
            L <- A_unrotated %*% Ti
            var(as.vector(L^2))
        })
        mid_label <- "Var(Loadings^2)"
        mid_title <- "Simple Structure Emergence"
    } else {
        mid_metric <- sapply(trajectory_history, function(Ti) {
            Phi <- t(Ti) %*% Ti
            max(abs(Phi[lower.tri(Phi)]))
        })
        mid_label <- "Max |phi_ij|"
        mid_title <- "Factor Redundancy Trace"
    }

    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
    layout(matrix(c(1, 2, 3), ncol = 1), heights = c(2, 1, 1))

    # 1. Top panel - criterion gap
    f_gap <- pmax(tab$f - min(tab$f), .Machine$double.eps^0.5)
    par(mar = c(0, 4, 3, 2))
    plot(tab$iter, log10(f_gap), type = "l", col = "blue", lwd = 2,
         xaxt = "n", xlab = "", ylab = "log10(f-f[min])")
    main_title <- if (is.null(main))
      paste0(res$method, " - ",
           ifelse(res$convergence, "Converged", "Did not converge"))
    else
      main

    title(main = main_title)

    legend("topright", legend = "Criterion Gap", bty = "n", cex = 0.85)
    grid(lty = 3, col = "gray90")

    # 2. Middle panel - structural metric
    par(mar = c(0, 4, 2, 2))
    plot(0:(length(trajectory_history) - 1), mid_metric,
         type = "l", col = "darkgreen", lwd = 1.5,
         xaxt = "n", xlab = "", ylab = mid_label)
    if (mid_metric[length(mid_metric)] > mid_metric[1]) {
        legend("bottomright", legend = mid_title, bty = "n", cex = 0.85)
    } else {
        legend("topright",    legend = mid_title, bty = "n", cex = 0.85)
    }
    grid(lty = 3, col = "gray90")

    # 3. Bottom panel - gradient norm
    par(mar = c(4, 4, 2, 2))
    plot(tab$iter, tab$"log10.s.", type = "l", col = "darkred",
         xlab = "Iteration", ylab = "log10(s)")
    legend("topright", legend = "Gradient Norm", bty = "n", cex = 0.85)
    abline(h = log10(1e-5), lty = 2, col = "gray")
    grid(lty = 3, col = "gray90")
}

##########################################################################
## 1. Internal Utility: Trajectory Reconstruction Engine
##########################################################################
.reconstruct_trajectory <- function(res) {
  # Rotation matrices T_0, T_1, ..., T_n of a GPForth or GPFoblq run, one
  # for each row of res$Table (T_0 = res$Tinit).
  #
  # The iterates are not stored in the result, so they are recomputed by
  # calling GPForth or GPFoblq itself from res$Tinit: T_k is the rotation
  # matrix after k steps, i.e. the result of a run with maxit = k - 1
  # (when maxit is reached, the returned matrix is one step beyond the
  # last row of Table). Because the algorithm itself is called, the
  # trajectory is exactly the path of the original run, whatever the
  # algorithm, fwindow or line search rules. Assumes the default control
  # settings; a warning is given if the path does not end at res$Th.
  # The work grows with the square of the number of iterations, which is
  # fine for plotting.
  A_unrotated <- attr(res, "A_unrotated")
  if (is.null(A_unrotated) || is.null(res$Tinit))
    stop("The trajectory needs the 'A_unrotated' attribute and Tinit, ",
         "which objects from GPArotation versions before 2026 do not have.",
         call. = FALSE)
  engine <- if (res$orthogonal) GPForth else GPFoblq
  n      <- nrow(res$Table) - 1

  step_T <- function(k) {
    # rotation matrix after k steps (k >= 1); A_unrotated is already
    # normalized, so normalize = FALSE
    r <- withCallingHandlers(
      engine(A_unrotated, Tmat = res$Tinit, normalize = FALSE, eps = 0,
             maxit = k - 1, method = res$methodName,
             methodArgs = res$methodArgs, algorithm = res$algorithm,
             fwindow = res$fwindow),
      warning = function(w) {
        if (grepl("^Convergence not obtained", conditionMessage(w)))
          invokeRestart("muffleWarning")
      })
    r$Th
  }

  trajectory_history <- vector("list", n + 1)
  trajectory_history[[1]] <- res$Tinit
  for (k in seq_len(n)) trajectory_history[[k + 1]] <- step_T(k)

  # The last iterate is res$Th for a run that converged or stopped in the
  # line search (when maxit was reached, res$Th is one step further).
  ended <- isTRUE(res$convergence) || isTRUE(res$lineSearchFailed)
  if (ended && max(abs(trajectory_history[[n + 1]] - res$Th)) > 1e-8)
    warning("The reconstructed trajectory does not end at the rotation ",
            "matrix of the result (was a non-default control used?).",
            call. = FALSE)

  trajectory_history
}

##########################################################################
## Main Exported Function: Multi-Engine Benchmark Interface
##########################################################################
plot2fOrthComparison <- function(A, method = "quartimax", items = NULL,
                                 nang = 6000, maxit = 500, magnify = FALSE, 
                                 inset_pos = "auto", randomStart = FALSE, ...) {

  n <- nang
  if (!inherits(A, c("matrix", "array", "loadings", "factanal")))
    stop("'A' must be a matrix, loadings, or factanal object.", call. = FALSE)

  A_check <- if (inherits(A, "factanal")) unclass(A$loadings) else unclass(A)
  if (ncol(A_check) != 2)
    stop("This visualization strictly requires a 2-factor loading matrix.\n",
         "The landscape plot is only defined for 2-factor orthogonal rotations.", call. = FALSE)

  if (randomStart){
    if (inherits(A, "factanal")){
       A$loadings <- A$loadings %*% Random.Start(2)
    }
    else
    A <- A %*% Random.Start(2)
  }

  rot_fn  <- get(method, envir = asNamespace("GPArotation"))
  res.leg <- rot_fn(A, algorithm = "legacy", fwindow =  1, maxit = maxit, ...)
  res.bb  <- rot_fn(A, algorithm = "bb",     fwindow = 10, maxit = maxit, ...)
  res.cay <- rot_fn(A, algorithm = "cayley", fwindow = 10, maxit = maxit, ...)

  if (!res.leg$orthogonal)
    stop("This visualization requires an orthogonal rotation method.\n")

  # Establish a solid 2x3 column-by-column viewport matrix mapping
  layout_matrix <- matrix(1:6, nrow = 2, ncol = 3, byrow = FALSE)
  old_layout    <- layout(layout_matrix, heights = c(1.35, 1))
  
  old_par <- par(mar = c(3.8, 4.2, 2.5, 1.2), oma = c(1, 0, 3, 0), cex.axis = 0.9)
  on.exit({
    par(old_par)
    layout(1)
  })
  
  clean_method <- paste0(toupper(substring(method, 1, 1)), substring(method, 2))
  
  # The landscape: f as a function of the rotation angle theta. It depends
  # only on A and the criterion, so it is computed once for the three
  # algorithms.
  A_unrot <- attr(res.leg, "A_unrotated")
  vgQ_fn  <- get(paste("vgQ", sub("vgQ.", "", res.leg$methodName), sep = "."),
                 envir = asNamespace("GPArotation"))
  theta   <- seq(0, 2 * pi, length.out = n)
  f_land  <- numeric(n)
  for (i in seq_along(theta)) {
    Tmat      <- matrix(c( cos(theta[i]), sin(theta[i]),
                          -sin(theta[i]), cos(theta[i])), 2, 2)
    f_land[i] <- do.call(vgQ_fn, append(list(A_unrot %*% Tmat),
                                        res.leg$methodArgs))$f
  }
  min_idx <- which.min(f_land)

  # Path of one algorithm on the landscape: theta and f at every iteration
  get_path <- function(res) {
    traj <- .reconstruct_trajectory(res)
    list(theta = sapply(traj, function(Th) atan2(Th[2, 1], Th[1, 1]) %% (2 * pi)),
         f     = res$Table[seq_along(traj), "f"])
  }

  # Draw the landscape with the path of one algorithm; with xlim and ylim,
  # the zoomed inset (no axes and no legend)
  draw_landscape <- function(path, xlim = NULL, ylim = NULL, show_legend = TRUE) {
    is_inset <- !is.null(xlim)
    plot(theta, f_land,
         type  = "l", lwd   = 0.8, col   = "grey70", main  = "",
         xlab  = if(is_inset) "" else expression(theta ~ "(radians)"),
         ylab  = if(is_inset) "" else "f",
         xaxt  = "n", yaxt  = if(is_inset) "n" else "s",
         xlim  = xlim, ylim  = ylim,
         panel.first = if(is_inset) rect(-1000, -1000, 1000, 1000, col="white", border=NA) else NULL)
    if (!is_inset) {
      axis(1, at     = c(0, pi/2, pi, 3*pi/2, 2*pi),
              labels = c("0", expression(pi/2), expression(pi),
                         expression(3*pi/2), expression(2*pi)))
      text(theta[min_idx], f_land[min_idx],
           labels = paste0("min f = ", round(f_land[min_idx], 4)),
           pos    = 4, cex = 0.8)
    }
    abline(h = f_land[min_idx], col = "grey80", lty = 2)
    points(theta[min_idx], f_land[min_idx], col = "darkorange", pch = 17, cex = 1.5)

    theta_path <- path$theta
    f_path     <- path$f
    dx   <- diff(theta_path)
    dy   <- diff(f_path)
    dist <- sqrt(dx^2 + dy^2)
    # Set threshold to 1e-3 to suppress zero-length sub-pixel arrow warnings
    keep <- if (is_inset) dist > 1e-3 else dist > 1e-2
    if (any(keep)) {
      suppressWarnings(
        arrows(theta_path[-length(theta_path)][keep],
               f_path[-length(f_path)][keep],
               theta_path[-1][keep],
               f_path[-1][keep],
               length = 0.05, col = "steelblue", lwd = 1.2)
        )
    }
    points(theta_path, f_path, col = "steelblue", pch = 19, cex = 0.6)
    points(theta_path[1], f_path[1], col = "darkgreen", pch = 19, cex = 1.3)
    points(theta_path[length(theta_path)], f_path[length(f_path)], col = "tomato", pch = 19, cex = 1.3)
    if (show_legend) {
      legend("topright", bty = "n", cex = 0.75,
             legend  = c("Start", "Path", "End", "Global min"),
             col     = c("darkgreen", "steelblue", "tomato", "darkorange"),
             pch     = c(19, NA, 19, 17),
             lty     = c(NA, 1, NA, NA),
             lwd     = c(NA, 1.5, NA, NA))
    }
  }

  # Helper: Build bounds centered around the endgame destination coordinate
  calc_zoom <- function(traj) {
    final_t <- traj$theta[length(traj$theta)]
    final_f <- traj$f[length(traj$f)]
    n_tail  <- min(8, length(traj$f)) 
    n       <- length(traj$theta)
    
    x_span  <- min(max(abs(traj$theta[(n - n_tail + 1):n] - final_t)), 0.08)
    zoom_x  <- c(final_t - max(x_span * 1.5, 0.02), final_t + max(x_span * 1.5, 0.02))
    
    y_span  <- min(max(abs(traj$f[(n - n_tail + 1):n] - final_f)), 0.005)
    y_span  <- min(y_span, 0.005) 
    zoom_y  <- c(final_f - max(y_span/5, 1e-4), final_f + max(y_span * 1.5, 1e-3))
    
    list(x = zoom_x, y = zoom_y)
  }
  
  # Helper: Draw adaptive collision-avoiding overlay
  draw_inset <- function(traj_obj) {
    withCallingHandlers({
      old_plt <- par("plt")
      old_mar <- par("mar")
      u <- par("usr")
      w_usr <- u[2] - u[1]
      h_usr <- u[4] - u[3]
      
      # AUTOMATIC HEURISTIC: Kick box to upper left if trajectory crosses bottom-left
      current_pos <- inset_pos
      if (current_pos == "auto") {
        in_left_zone   <- (traj_obj$theta < (u[1] + w_usr * 0.25))
        in_bottom_zone <- (traj_obj$f < (u[3] + h_usr * 0.35))
        if (sum(in_left_zone & in_bottom_zone, na.rm = TRUE) > 1) {
          current_pos <- "topleft"
        } else {
          current_pos <- "bottomleft"
        }
      }
      
      # Map positions cleanly inside our panel slot frame
      inset_x1 <- old_plt[1] + (old_plt[2] - old_plt[1]) * 0.03
      inset_x2 <- old_plt[1] + (old_plt[2] - old_plt[1]) * 0.33
      
      if (current_pos == "topleft") {
        inset_y1 <- old_plt[3] + (old_plt[4] - old_plt[3]) * 0.55
        inset_y2 <- old_plt[3] + (old_plt[4] - old_plt[3]) * 0.90
      } else {
        inset_y1 <- old_plt[3] + (old_plt[4] - old_plt[3]) * 0.05
        inset_y2 <- old_plt[3] + (old_plt[4] - old_plt[3]) * 0.40
      }
      
      par(plt = c(inset_x1, inset_x2, inset_y1, inset_y2), new = TRUE)
      z_box <- calc_zoom(traj_obj)
      draw_landscape(traj_obj, show_legend = FALSE,
                     xlim = z_box$x, ylim = z_box$y)
      box(col = "gray40", lwd = 1.5)
      mtext("Endgame", side = 3, line = 0.1, cex = 0.7, font = 2)
      # Restore the margins, not only plt: a fixed plt would carry over to
      # the next (shorter) panel and cut off its axis label
      par(plt = old_plt)
      par(mar = old_mar)
    }, warning = function(w) {
      if (grepl("zero-length arrow", conditionMessage(w)))
        invokeRestart("muffleWarning")
    })
  }

  # One column per algorithm: the landscape with its path (and, with
  # magnify = TRUE, a zoomed inset of the end), and the factor migration
  # trajectory below it
  cols <- list(list(res = res.leg, title = "Legacy, fwindow: 1"),
               list(res = res.bb,  title = "Barzilai-Borwein, fwindow = 10"),
               list(res = res.cay, title = "Cayley, fwindow = 10"))
  for (cl in cols) {
    path <- suppressWarnings(get_path(cl$res))
    suppressWarnings(draw_landscape(path))
    title(main = cl$title, line = 0.8, cex.main = 1.0)
    if (magnify) suppressWarnings(draw_inset(path))
    plot(cl$res, "trajectory", items = items, main = "")
  }

  # -------------------------------------------------------------------------
  # CANVAS HEADER BANNER
  # -------------------------------------------------------------------------
  mtext(text = paste0("Rotation Landscapes and Migration Trajectories (", clean_method, " Rotation)"),
        side = 3, outer = TRUE, line = 0.8, cex = 1.2, font = 2)
  
  invisible(list(legacy = res.leg, bb = res.bb, cayley = res.cay))
}