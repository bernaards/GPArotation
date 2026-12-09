##########################################################################
## Factor axes plot: items fixed, factor axes move
##########################################################################
## Drawn in the space of the unrotated loadings A. Item i is the fixed
## point A[i, ]; at iteration k the factor axes are the columns of T_k.
## With 2 factors the plot is exact. With more factors, items and axes are
## projected onto the plane of the final axes factors[1] and factors[2].

plot_axes <- function(res, factors = c(1, 2), items = NULL, main = NULL,
                      every = NULL, structure = NULL) {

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

  # Items at their unrotated loadings: A = L T' for both orthogonal and
  # oblique rotation. attr(res, "A_unrotated") is Kaiser-normalized when
  # normalize = TRUE, but the rotation matrices are the same.
  A <- unclass(res$loadings) %*% t(res$Th)
  p <- nrow(A)
  k <- ncol(A)
  n <- length(trajectory_data)
  if (is.null(items)) items <- 1:p

  if (length(factors) != 2 || factors[1] == factors[2] ||
      any(factors < 1) || any(factors > k))
    stop("factors must be two different factor numbers between 1 and ", k,
         call. = FALSE)
  if (!is.null(every) && (length(every) != 1 || every < 0))
    stop("every must be a single non-negative number", call. = FALSE)
  if (!is.null(structure) && any(!structure %in% 1:p))
    stop("structure must contain item numbers between 1 and ", p,
         call. = FALSE)

  f1 <- factors[1]
  f2 <- factors[2]
  T_final <- trajectory_data[[n]]

  # Plotting plane: the original coordinates for 2 factors, otherwise
  # an orthonormal basis of the plane of the final axes f1 and f2
  if (k == 2 && f1 == 1 && f2 == 2) {
    Q <- diag(2)
  } else {
    q1 <- T_final[, f1]
    q2 <- T_final[, f2] - sum(T_final[, f2] * q1) * q1
    Q  <- cbind(q1, q2 / sqrt(sum(q2^2)))
  }
  P <- A %*% Q

  phi   <- if (res$orthogonal) 0 else sum(T_final[, f1] * T_final[, f2])
  angle <- acos(max(-1, min(1, phi))) * 180 / pi

  # Draw the start and about 8 intermediate steps by default
  if (is.null(every)) every <- max(1, ceiling((n - 1) / 8))
  steps <- if (every > 0) unique(c(1, seq(1, n - 1, by = every))) else 1

  if (is.null(main)) {
    main_title <- paste("Factor Axes:", res$method)
  } else {
    main_title <- main  # "" suppresses title, any string overrides
  }

  plot(NULL, xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1), asp = 1,
       xlab = "", ylab = "", axes = FALSE, main = main_title)
  circ <- seq(0, 2 * pi, length.out = 100)
  lines(cos(circ), sin(circ), col = "gray90")

  # Starting axes (dashed) and intermediate axes, light to dark
  shade <- colorRampPalette(c("gray80", "steelblue4"))(max(2, n))
  for (s in steps) {
    for (j in c(f1, f2)) {
      v <- crossprod(Q, trajectory_data[[s]][, j])
      arrows(0, 0, v[1], v[2], length = 0.05, col = shade[s],
             lty = if (s == 1) 2 else 1)
    }
  }

  # Structure coefficients: perpendicular projections onto the final axes
  S <- A %*% T_final
  for (i in structure) {
    for (j in c(f1, f2)) {
      u <- crossprod(Q, T_final[, j])
      segments(P[i, 1], P[i, 2], S[i, j] * u[1], S[i, j] * u[2],
               lty = 3, col = "gray30")
      points(S[i, j] * u[1], S[i, j] * u[2], pch = 3, cex = 0.7)
    }
  }

  # Final axes
  ax_col <- c("firebrick", "darkorange3")
  for (m in 1:2) {
    v <- crossprod(Q, T_final[, factors[m]])
    arrows(0, 0, v[1], v[2], length = 0.09, lwd = 2.5, col = ax_col[m])
    text(1.13 * v[1], 1.13 * v[2], paste0("F", factors[m]),
         col = ax_col[m], font = 2)
  }

  points(P[items, 1], P[items, 2], col = "black", pch = 16, cex = 0.8)
  text(P[items, 1], P[items, 2], labels = items, pos = 3, cex = 0.7)

  # Legend text for the iterations at which the axes are drawn
  every_txt <- if (every == 0) "start and final" else if (every == 1)
    "every iter" else {
    suffix <- if (every %% 100 %in% 11:13) "th" else
      switch(as.character(every %% 10), "1" = "st", "2" = "nd", "3" = "rd", "th")
    paste0("every ", every, suffix, " iter")
  }
  stats_text <- paste0(
    "Algorithm: ", res$algorithm, "\n",
    "fwindow: ", res$fwindow, "\n",
    "Iterations: ", n - 1, "\n",
    sprintf("phi%d%d: %.2f (%.1f deg)", f1, f2, phi, angle), "\n",
    "Axes: ", every_txt
  )
  legend("topleft", legend = stats_text, bty = "n", cex = 0.8,
         adj = c(0, 0.5), inset = c(0, -0.05))

  invisible(list(phi = phi, angle = angle, structure = S[, factors]))
}
