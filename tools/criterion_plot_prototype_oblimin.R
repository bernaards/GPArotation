## Prototype (Dec 2026) for a criterion plot, 2 factors: oblimin on Harman8.
## Not part of the package; see TODO.md and criterion_plot_prototype.R.

library(GPArotation)
data("Harman", package = "GPArotation")
A <- unclass(Harman8); p <- nrow(A)
Tm <- function(t1, t2) cbind(c(cos(t1), sin(t1)), c(cos(t2), sin(t2)))
Lp <- function(t1, t2) A %*% t(solve(Tm(t1, t2)))           # pattern loadings
fi <- function(t1, t2) { L <- Lp(t1, t2); 0.5 * L[,1]^2 * L[,2]^2 }   # oblimin gamma = 0, per item
ftot <- function(t1, t2) sum(fi(t1, t2))
r <- oblimin(Harman8)
L0 <- unclass(r$loadings)
cat("check vgQ.oblimin:", GPArotation:::vgQ.oblimin(L0)$f, " ours:", 0.5*sum(L0[,1]^2*L0[,2]^2), "\n")
## final axes: rebuild Th from the trajectory (unsorted, as returned)
tr <- GPArotation:::.reconstruct_trajectory(r)
ang <- t(sapply(tr, function(Ti) atan2(Ti[2,], Ti[1,])))
ang <- apply(ang, 2, function(a) { a2 <- a; for (k in 2:length(a)) { while (a2[k]-a2[k-1] > pi) a2[k] <- a2[k]-2*pi; while (a2[k]-a2[k-1] < -pi) a2[k] <- a2[k]+2*pi }; a2 })
s1 <- ang[nrow(ang),1]; s2 <- ang[nrow(ang),2]
cat("start deg", ang[1,]*180/pi, " solution deg", s1*180/pi, s2*180/pi, " f", ftot(s1, s2), " table f", r$Table[nrow(r$Table),"f"], " phi", cos(s2-s1), r$Phi[1,2], "\n")
cols <- hcl.colors(p, "Dark 3")
png("criterion_oblimin.png", width = 1900, height = 650, res = 130)
layout(matrix(1:3, 1), widths = c(1, 1.15, 1.25)); par(mar = c(4.2, 4.2, 3, 1))
## Panel 1: items fixed (unrotated space), start and final axes, contours of item reward at the final axes
Tf <- Tm(s1, s2); Ti <- solve(Tf)
g <- seq(-1.1, 1.1, length.out = 221)
z <- outer(g, g, function(x, y) { l1 <- Ti[1,1]*x + Ti[1,2]*y; l2 <- Ti[2,1]*x + Ti[2,2]*y; (l1*l2)^2 })
plot(NULL, xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1), asp = 1, xlab = "", ylab = "", axes = FALSE,
     main = "1. Items fixed, factor axes at the solution")
contour(g, g, sqrt(z), levels = c(.02,.05,.1,.2,.3,.45), add = TRUE, col = "grey75", drawlabels = FALSE)
for (j in 1:2) { arrows(0, 0, cos(ang[1,j]), sin(ang[1,j]), lty = 2, col = "grey40", length = .06)
                 arrows(0, 0, cos(c(s1,s2)[j]), sin(c(s1,s2)[j]), lwd = 2.5, col = c("firebrick","darkorange3")[j], length = .09)
                 text(1.12*cos(c(s1,s2)[j]), 1.12*sin(c(s1,s2)[j]), paste0("F", j), col = c("firebrick","darkorange3")[j], font = 2) }
points(A[,1], A[,2], pch = 19, col = cols); text(A[,1], A[,2], 1:p, pos = 4, cex = 0.8)
legend("bottomleft", c("start axes", sprintf("final axes (phi = %.2f)", cos(s2-s1)), "item reward contours"),
       lty = c(2, 1, 1), lwd = c(1, 2.5, 1), col = c("grey40", "firebrick", "grey75"), bty = "n", cex = 0.8)
## Panel 2: f over the two axis angles, with the path
t1 <- seq(s1 - 1.3, s1 + 1.3, length.out = 181); t2 <- seq(s2 - 1.3, s2 + 1.3, length.out = 181)
F <- outer(t1, t2, Vectorize(function(a, b) if (abs(sin(b - a)) < 0.05) NA else ftot(a, b)))
deg <- 180/pi
image(t1*deg, t2*deg, log10(F), col = hcl.colors(60, "YlGnBu", rev = TRUE), xlab = expression(theta[1]~"(axis F1, degrees)"),
      ylab = expression(theta[2]~"(axis F2, degrees)"), main = "2. Criterion over the two axis angles (log10 f)")
contour(t1*deg, t2*deg, log10(F), add = TRUE, col = "grey30", nlevels = 12, drawlabels = FALSE, lwd = .6)
abline(0, 1, lty = 3, col = "grey40")
lines(ang[,1]*deg, ang[,2]*deg, col = "red", lwd = 1.5); points(ang[,1]*deg, ang[,2]*deg, pch = 19, cex = .5, col = "red")
points(ang[1,1]*deg, ang[1,2]*deg, pch = 19, col = "darkgreen", cex = 1.3); points(s1*deg, s2*deg, pch = 17, col = "black", cex = 1.4)
legend("topleft", c("BB path", "start", "solution", "axes coincide"), col = c("red", "darkgreen", "black", "grey40"),
       lty = c(1, NA, NA, 3), pch = c(NA, 19, 17, NA), bty = "n", cex = .8, bg = "white")
## Panel 3: pull of each item on each axis, at the start and at the solution
h <- 1e-6
pull <- function(a, b) rbind(th1 = (fi(a+h, b) - fi(a-h, b))/(2*h), th2 = (fi(a, b+h) - fi(a, b-h))/(2*h))
Ps <- pull(ang[1,1], ang[1,2]); Pf <- pull(s1, s2)
M <- rbind(Ps, Pf)
barplot(M, beside = TRUE, names.arg = 1:p, col = as.vector(rbind(cols, adjustcolor(cols, .45), cols, adjustcolor(cols, .45))),
        density = rep(c(25, 25, NA, NA), p), xlab = "item", ylab = "pull", main = "3. Pull of each item on axis F1 and F2")
abline(h = 0)
legend("topright", c(sprintf("start, F1 / F2 (sums %.2f, %.2f)", sum(Ps[1,]), sum(Ps[2,])),
                     sprintf("solution, F1 / F2 (sums %.0e, %.0e)", sum(Pf[1,]), sum(Pf[2,]))),
       fill = "grey40", density = c(25, NA), bty = "n", cex = .8)
dev.off()
