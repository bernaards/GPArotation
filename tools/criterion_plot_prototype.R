## Prototype (Dec 2026) for a criterion plot, 2 factors, orthogonal: how
## quartimax is computed for Harman8. Panels: (1) items in the factor plane at
## the solution with contours of the item reward, (2) f(theta) as the sum of
## the item contributions, (3) the pull of each item, d f_i / d theta, at the
## start and at the solution. Not part of the package; see TODO.md.

library(GPArotation)
data("Harman", package = "GPArotation")
A <- unclass(Harman8)
p <- nrow(A); nm <- rownames(A)
rot <- function(th) matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2, 2)
fi  <- function(th) { L <- A %*% rot(th); -0.25 * rowSums(L^4) }          # per item
di  <- function(th) { L <- A %*% rot(th); -L[,1]*L[,2]*(L[,1]^2 - L[,2]^2) } # d f_i / d theta
theta <- seq(0, pi/2, length.out = 721)
Fi <- t(sapply(theta, fi)); ftot <- rowSums(Fi)
ths <- theta[which.min(ftot)]
r <- quartimax(Harman8)              # check against GPArotation
cat("min f grid", min(ftot), " GPArotation f", r$Table[nrow(r$Table), "f"], " theta*", ths, "\n")

cols <- hcl.colors(p, "Dark 3")
png("criterion_proto.png", width = 1800, height = 620, res = 130)
layout(matrix(1:3, 1), widths = c(1, 1.25, 1.15))
par(mar = c(4.2, 4.2, 3, 1))

## Panel 1: factor plane at the solution, contours of the item reward l1^4 + l2^4
L <- A %*% rot(ths)
g <- seq(-1, 1, length.out = 201)
z <- outer(g, g, function(x, y) x^4 + y^4)
plot(NULL, xlim = c(-1, 1), ylim = c(-1, 1), asp = 1, xlab = "Factor 1", ylab = "Factor 2",
     main = "1. Items at the quartimax solution")
contour(g, g, z, levels = c(.05, .1, .2, .3, .4, .5), add = TRUE, col = "grey75", drawlabels = FALSE)
abline(h = 0, v = 0, col = "grey60")
L0 <- A
points(L0[,1], L0[,2], pch = 1, col = cols, cex = 0.9)
arrows(L0[,1], L0[,2], L[,1], L[,2], length = 0.05, col = adjustcolor(cols, .6))
points(L[,1], L[,2], pch = 19, col = cols)
text(L[,1], L[,2], 1:p, pos = 4, cex = 0.8)
legend("bottomleft", c("unrotated", "rotated", expression(lambda[1]^4+lambda[2]^4~"contours")),
       pch = c(1, 19, NA), lty = c(NA, NA, 1), col = c("grey30", "grey30", "grey75"), bty = "n", cex = 0.8)

## Panel 2: f(theta) as the sum of the item contributions (stacked)
deg <- theta * 180/pi
cum <- t(apply(Fi, 1, cumsum))
plot(NULL, xlim = range(deg), ylim = c(min(ftot), 0), xlab = expression(theta~"(degrees)"),
     ylab = "f (quartimax)", main = "2. Criterion = sum of item contributions")
lower <- rep(0, length(theta))
for (i in 1:p) { up <- cum[, i]; polygon(c(deg, rev(deg)), c(lower, rev(up)), col = adjustcolor(cols[i], .55), border = NA); lower <- up }
lines(deg, ftot, lwd = 2)
abline(v = ths * 180/pi, lty = 2)
text(ths * 180/pi, min(ftot), "minimum", pos = 4, cex = 0.8)

## Panel 3: pull of each item (df_i/dtheta) at the start and at the solution
D <- rbind(start = di(0), solution = di(ths))
bp <- barplot(D, beside = TRUE, col = rep(cols, each = 2), density = c(25, NA), names.arg = 1:p,
        main = "3. Pull of each item on the rotation", xlab = "item", ylab = expression(partialdiff*f[i]/partialdiff*theta))
abline(h = 0)
legend("topright", c(sprintf("start (sum %.3f)", sum(D[1,])), sprintf("solution (sum %.1e)", sum(D[2,]))),
       fill = "grey40", density = c(25, NA), bty = "n", cex = 0.8)
dev.off()
