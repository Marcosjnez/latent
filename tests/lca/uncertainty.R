library(latent)

set.seed(367)
n <- 400L
x <- rnorm(n)
f <- rbinom(n, 1, plogis(.8*x))
d <- data.frame(y1 = rnorm(n, 2*f-1, .55), y2 = rnorm(n, 1.3*f-.4, .65),
                x = x, z = rnorm(n, 1.2*f, .8))
items <- c("y1", "y2")
control <- list(cores = 1L, rstarts = 1L)

# The third stage uses the association between estimates from the first two.
set.seed(1001)
measurement <- lca(d, 2L, gaussian = items, penalties = FALSE, control = control, se = TRUE)
set.seed(1002)
distal <- lca(d, 2L, gaussian = items, outcomes = list(gaussian = "z"),
              model = measurement, adjustment = "none", penalties = FALSE,
              control = control, se = TRUE)
set.seed(1003)
structural <- lca(d, 2L, gaussian = c(items, "z"), covariates = "x",
                  model = distal, adjustment = "none", penalties = FALSE,
                  control = control, se = TRUE)

V <- measurement@uncertainty$vcov
for(fit in list(distal, structural)) {
  U <- fit@uncertainty
  stopifnot(identical(names(U), c("vcov", "se", "H", "B", "C")),
            is.null(fit@Optim$SE))
  previous <- rownames(U$C)
  current <- colnames(U$C)
  A <- V[previous, previous, drop = FALSE]
  derivative <- -solve(U$H, t(U$C))
  cross <- A %*% t(derivative)
  stage <- solve(U$H) + derivative %*% cross
  V <- rbind(cbind(A, cross), cbind(t(cross), stage))
  joint <- fit@modelInfo$inference$joint_vcov
  stopifnot(max(abs(cross)) > 1e-5,
            max(abs(U$B - crossprod(U$C, A %*% U$C))) < 1e-8,
            max(abs(joint - V[rownames(joint), colnames(joint)])) < 1e-8,
            max(abs(information(fit)$VCOV - stage)) < 1e-8,
            max(abs(diag(U$vcov) - U$se^2)) < 1e-8,
            max(abs(latInspect(fit, "vcov", sort = FALSE) - U$vcov)) < 1e-8,
            max(abs(ci(fit)$se - U$se)) < 1e-8)
}

# Verify the same chain when its earlier covariance was not requested at fit time.
set.seed(1001)
measurement <- lca(d, 2L, gaussian = items, penalties = FALSE, control = control)
set.seed(1002)
distal <- lca(d, 2L, gaussian = items, outcomes = list(gaussian = "z"),
              model = measurement, adjustment = "none", penalties = FALSE, control = control)
set.seed(1003)
later <- lca(d, 2L, gaussian = c(items, "z"), covariates = "x",
             model = distal, adjustment = "none", penalties = FALSE, control = control)
stopifnot(!length(later@uncertainty),
          isTRUE(all.equal(se(later)$vcov, structural@uncertainty$vcov, tolerance = 1e-8)))
