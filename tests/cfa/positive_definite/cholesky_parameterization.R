library(latent)

# Tell Positron about the dataset supplied by latent.
if(FALSE) HolzingerSwineford1939 <- NULL

model <- 'visual  =~ x1 + x2 + x3
          textual =~ x4 + x5 + x6
          speed   =~ x7 + x8 + x9
          x1 ~~ x4
          x1 ~~ x7
          x2 ~~ 0.8*x2
          textual ~~ 0*speed'

set.seed(2026)
fit <- lcfa(data = HolzingerSwineford1939, model = model,
            std.lv = TRUE, meanstructure = FALSE, positive = TRUE,
            penalties = TRUE, se = TRUE,
            control = list(opt = "lbfgs", rstarts = 1L, eps = 1e-7))

theta <- fit@transformed_pars$theta
psi <- fit@transformed_pars$psi
param <- fit@modelInfo$param
transforms <- vapply(fit@modelInfo$control_transform, "[[", "", "transform")

# Eight free residual variances, two residual covariances and two correlations.
stopifnot(fit@Optim$convergence,
          length(param$xtheta) == 10L, length(param$xpsi) == 2L,
          fit@modelInfo$nparam == 21L, fit@modelInfo$dof == 24L,
          sum(transforms == "LLt") == 2L, !any(transforms == "crossprod"),
          all(diag(chol(theta)) > 0), all(diag(chol(psi)) > 0),
          theta["x2", "x2"] == 0.8, all(diag(psi) == 1),
          theta["x4", "x7"] == 0, psi["textual", "speed"] == 0)

# x4 and x7 both covary with x1. The factor must complete their fixed zero.
L <- t(chol(theta))
stopifnot(abs(L["x7", "x4"]) > 1e-5)

components <- latInspect(fit, "fit.components")
logdet <- Filter(function(x) x$estimator == "logdetR", components)
penalty <- sum(vapply(logdet, function(x) x$fit[["penalty"]], numeric(1L)))
expected <- -0.001 * (log(det(cov2cor(theta))) + log(det(cov2cor(psi))))
stopifnot(length(logdet) == 2L, abs(penalty - expected) < 1e-12)

# Check derivatives of the penalized objective away from the optimum.
direction <- sin(seq_along(fit@Optim$parameters))
fit@Optim$parameters <- fit@Optim$parameters + 0.05 * direction
plus <- minus <- fit
step <- 1e-5
plus@Optim$parameters <- fit@Optim$parameters + step * direction
minus@Optim$parameters <- fit@Optim$parameters - step * direction
g <- (latent:::get_f(plus)$f - latent:::get_f(minus)$f) / (2 * step)
H <- (latent:::get_grad(plus)$g - latent:::get_grad(minus)$g) / (2 * step)
stopifnot(abs(g - sum(latent:::get_grad(fit)$g * direction)) < 1e-6,
          max(abs(H - latent:::get_hess(fit)$h %*% direction)) < 1e-5)

# Residual variances with a common label also agree across groups.
tied_model <- 'F =~ x1 + x2 + x3 + x4
               x1 ~~ c(v, v)*x1
               x2 ~~ c(v, v)*x2
               x1 ~~ x3'
set.seed(2026)
tied <- lcfa(data = HolzingerSwineford1939, model = tied_model,
             group = "school", std.lv = TRUE, positive = TRUE,
             penalties = TRUE, se = FALSE, control = list(rstarts = 1L))
residuals <- tied@transformed_pars[c("theta.Pasteur", "theta.Grant-White")]
variances <- unlist(lapply(residuals, function(x) diag(x)[1:2]))
stopifnot(tied@Optim$convergence, diff(range(variances)) < 1e-12)

# Relative to the unrotated EFA, an oblique rotation preserves the implied
# covariance and adds a dense factor transformation for the rotated psi.
set.seed(2026)
efa <- lefa(data = HolzingerSwineford1939[, paste0("x", 1:9)],
            nfactors = 3L, positive = TRUE, se = FALSE,
            control.efa = list(rstarts = 1L),
            control.rotation = list(rstarts = 10L))
unrotated <- efa@extra$efa
transforms <- vapply(unrotated@modelInfo$control_transform, "[[", "", "transform")
rotation <- vapply(efa@modelInfo$control_transform, "[[", "", "transform")
before <- unrotated@transformed_pars
after <- efa@transformed_pars
stopifnot(length(unrotated@modelInfo$param$xtheta) == 9L,
          "LLt" %in% transforms, !any(transforms == "crossprod"),
          sum(rotation == "crossprod") == 1L,
          max(abs(before$lambda %*% before$psi %*% t(before$lambda) -
                     after$lambda_rotated %*% after$psi_rotated %*%
                     t(after$lambda_rotated))) < 1e-7)

# Standardized Pearson, Yule and polychoric DWLS compare correlations on
# their respective sample scales. Their implied diagonal is fixed.
items <- HolzingerSwineford1939[, paste0("x", 1:9)]
items[] <- lapply(items, function(x) {
  breaks <- quantile(x, c(0, 1/3, 2/3, 1))
  as.integer(cut(x, breaks = breaks, include.lowest = TRUE))
})
ordinal_model <- 'visual  =~ x1 + x2 + x3
                  textual =~ x4 + x5 + x6
                  speed   =~ x7 + x8 + x9
                  x1 ~~ x4'
for(ordered in list(FALSE, "yule", TRUE)) {
  set.seed(2026)
  ordinal <- lcfa(data = items, model = ordinal_model, ordered = ordered,
                  estimator = "dwls", positive = TRUE, penalties = TRUE,
                  std.lv = TRUE, std.ov = TRUE, meanstructure = TRUE, se = FALSE,
                  control = list(opt = "lbfgs", rstarts = 1L))
  est <- ordinal@transformed_pars
  variances <- if(isFALSE(ordered)) diag(est$S) else rep(1, ncol(items))
  expected <- cov2cor(est$response_cov) * sqrt(outer(variances, variances))
  stopifnot(ordinal@Optim$convergence, all(diag(est$model) == variances),
            max(abs(est$model - expected)) < 1e-12,
            all(diag(est$theta) == 1),
            qr(latent:::get_hess(ordinal)$h)$rank == length(ordinal@Optim$parameters))
}
