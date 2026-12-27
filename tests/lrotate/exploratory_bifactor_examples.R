library(latent)
library(GPArotation)

# Compare rotated loadings and factor correlations after matching columns and signs.
rotation_differences <- function(fit, lambda, phi) {
  L <- fit@transformed_pars$lambda_rotated
  P <- fit@transformed_pars$psi_rotated
  congruence <- psych::factor.congruence(L, lambda, digits = 10)
  index <- max.col(abs(congruence), ties.method = "first")
  stopifnot(!anyDuplicated(index))
  signs <- sign(congruence[cbind(seq_along(index), index)])
  errors <- c(loadings = max(abs(L - sweep(lambda[, index, drop = FALSE], 2, signs, "*"))),
              correlations = max(abs(P - phi[index, index, drop = FALSE]*outer(signs, signs))))
  stopifnot(max(errors) < 2e-4)
  errors
}

set.seed(2026)
ulambda <- latent:::rorth(9, 4)

# Bi-geomin:

rot <- bigeominQ(ulambda, delta = 0.01, randomStarts = 10L)
fit <- lrotate(lambda = ulambda, projection = "oblq",
               rotation = list(geomin = list(factors = 2:4, epsilon = 0.01)),
               control = list(rstarts = 10L))
fit@Optim$iterations
fit@Optim$f
rotation_differences(fit, rot$loadings, rot$Phi)

# Bi-quartimin:

rot <- bifactorQ(ulambda, randomStarts = 10L)
fit <- lrotate(lambda = ulambda, projection = "oblq",
               rotation = list(oblimin = list(factors = 2:4)),
               control = list(rstarts = 10L))
fit@Optim$iterations
fit@Optim$f
rotation_differences(fit, rot$loadings, rot$Phi)

# Partially oblique rotation with bifactor

set.seed(2026)

# Simulate data:
nfactors <- 3L
nitems <- 12
sim <- simfactor(nfactors = 3, nitems = nitems/nfactors,
                 correlations = 0.40, crossloadings = 0.30)
scores <- MASS::mvrnorm(1e3, rep(0, nrow(sim$R)), Sigma = sim$R)
s <- cor(scores)

estimator <- "uls"
rotation <- "oblimin"
projection <- "poblq"
# Fit efa with bifactor:
fit_b <- bifactor::efast(s, nfactors = nfactors, estimator = estimator,
                         rotation = rotation, projection = projection,
                         oblq_factors = 2L,
                         gamma = 0, random_starts = 10L, cores = 1L)
lambda <- fit_b$efa$lambda
rownames(lambda) <- paste0("X", seq_len(nitems))
colnames(lambda) <- paste0("F", seq_len(nfactors))

set.seed(2028)
fit <- lrotate(lambda = lambda, rotation = rotation, projection = projection,
               oblique = 2L, gamma = 0,
               do.fit = TRUE, control = list(opt = "newton", rstarts = 100L))
c(latent = fit@Optim$f, bifactor = fit_b$rotation$f)
rotation_differences(fit, fit_b$rotation$lambda, fit_b$rotation$phi)
fit@Optim$iterations
fit@Optim$convergence
fit@Optim$ng
fit@Optim$elapsed
