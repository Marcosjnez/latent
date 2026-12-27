library(latent)

# Enumerate paths using the covariate at departure. Each trajectory has
# different predictor values at consecutive visits.
d <- data.frame(id = rep(1:2, c(4, 3)), time = c(1, 2, 4, 9, 1, 3, 5),
                y = c(1, .2, -.7, 1.3, -1, -.8, 1.2),
                x = c(-1, 1, 2, -3, 3, 2, -2))
initial <- c(.7, .3)
means <- c(-1, 1)
sds <- c(.7, .65)
intercepts <- c(-.8, 1)
slopes <- c(1.2, -1.7)
nll <- function(weights) {
  ll <- vapply(split(d, d$id), function(person) {
    n <- nrow(person)
    paths <- expand.grid(rep(list(1:2), n))
    probability <- apply(paths, 1L, function(z) {
      from <- z[-n]
      to <- z[-1L]
      p2 <- plogis(intercepts[from] + slopes[from] * person$x[-n])
      initial[z[1L]] * prod(dnorm(person$y, means[z], sds[z])) *
        prod(ifelse(to == 2L, p2, 1 - p2))
    })
    log(sum(probability))
  }, numeric(1L))
  -sum(ll * weights)
}

if(requireNamespace("depmixS4", quietly = TRUE)) {
  reference <- depmixS4::depmix(y ~ 1, data = d, ntimes = c(4, 3), nstates = 2L,
                                transition = ~ x, family = gaussian())
  reference <- depmixS4::setpars(reference,
    c(initial, 0, intercepts[1L], 0, slopes[1L], 0, intercepts[2L], 0, slopes[2L],
      means[1L], sds[1L], means[2L], sds[2L]))
  stopifnot(abs(nll(c(1, 1)) + as.numeric(depmixS4::logLik(reference))) < 1e-10)
}

# Add an independent singleton and unequal trajectory weights. Its emission
# and initial probabilities contribute, and there is no transition from it.
d <- rbind(d, data.frame(id = 3, time = 3, y = 0, x = NA_real_))
weights <- c(2, 3, .5)
fit <- lca(d, nclasses = 2L, gaussian = "y", time = "time", id = "id",
           transition = ~ x, weights = weights, penalties = FALSE, do.fit = FALSE,
           control = list(rstarts = 1L, cores = 1L))
info <- fit@modelInfo
pars <- setNames(info$control_optimizer$parameters[[1L]], info$parameters_labels)
pars[info$param$beta[1L, 2L]] <- log(initial[2L]/initial[1L])
pars[info$param$y["mean", ]] <- means
pars[info$param$y["log(var)", ]] <- log(sds^2)
pars[info$param$transition_beta[2L, , "(Intercept)"]] <- intercepts
pars[info$param$transition_beta[2L, , "x"]] <- slopes
fit@Optim <- list(parameters = pars, transparameters = info$control_optimizer$transparameters[[1L]])
stopifnot(abs(as.numeric(latent:::get_f(fit)$f) - nll(weights)) < 1e-10)

# Differentiate the observed loss numerically in each free coordinate. The
# full Hessian includes emission, initial, and transition cross-derivatives.
gradient <- latent:::get_grad(fit)$g
H <- latent:::get_hess(fit)$h
step <- 1e-5
for(j in seq_along(pars)) {
  plus <- minus <- fit
  plus@Optim$parameters[j] <- pars[j] + step
  minus@Optim$parameters[j] <- pars[j] - step
  g <- (latent:::get_f(plus)$f - latent:::get_f(minus)$f)/(2 * step)
  dg <- (latent:::get_grad(plus)$g - latent:::get_grad(minus)$g)/(2 * step)
  stopifnot(abs(g - gradient[j]) < 1e-6, max(abs(as.vector(dg) - H[, j])) < 1e-5)
}
