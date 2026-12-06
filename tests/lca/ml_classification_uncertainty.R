library(latent)

# With three binary indicators the two-class measurement model is saturated.
# Its first three moments give the measurement MLE directly.
items <- c("a", "b", "c")
d <- expand.grid(a = 0:1, b = 0:1, c = 0:1, x = 0:1)
Y <- as.matrix(d[items])
profile <- function(p) {
  apply(Y, 1L, function(y) prod(ifelse(y == 1, p, 1 - p)))
}
p <- ifelse(d$x == 0, .35, .70)
w <- round(2000 * ((1 - p) * profile(c(.12, .22, .28)) +
                     p * profile(c(.84, .72, .69))))

reference <- function(w, method, reverse = FALSE) {
  means <- colSums(Y * w) / sum(w)
  centered <- sweep(Y, 2L, means)
  S <- crossprod(centered, centered * w) / sum(w)
  third <- weighted.mean(apply(centered, 1L, prod), w)
  skew <- third / sqrt(S[1, 2] * S[1, 3] * S[2, 3])
  p <- (1 - skew / sqrt(4 + skew^2)) / 2
  gap <- sqrt(S[1, 2] * S[1, 3] * S[2, 3] / (p * (1 - p))) /
    c(S[2, 3], S[1, 3], S[1, 2])
  joint <- cbind((1 - p) * profile(means - p * gap),
                 p * profile(means + (1 - p) * gap))
  posterior <- joint / rowSums(joint)
  if(reverse) posterior <- posterior[, 2:1, drop = FALSE]
  assigned <- if(method == "prop") posterior else diag(2)[max.col(posterior), ]
  D <- crossprod(posterior, w * assigned) / colSums(w * posterior)

  # For a binary predictor each group has its own class prevalence.
  # Inverting its observed assignment rate gives the structural MLE.
  rates <- vapply(0:1, function(x) {
    keep <- d$x == x
    weighted.mean(assigned[keep, 2L], w[keep])
  }, numeric(1L))
  logits <- qlogis((rates - D[1L, 2L]) / (D[2L, 2L] - D[1L, 2L]))
  list(posterior = posterior, D = D, beta = c(logits[1L], diff(logits)))
}

# Each frequency represents that many independent people. Perturbing one
# frequency refits the entire model, including each proportional assignment.
refit_vcov <- function(estimates, w, step = .01) {
  influence <- vapply(seq_along(w), function(i) {
    more <- less <- w
    more[i] <- more[i] + step
    less[i] <- less[i] - step
    (estimates(more) - estimates(less)) / (2 * step)
  }, numeric(6L))
  influence <- sweep(influence, 1L, drop(influence %*% w) / sum(w))
  crossprod(t(influence) * sqrt(w))
}

fit_ml <- function(data, weights, method, se = TRUE,
                   multinomial = items, gaussian = NULL) {
  set.seed(if(is.null(gaussian)) 171L else 173L)
  lca(data, 2L, gaussian = gaussian, multinomial = multinomial, covariates = "x",
      weights = weights, classification = method, adjustment = "ml",
      control = list(cores = 1L, rstarts = 1L, eps = 1e-8), penalties = FALSE,
      se = se, verbose = FALSE)
}

fit_estimates <- function(fit) {
  c(fit@transformed_pars$beta[, 2L],
    t(fit@transformed_pars$states[1:2, , drop = FALSE]))
}

fit_covariance <- function(fit) {
  labels <- c(fit@modelInfo$trans$beta[, 2L],
              t(fit@modelInfo$trans$states[1:2, , drop = FALSE]))
  se(fit, parameters = list(selected = labels))$vcov[labels, labels]
}

check_covariance <- function(fit, V, tolerance) {
  observed <- fit_covariance(fit)
  # Standardize each entry so the small classification covariances also count.
  scale <- sqrt(diag(V))
  stopifnot(max(abs(observed - V) / outer(scale, scale)) < tolerance,
            max(abs(observed[, 3:4] + observed[, 5:6])) < 1e-10,
            identical(names(fit@uncertainty), c("vcov", "se", "H", "B", "C")),
            max(abs(diag(fit@uncertainty$vcov) - fit@uncertainty$se^2)) < 1e-10)
}

for(method in c("modal", "prop")) {
  fit <- fit_ml(d, w, method)
  posterior <- latInspect(fit@extra[[1L]], "posterior", sort = FALSE)
  reverse <- cor(posterior[, 2L], reference(w, method)$posterior[, 2L]) < 0
  estimates <- function(w) {
    ref <- reference(w, method, reverse)
    c(ref$beta, as.vector(ref$D))
  }
  stopifnot(max(abs(fit_estimates(fit) - estimates(w))) < 1e-6)
  V <- refit_vcov(estimates, w)
  check_covariance(fit, V, 1e-5)
  D <- reference(w, method, reverse)$D
  for(sorted in c(FALSE, TRUE)) {
    ids <- if(sorted) order(colSums(w * posterior), decreasing = TRUE) else 1:2
    labels <- as.vector(t(fit@modelInfo$trans$states[ids, ids, drop = FALSE]))
    cells <- as.vector(matrix(1:4, 2L)[ids, ids, drop = FALSE])
    Vd <- V[2L + cells, 2L + cells, drop = FALSE]
    correction <- latInspect(fit, "classification_error", sort = sorted)
    se_D <- latInspect(fit, "classification_error_se", sort = sorted)
    vcov_D <- latInspect(fit, "classification_error_vcov", sort = sorted)
    stopifnot(identical(dimnames(correction), list(paste0("Class", ids), paste0("Assigned", ids))),
              identical(dimnames(se_D), dimnames(correction)),
              identical(dimnames(vcov_D), list(labels, labels)),
              max(abs(correction - D[ids, ids])) < 1e-6,
              max(abs(as.vector(se_D)^2 - diag(Vd))) < 1e-8,
              max(abs(vcov_D - Vd)) < 1e-8)
  }
  deferred <- fit_ml(d, w, method, se = FALSE)
  stopifnot(!length(deferred@uncertainty),
            max(abs(fit_covariance(deferred) - fit_covariance(fit))) < 1e-9)

  # Frequency weighting must agree with fitting one row per person.
  expanded <- fit_ml(d[rep(seq_len(nrow(d)), w), ], NULL, method)
  stopifnot(max(abs(fit_estimates(expanded) - fit_estimates(fit))) < 1e-6)
  check_covariance(expanded, V, 1e-5)
}

# A subsequent ordinary stage fixes the structural regression and both
# classification logits while estimating a new distal outcome.
fd <- fit@dataList$data
late <- rbind(fd, fd)
late$z <- rep(0:1, each = nrow(fd))
p <- ifelse(fd$a == 0L, .3, .7)
assignment <- fit@modelInfo$ml_assignment
i <- assignment$person
j <- assignment$state
weights <- w[i] * posterior[cbind(i, j)]
last <- lca(late, 2L, multinomial = "states", covariates = "x",
            outcomes = list(multinomial = "z"), weights = c(weights * (1 - p), weights * p),
            model = fit, adjustment = "none", penalties = FALSE,
            control = list(cores = 1L, rstarts = 1L, free_beta = FALSE, eps = 1e-8),
            se = TRUE, verbose = FALSE)
U <- last@uncertainty
fixed <- rownames(U$C)
current <- colnames(U$C)
A <- fit@modelInfo$inference$joint_vcov[fixed, fixed]
cross <- -A %*% U$C %*% solve(U$H)
joint <- last@modelInfo$inference$joint_vcov
stopifnot(all(fit@modelInfo$trans$states[4L, ] %in% fixed),
          max(abs(joint[fixed, fixed] - A)) < 1e-10,
          max(abs(joint[fixed, current] - cross)) < 1e-10,
          max(abs(U$B - crossprod(U$C, A %*% U$C))) < 1e-10,
          max(abs(joint[current, current] - solve(U$H) + solve(U$H, t(U$C)) %*% cross)) < 1e-10)

# For Gaussian and mixed indicators, refits perturbing the frequency of each
# response exercise the local modal approximation. Choose points away from
# ties so each refit preserves the modal assignment. Also check the smooth
# proportional calculation in the mixed model.
for(mixed in c(FALSE, TRUE)) {
  g <- expand.grid(y = seq(-3, 3, by = .75), a = if(mixed) 0:1 else 0L, x = 0:1)
  prior <- ifelse(g$x == 0L, .35, .63)
  f1 <- dnorm(g$y, -.95, .85)
  f2 <- dnorm(g$y, .85, 1.10)
  if(mixed) {
    f1 <- f1 * dbinom(g$a, 1L, .25)
    f2 <- f2 * dbinom(g$a, 1L, .78)
  }
  counts <- pmax(1, round(650 * ((1 - prior) * f1 + prior * f2)))
  for(method in if(mixed) c("modal", "prop") else "modal") {
    run <- function(weights, se) {
      fit_ml(g, weights, method, se = se, gaussian = "y",
             multinomial = if(mixed) "a" else NULL)
    }
    fit <- run(counts, TRUE)
    posterior <- latInspect(fit@extra[[1L]], "posterior", sort = FALSE)
    estimates <- function(w) {
      other <- run(w, FALSE)
      post <- latInspect(other@extra[[1L]], "posterior", sort = FALSE)
      stopifnot(identical(max.col(post), max.col(posterior)))
      fit_estimates(other)
    }
    stopifnot(min(abs(posterior[, 2L] - .5)) > .1)
    V <- refit_vcov(estimates, counts, step = .05)
    check_covariance(fit, V, 2e-3)
  }
}
