library(latent)

set.seed(427)
n <- 540L
data <- data.frame(x = rnorm(n, mean = 0.6), z = rnorm(n),
                   group = rep(c("a", "b"), each = n/2))
F <- 0.6*data$x - 0.3*data$z + rnorm(n)
H <- 0.5*F + 0.4*data$z + rnorm(n)
items <- paste0("y", 1:6)
for(i in seq_along(items)) {
  factor_score <- if(i <= 3L) F else H
  data[[items[i]]] <- i/5 + factor_score + rnorm(n, sd = 0.8)
}
model <- 'F =~ y1 + y2 + y3
          H =~ y4 + y5 + y6
          H ~ F + 0*x + z
          F ~ x + z'
control <- list(eps = 1e-8, maxit = 1500L)

# Compare direct effects, their sampling covariance and the DWLS test statistic.
compare_dwls <- function(fit, ref) {
  stopifnot(fit@Optim$convergence, lavaan::lavInspect(ref, "converged"))
  direct <- latInspect(fit, "Gamma", sort = FALSE)
  loadings <- latInspect(fit, "lambda", sort = FALSE)
  reference <- lavaan::lavInspect(ref, "est", drop.list.single.group = FALSE)
  for(i in seq_along(direct)) {
    g <- direct[[i]]
    target <- reference[[i]]$gamma[rownames(g), colnames(g), drop = FALSE]
    # With std.lv = TRUE either sign identifies the same factor.
    L <- loadings[[i]]
    ref_L <- reference[[i]]$lambda[rownames(L), colnames(L), drop = FALSE]
    signs <- sign(colSums(L*ref_L))
    stopifnot(max(abs(g - signs*target)) < 1e-4)
  }
  stats <- getfit(fit, digits = 9L)
  ref_stats <- lavaan::fitMeasures(ref, c("chisq", "df"))
  stopifnot(abs(stats["chisq"] - ref_stats["chisq"]) < 1e-5,
            stats["dof"] == ref_stats["df"])
}

fit <- lcfa(data, model, estimator = "dwls", control = control)
ref <- lavaan::sem(model, data = data, estimator = "DWLS", ordered = FALSE, conditional.x = TRUE,
                   meanstructure = TRUE, se = "robust.sem.nt", test = "standard")
compare_dwls(fit, ref)
converted <- lcfa_to_lavaan(fit)
stopifnot(max(abs(lavaan::coef(converted) - lavaan::coef(ref))) < 1e-4,
          max(abs(lavaan::vcov(converted) - lavaan::vcov(ref))) < 1e-4)

# Joint sample moments give the same normal-theory fit for continuous indicators.
joint <- data[, c("z", rev(items), "x")]
summary_fit <- lcfa(model = model, estimator = "dwls", sample.cov = cov(joint),
                    sample.mean = colMeans(joint), sample.nobs = n, control = control)
compare_dwls(summary_fit, ref)
stopifnot(max(abs(fit@Optim$SE$VCOV - summary_fit@Optim$SE$VCOV)) < 1e-6)

robust_fit <- lcfa(data, model, estimator = "dwls", se = "robust", control = control)
robust_ref <- lavaan::sem(model, data = data, estimator = "DWLS", ordered = FALSE,
                          conditional.x = TRUE, se = "robust.sem", test = "standard")
compare_dwls(robust_fit, robust_ref)
stopifnot(max(abs(lavaan::vcov(lcfa_to_lavaan(robust_fit)) - lavaan::vcov(robust_ref))) < 1e-4)

# Ordered and binary indicators use probit slopes on the conditional response scale.
ordinal <- data
for(i in seq_along(items)) {
  cuts <- if(i == 1L) 0 else c(-0.2, 0.9)
  ordinal[[items[i]]] <- ordered(cut(data[[items[i]]], c(-Inf, cuts, Inf)))
}
for(positive in c(FALSE, TRUE)) {
  fit <- lcfa(ordinal, model, estimator = "dwls", ordered = TRUE, std.lv = TRUE,
              positive = positive, control = control)
  ref <- lavaan::sem(model, data = ordinal, estimator = "DWLS", ordered = items,
                     conditional.x = TRUE, std.lv = TRUE, se = "robust.sem",
                     parameterization = if(positive) "theta" else "delta",
                     test = "standard")
  compare_dwls(fit, ref)
  # The analytic gradient and Hessian include the response-scale transformation.
  point <- fit
  direction <- sin(seq_along(point@Optim$parameters))
  point@Optim$parameters <- point@Optim$parameters + 0.01*direction
  plus <- minus <- point
  step <- 1e-5
  plus@Optim$parameters <- point@Optim$parameters + step*direction
  minus@Optim$parameters <- point@Optim$parameters - step*direction
  dg <- (get_grad(plus)$g - get_grad(minus)$g)/(2*step)
  df <- (get_f(plus)$f - get_f(minus)$f)/(2*step)
  stopifnot(max(abs(dg - get_hess(point)$h %*% direction)) < 1e-5,
            abs(df - sum(get_grad(point)$g*direction)) < 1e-6)
}

# One predictor effect is shared across groups and a second is fixed to zero.
group_model <- 'F =~ y1 + y2 + y3
                F ~ c(a,a)*x + c(0,NA)*z'
group_fit <- lcfa(data, group_model, group = "group", estimator = "dwls", control = control)
group_ref <- lavaan::sem(group_model, data = data, group = "group", estimator = "DWLS",
                         ordered = FALSE, conditional.x = TRUE, meanstructure = TRUE,
                         se = "robust.sem.nt", test = "standard")
compare_dwls(group_fit, group_ref)

# Each continuous response uses its available cases; residual covariances use
# the subjects observed on both indicators. Missing predictors exclude the row.
incomplete <- data
incomplete$y1[seq(1L, n, by = 5L)] <- NA
incomplete$y2[seq(2L, n, by = 7L)] <- NA
incomplete$x[n] <- NA
missing_fit <- withCallingHandlers(
  lcfa(incomplete, model, estimator = "dwls", control = control),
  warning = function(w) {
    if(grepl("Excluded 1 observation", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
  })
observed <- missing_fit@dataList$dwls_x[[1L]]
ys <- incomplete[-n, items]
design <- cbind(1, as.matrix(incomplete[-n, c("x", "z")]))
errors <- as.matrix(ys)
for(j in seq_along(ys)) {
  keep <- !is.na(ys[[j]])
  ols <- lm.fit(design[keep, ], ys[[j]][keep])
  errors[keep, j] <- ols$residuals
  stopifnot(max(abs(observed$slopes[j, ] - ols$coefficients[-1L])) < 1e-10)
}
keep <- complete.cases(errors[, 1:2])
S12 <- sum(errors[keep, 1L]*errors[keep, 2L])/(sum(keep)-1L)
stopifnot(missing_fit@Optim$convergence, missing_fit@dataList$nobs[[1L]] == n-1L,
          abs(observed$cov[1L, 2L] - S12) < 1e-10,
          all(is.finite(missing_fit@Optim$SE$se)))

ordinal$y1[seq(3L, n, by = 11L)] <- NA
ordinal$y2[seq(2L, n, by = 9L)] <- NA
partial_fit <- lcfa(ordinal, group_model, group = "group", ordered = TRUE,
                    estimator = "dwls", control = control)
partial_ref <- lavaan::sem(group_model, data = ordinal, group = "group", ordered = items[1:3],
                           estimator = "DWLS", conditional.x = TRUE, missing = "pairwise",
                           se = "robust.sem", test = "standard")
compare_dwls(partial_fit, partial_ref)

# Equal thresholds and loadings identify two free response scales in group b.
for(positive in c(FALSE, TRUE)) {
  equality <- c("thresholds", "loadings")
  fit <- lcfa(ordinal, group_model, group = "group", group.equal = equality,
              ordered = TRUE, std.lv = TRUE, positive = positive,
              estimator = "dwls", control = control)
  ref <- lavaan::sem(group_model, data = ordinal, group = "group", group.equal = equality,
                     ordered = items[1:3], std.lv = TRUE, conditional.x = TRUE,
                     parameterization = if(positive) "theta" else "delta",
                     estimator = "DWLS", missing = "pairwise", se = "robust.sem", test = "standard")
  compare_dwls(fit, ref)
  if(!positive) {
    tab <- lavaan::parTable(ref)
    rows <- which(tab$group == 2L & tab$op == "~*~" & tab$free > 0L)
    converted <- lavaan::parTable(lcfa_to_lavaan(fit))
    stopifnot(length(rows) == 2L,
              max(abs(fit@Optim$SE$se[tab$plabel[rows]] - tab$se[rows])) < 1e-4,
              max(abs(converted$est[rows] - tab$est[rows])) < 1e-4,
              max(abs(converted$se[rows] - tab$se[rows])) < 1e-4)
  }
}
