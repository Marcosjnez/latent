library(latent)

data <- lavaan::HolzingerSwineford1939
data$age <- data$ageyr + data$agemo/12 - 13
data$sex0 <- data$sex - 1
items <- paste0("x", 1:6)
model <- 'visual =~ x1 + x2 + x3
          textual =~ x4 + x5 + x6
          visual ~ age + sex0
          textual ~ visual + age'
control <- list(eps = 1e-8, maxit = 1500L)

check_uls <- function(fit, ref, estimator) {
  stopifnot(fit@Optim$convergence,
            fit@modelInfo$control_estimator[[1L]]$estimator == estimator,
            all(fit@dataList$dwls_x[[1L]]$weights == 1))
  obs <- lavaan::lavInspect(ref, "wls.obs")
  implied <- lavaan::lavInspect(ref, "wls.est")
  # Every distinct moment contributes once, including each correlation.
  chisq <- (lavaan::lavInspect(ref, "nobs")-1)*sum((obs-implied)^2)
  stats <- getfit(fit, digits = 10L)
  stopifnot(abs(stats["chisq"] - chisq) < 1e-5,
            stats["dof"] == lavaan::fitMeasures(ref, "df"))
  target <- lavaan::lavInspect(ref, "est")
  L <- latInspect(fit, "lambda", sort = FALSE)[[1L]]
  signs <- sign(colSums(L*target$lambda[rownames(L), colnames(L)]))
  Gamma <- latInspect(fit, "Gamma", sort = FALSE)[[1L]]
  stopifnot(max(abs(Gamma-signs*target$gamma[rownames(Gamma), colnames(Gamma)])) < 1e-4)
  slopes <- latInspect(fit, "slopes", sort = FALSE)[[1L]]
  slope_names <- outer(rownames(slopes), colnames(slopes), paste, sep = "~")
  stopifnot(max(abs(c(slopes)-implied[slope_names])) < 1e-4)
  # Standard errors use the full covariance of the sample statistics.
  converted <- lcfa_to_lavaan(fit)
  stopifnot(max(abs(diag(lavaan::vcov(converted))-diag(lavaan::vcov(ref)))) < 1e-4)
}

set.seed(48)
fit <- lcfa(data, model, estimator = "uls", control = control)
ref <- lavaan::sem(model, data = data, estimator = "ULS", ordered = FALSE,
                   conditional.x = TRUE, meanstructure = TRUE,
                   se = "robust.sem.nt", test = "standard")
check_uls(fit, ref, "cfa_dwls_x")

# Raw data, reordered joint sample moments and the empirical sandwich give
# the same ULS point estimates.
joint <- data[, c("sex0", rev(items), "age")]
summary_fit <- lcfa(model = model, estimator = "uls", sample.cov = cov(joint),
                    sample.mean = colMeans(joint), sample.nobs = nrow(joint), control = control)
check_uls(summary_fit, ref, "cfa_dwls_x")
robust_fit <- lcfa(data, model, estimator = "uls", se = "robust", control = control)
stopifnot(abs(robust_fit@Optim$f-fit@Optim$f) < 1e-8,
          max(abs(robust_fit@parameters$Gamma-fit@parameters$Gamma)) < 1e-5)

ordinal <- data
ordinal[items] <- lapply(ordinal[items], function(x) {
  ordered(cut(x, breaks = quantile(x, c(0, .35, .7, 1)), include.lowest = TRUE))
})
ordinal$x1[seq(3L, nrow(ordinal), by = 11L)] <- NA
for(positive in c(FALSE, TRUE)) {
  fit <- lcfa(ordinal, model, estimator = "uls", ordered = TRUE, positive = positive,
              std.lv = TRUE, control = control)
  ref <- lavaan::sem(model, data = ordinal, estimator = "ULS", ordered = items,
                     parameterization = if(positive) "theta" else "delta",
                     conditional.x = TRUE, std.lv = TRUE, missing = "pairwise",
                     se = "robust.sem", test = "standard")
  check_uls(fit, ref, "cfa_dwls_poly")
}
