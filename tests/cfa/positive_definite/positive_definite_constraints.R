library(latent)
library(lavaan)

model <- 'visual  =~ x1 + x2 + x3
          textual =~ x4 + x5 + x6
          speed   =~ x7 + x8 + x9
          x1 ~~ x5
          x1 ~~ x4
          x4 ~~ x5
          x4 ~~ x6'

# With latent:
estimator <- "ml"
std.ov <- FALSE
std.lv <- TRUE
meanstructure <- TRUE
likelihood <- "normal"

set.seed(2026)
fit <- lcfa(data = HolzingerSwineford1939,
            model = model,
            estimator = estimator,
            meanstructure = meanstructure,
            ordered = FALSE,
            positive = TRUE,
            std.lv = std.lv,
            std.ov = std.ov,
            likelihood = likelihood,
            penalties = list(logdet = list(w = 0.001)),
            se = "standard",
            do.fit = TRUE,
            control = list(rstarts = 10L, se_method = "KKT", opt = "newton"))

# The positivity constraint and log-determinant penalty change the optimum.
latInspect(fit, "loglik")
det(fit@transformed_pars$theta)
det(fit@transformed_pars$psi)

getfit(fit)

# Standard errors of the loadings and fitted covariance matrices:
X <- se(fit, parameters = fit@modelInfo$trans[c("lambda", "psi", "theta")])
lapply(X$table_se, FUN = round, digits = 3L)

# With lavaan:
fit2 <- cfa(model, data = HolzingerSwineford1939,
            estimator = estimator, std.lv = std.lv, std.ov = std.ov,
            meanstructure = meanstructure, likelihood = likelihood)

# Compare the unconstrained fit:
fitmeasures(fit2, fit.measures = c("cfi", "tli", "rmsea", "srmr"))
fitMeasures(fit2, c("logl", "unrestricted.logl", "baseline.chisq"))

# The unconstrained fit has a negative variance:
diag(lavaan::lavInspect(fit2, "est")$theta)
det(inspect(fit2, what = "est")$theta)
