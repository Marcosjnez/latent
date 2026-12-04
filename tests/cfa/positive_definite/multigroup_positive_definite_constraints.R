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
std.lv <- FALSE
meanstructure <- TRUE
likelihood <- "normal"

# Obtain starting values from the unrestricted covariance fit. lavaan
# warns about a negative residual variance in this example.
fit2 <- lavaan::cfa(model, data = HolzingerSwineford1939,
                    group = "school", estimator = estimator,
                    std.lv = std.lv, std.ov = std.ov,
                    meanstructure = meanstructure, likelihood = likelihood)
est <- lavaan::lavInspect(fit2, "est")
det(est$Pasteur$theta)
det(est$`Grant-White`$theta)

set.seed(2026)
fit <- lcfa(data = HolzingerSwineford1939,
            model = model,
            group = "school",
            estimator = estimator,
            ordered = FALSE,
            std.ov = std.ov,
            std.lv = std.lv,
            positive = TRUE,
            penalties = list(logdet = list(w = 0.001)),
            meanstructure = meanstructure,
            likelihood = likelihood,
            se = "standard",
            do.fit = TRUE,
            control = list(opt = "lbfgs",
                           se_method = "KKT",
                           rstarts = 10L))
stopifnot(fit@Optim$convergence)
latInspect(fit, "loglik")

fit@Optim$iterations
fit@Optim$convergence
fit@timing
det(fit@transformed_pars$theta.Pasteur)
det(fit@transformed_pars$`theta.Grant-White`)
det(fit@transformed_pars$psi.Pasteur)
det(fit@transformed_pars$`psi.Grant-White`)

getfit(fit)

# Compare the unconstrained fit:
fitmeasures(fit2, fit.measures = c("cfi", "tli", "rmsea", "srmr"))
fitMeasures(fit2, c("logl", "unrestricted.logl", "baseline.chisq"))

# Unconstrained residual variances:
diag(lavaan::lavInspect(fit2, "est")$Pasteur$theta)
det(inspect(fit2, what = "est")$Pasteur$theta)
