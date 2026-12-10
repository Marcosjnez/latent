library(latent)

model <- 'visual  =~ x1 + x2 + x3
          textual =~ x4 + x5 + x6
          speed   =~ x7 + x8 + x9'

estimator <- "ml"
std.ov <- TRUE
std.lv <- TRUE
meanstructure <- FALSE
likelihood <- "normal"

fit_cfa <- lcfa(data = HolzingerSwineford1939,
                model = model,
                estimator = estimator,
                std.ov = std.ov,
                std.lv = std.lv,
                meanstructure = meanstructure,
                likelihood = likelihood,
                orthogonal = TRUE)
fit_rotation <- lrotate(fit = fit_cfa,
                        projection = "oblq",
                        rotation = "oblimin",
                        control = list(se_method = "KKT"),
                        se = TRUE)
fit_rotation@Optim$f
fit_rotation@parameters
fit_rotation@uncertainty
latInspect(fit_rotation, "table_se", sort = FALSE)
# fit_rotation@modelInfo$param
