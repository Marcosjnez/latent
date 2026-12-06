library(latent)

# In both strata the odds ratio is four. Pooling the strata changes it.
cells <- expand.grid(y1 = 0:1, y2 = 0:1, x = 0:1)
binary <- cells[rep(seq_len(nrow(cells)), c(16, 8, 8, 16, 4, 8, 8, 64)), ]
moments <- latent:::.lcfa_yule_x_moments(binary[c("y1", "y2")], binary["x"])
H <- table(binary$y1, binary$y2)
pooled_odds <- H[1, 1]*H[2, 2]/(H[2, 1]*H[1, 2])
stopifnot(abs(moments$cov[1, 2] - 1/3) < 1e-8,
          abs((sqrt(pooled_odds)-1)/(sqrt(pooled_odds)+1) - 1/3) > .05)

# Check the adjusted association, slopes and weights through lcfa().
set.seed(328)
n <- 620L
x <- rnorm(n)
z <- sample(c(-1, 1), n, replace = TRUE)
f <- .7*x - .42*z + rnorm(n)
u <- sapply(c(.76, .64, .65, .71), function(a) a*f + rnorm(n, sd = sqrt(1-a^2)))
dat <- data.frame(y1 = as.integer(u[, 1] > .2),
                  y2 = ordered(cut(u[, 2], c(-Inf, -.45, .6, Inf))),
                  y3 = as.integer(u[, 3] > 0),
                  y4 = as.integer(u[, 4] > -.3), z = z, x = x)
dat$y3[seq(7L, n, by = 11L)] <- NA_integer_
model <- "ability =~ y1 + y2 + y3 + y4
          ability ~ x + z"
probit <- coef(glm(y1 ~ x + z, family = binomial("probit"), data = dat))
for(estimator in c("uls", "dwls")) {
  fit <- lcfa(model = model, data = dat, ordered = "yule", estimator = estimator,
              positive = estimator == "dwls", penalties = FALSE)
  first <- fit@dataList$dwls_x[[1L]]
  W <- latInspect(fit, "W")[[1L]]
  slopes <- latInspect(fit, "slopes", sort = FALSE)[[1L]]
  implied <- latInspect(fit, "implied", sort = FALSE)[[1L]]
  residuals <- latInspect(fit, "residuals")[[1L]]
  expected <- if(estimator == "uls") rep(1, length(W)) else 1/diag(first$NACOV)
  stopifnot(latInspect(fit, "convergence")$convergence,
            all(is.finite(fit@uncertainty$se)), all(fit@uncertainty$se > 0),
            identical(names(W), names(first$observed)),
            max(abs(W - expected)) < 1e-10,
            max(abs(first$slopes["y1", ] - probit[c("x", "z")])) < 1e-5,
            max(abs(first$thresholds["y1|t1"] + probit[1])) < 1e-5,
            max(abs(slopes + residuals$slopes - first$slopes)) < 1e-10,
            max(abs(implied + residuals$covariance - first$cov)) < 1e-10,
            length(residuals$thresholds) == 5L)
}

# The first-stage moments and their sample sizes follow the specified group order.
dat$group <- ifelse(seq_len(n) <= 240L, "b", "a")
groups <- c("a", "b")
fit <- lcfa(model = model, data = dat, group = "group", group.label = groups,
            ordered = "yule", estimator = "dwls", do.fit = FALSE)
for(i in seq_along(groups)) {
  g <- dat[dat$group == groups[i], ]
  probit <- coef(glm(y1 ~ x + z, family = binomial("probit"), data = g))
  stopifnot(fit@dataList$group_label[i] == groups[i],
            fit@dataList$nobs[[i]] == nrow(g),
            max(abs(fit@dataList$dwls_x[[i]]$slopes["y1", ] - probit[c("x", "z")])) < 1e-5)
}
