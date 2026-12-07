library(latent)

# Two visits, two ages at departure and known state-specific response
# probabilities. The observed pair frequencies have an exact solution.
states <- c("Class1", "Class2")
E <- matrix(c(.9, .1, .1, .9), 2L)
A0 <- matrix(c(.82, .18, .32, .68), 2L, dimnames = list(states, states))
A1 <- matrix(c(.58, .42, .12, .88), 2L, dimnames = list(states, states))
pairs <- expand.grid(to = 1:2, from = 1:2, age11 = 0:1)
ids <- seq_len(nrow(pairs))
d <- data.frame(id = rep(ids, each = 2L), time = rep(c(0, 3), length(ids)),
                y = factor(c(rbind(pairs$from, pairs$to))),
                age11 = c(rbind(pairs$age11, NA_real_)))
weight <- 100000 * c(E %*% A0 %*% t(E)/2, E %*% A1 %*% t(E)/2)
logits <- sweep(log(E), 2L, log(E[1L, ]), "-")
model <- list(beta = matrix(0, 1, 2), y = rbind(E, logits))
args <- list(data = d, nclasses = 2L, multinomial = "y", time = "time", id = "id",
             model = model, weights = weight, penalties = FALSE, transition = ~ age11,
             verbose = FALSE)

for(opt in c("lbfgs", "em")) {
  args$se <- opt == "em"
  args$control <- list(opt = opt, rstarts = 1L, cores = 1L, maxit = 1000L,
                       eps = 1e-13, df_eps = 1e-13, mstep_eps = 1e-9)
  fit <- do.call(lca, args)
  if(args$se) {
    H <- fit@uncertainty$H
    stopifnot(all(diag(H) > 0),
              max(abs(fit@uncertainty$se[rownames(H)]^2 - diag(solve(H)))) < 1e-10)
  }
  ages <- data.frame(age11 = 0:1, row.names = c("younger", "older"))
  matrices <- latInspect(fit, "transition", newdata = ages, sort = FALSE)
  at_age <- latInspect(fit, "transition", newdata = ages[2L, , drop = FALSE], sort = FALSE)
  stopifnot(identical(names(matrices), rownames(ages)), identical(matrices$older, at_age),
            max(abs(matrices$younger - A0), abs(at_age - A1)) < 1e-4)
  moves <- latInspect(fit, "transition", sort = FALSE)
  stopifnot(max(abs(moves[["1"]][["3"]] - matrices$younger)) < 1e-12,
            max(abs(moves[["8"]][["3"]] - at_age)) < 1e-12)
}

# Terms and contrasts retain their fitted meaning on a single new row.
probe <- transform(d, group = factor(ifelse(id %% 2L, "a", "b")))
probe$age11 <- ifelse(probe$time == 0L, probe$id, NA_real_)
args$data <- probe
args$do.fit <- FALSE
args$transition <- ~ poly(age11, 2) * group
spec <- do.call(lca, args)
new <- probe[3L, , drop = FALSE]
predict_design <- latent:::.hmm_transition_design(spec@dataList, new)
training <- model.matrix(~ poly(age11, 2) * group, probe[probe$time == 0L, ])
stopifnot(max(abs(predict_design[1L, ] - training[2L, ])) < 1e-12)
new$group <- "unknown"
stopifnot(inherits(try(latent:::.hmm_transition_design(spec@dataList, new), silent = TRUE),
                   "try-error"))

args$transition <- ~ 1
common <- do.call(lca, args)
args$transition <- NULL
omitted <- do.call(lca, args)
stopifnot(identical(common@modelInfo$param, omitted@modelInfo$param))

args$transition <- ~ age11
args$data$age11[1L] <- NA_real_
stopifnot(inherits(try(do.call(lca, args), silent = TRUE), "try-error"))
