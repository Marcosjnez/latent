# Yule correlations

library(latent)

# Tell Positron about the dataset supplied by latent.
if(FALSE) hexaco <- NULL

samples <- unique(hexaco$sample) # industry mooc fire student dutch
Ns <- sapply(samples, FUN = function(x) sum(hexaco$sample == x))
names(Ns) <- samples

# First six HEXACO-100 items in the MOOC sample
selection <- 5:10
full <- hexaco[, selection]

mooc <- full[hexaco$sample == "mooc", ]
dim(mooc)

fit_yule <- lyule(data = as.matrix(mooc), do.fit = TRUE)
fit_yule@parameters
fit_yule@uncertainty$se

# Requesting uncertainty later returns the same free associations in the same order.
lazy <- lyule(data = as.matrix(mooc), se = FALSE)
stopifnot(!length(lazy@uncertainty),
          isTRUE(all.equal(vcov(lazy), fit_yule@uncertainty$vcov)))

# Compare with lpoly
fit <- lpoly(data = mooc,
             method = "one-step",
             positive = FALSE,
             penalties = FALSE,
             do.fit = TRUE)
fit@parameters$S
fit@uncertainty$se
