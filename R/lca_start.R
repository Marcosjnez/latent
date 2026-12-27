# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

#### Functions for starting values of conditional likelihood model parameters ####

.start_lca <- function(param, dataList, control) {

  if(!is.null(control$fitted_start)) return(list(control$fitted_start[names(param)]))

  # Initial values for the log coefficients (betas):
  # betas are sampled from a normal distribution:
  init_param <- vector("list", length = control$rstarts)

  init_beta <- start_beta_lca(param, dataList, control$rstarts)
  init_multinom <- start_multinomial_lca(param, dataList, control$rstarts)
  init_gauss <- start_gaussian_lca(param, dataList, control$rstarts)
  init_mvgauss <- start_mvgaussian_lca(param, dataList, control$rstarts)
  if(!is.null(dataList$lengths)) {
    # Start with a preference for remaining in the previous state.
    initial <- diag(2, dataList$nclasses)
    initial <- sweep(initial, 2L, initial[1L, ], "-")
    if(!is.null(param$transition_beta)) {
      initial_beta <- array(0, dim(param$transition_beta), dimnames(param$transition_beta))
      if("(Intercept)" %in% colnames(dataList$transition_design)) {
        initial_beta[, , "(Intercept)"] <- initial
      }
    }
  }

  for(i in 1:control$rstarts) {

    init_param[[i]] <- c(init_beta[[i]],
                         init_multinom[[i]],
                         init_gauss[[i]],
                         init_mvgauss[[i]])
    if(!is.null(param$transition_beta)) {
      init_param[[i]]$transition_beta <- initial_beta
    } else if(!is.null(dataList$lengths)) {
      init_param[[i]]$logtransition <- initial
    }

    # Preserve the same order than in param:
    init_param[[i]] <- init_param[[i]][names(param)]

  }

  return(init_param)
}

start_beta_lca <- function(param, dataList, rstarts) {

  pdesign <- dataList$pdesign
  nclasses <- dataList$nclasses

  # Initial values for betas:
  init_param <- vector("list", length = rstarts)
  for(i in 1:rstarts) {

    init_param[[i]]$beta <- matrix(rnorm(pdesign*nclasses),
                                   nrow = pdesign, ncol = nclasses)
    init_param[[i]]$beta[, 1] <- 0
    dimnames(init_param[[i]]$beta) <- dimnames(param$beta)

  }

  return(init_param)

}
