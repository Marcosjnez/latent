# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Function to fit the orthogonal CFA representation ####

fit_lefa_cfa <- function(data, model, estimator,
                         ordered, group,
                         sample.cov, sample.mean, sample.nobs,
                         positive, penalties,
                         missing, std.lv, std.ov,
                         meanstructure, parameterization,
                         likelihood, se, message,
                         do.fit, control.efa,
                         dots, control.moments = NULL) {

  args <- list(
    data = data,
    model = model,
    estimator = estimator,
    ordered = ordered,
    group = group,
    sample.cov = sample.cov,
    sample.mean = sample.mean,
    sample.nobs = sample.nobs,
    positive = positive,
    penalties = penalties,
    missing = missing,
    std.lv = std.lv,
    std.ov = std.ov,
    meanstructure = meanstructure,
    parameterization = parameterization,
    likelihood = likelihood,
    se = se,
    message = message,
    do.fit = do.fit,
    control = control.efa,
    control.moments = control.moments,
    orthogonal = TRUE
  )

  args <- c(args, dots)

  result <- do.call("lcfa", args)

  #### Result ####

  return(result)

}

#### Function to determine whether rotation is required ####

rotate_lefa <- function(fit) {

  nfactors <- unlist(fit@dataList$nfactors,
                     use.names = FALSE)

  result <- any(nfactors > 1L)

  #### Result ####

  return(result)

}

#### Function to fit the rotation ####

fit_lefa_rotation <- function(fit, projection, rotation,
                              control.rotation, se, dots) {

  args <- list(
    fit = fit,
    projection = projection,
    rotation = rotation,
    se = se,
    do.fit = TRUE,
    control = control.rotation
  )

  args <- c(args, dots)

  result <- do.call("lrotate", args)

  #### Result ####

  return(result)

}
