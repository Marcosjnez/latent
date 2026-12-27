# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Function to fit the rotation ####

fit_lrotate <- function(modelInfo) {

  control_optimizer <- modelInfo$control_optimizer

  control_optimizer$cores <-
    min(control_optimizer$rstarts,
        control_optimizer$cores)

  Optim <- optimizer(
    control_manifold = modelInfo$control_manifold,
    control_transform = modelInfo$control_transform,
    control_estimator = modelInfo$control_estimator,
    control_optimizer = control_optimizer
  )

  names(Optim$parameters) <- modelInfo$parameters_labels
  names(Optim$transparameters) <- modelInfo$transparameters_labels

  #### Result ####

  return(Optim)

}
