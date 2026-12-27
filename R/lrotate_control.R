# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Function to create the control list ####

lrotate_control <- function(control) {

  # Keep the optimizer defaults used by the CFA/EFA machinery. Rotation is
  # normally more stable with the Newton optimizer, matching the previous
  # implementation.

  control <- lcfa_control(control)

  if(control$opt == "lbfgs") {
    control$opt <- "newton"
  }

  #### Result ####

  return(control)

}
