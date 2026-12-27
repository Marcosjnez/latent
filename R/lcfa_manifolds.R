# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

#### Auxiliary functions for create_lcfa_modelInfo ####

manifolds_lcfa <- function(dataList, data_param, param, control) {

  list2env(data_param, envir = environment())

  manifolds <- list()
  k <- 1L
  euclidean <- character()

  add_euclidean <- function(parameters) {
    euclidean <<- c(euclidean, intersect(parameters, names(param)))
  }

  for(i in seq_len(dataList$ngroups)) {

    if(control$orth.lambda) {

      p <- dataList$nitems[[i]]
      q <- dataList$nfactors[[i]]
      lambda_labels <- c(param[[lambda_group[i]]])
      lambda_numeric <- suppressWarnings(as.numeric(lambda_labels))

      if(length(lambda_labels) != p*q ||
         any(!is.na(lambda_numeric)) ||
         anyDuplicated(lambda_labels)) {
        stop("orth.lambda = TRUE requires a completely free dense loading matrix.")
      }

      psi <- param[[psi_group[i]]]
      psi_numeric <- matrix(
        suppressWarnings(as.numeric(psi)),
        nrow = q,
        ncol = q
      )

      if(anyNA(psi_numeric) ||
         !isTRUE(all.equal(psi_numeric, diag(q)))) {
        stop("orth.lambda = TRUE requires an identity factor covariance matrix.")
      }

      manifolds[[k]] <- list(
        manifold = "orthog",
        parameters = lambda_group[i],
        extra = list(p = p, q = q)
      )
      k <- k+1L

    } else {

      add_euclidean(lambda_group[i])

    }

    add_euclidean(nu_group[i])
    add_euclidean(alpha_group[i])
    add_euclidean(B_group[i])
    add_euclidean(Gamma_group[i])
    if(!is.null(dataList$dwls_x)) add_euclidean(observed_group[i])
    add_euclidean(kappa_group[i])
    add_euclidean(delta_group[i])
    add_euclidean(sqrtvars_group[i])
    add_euclidean(M_group[[i]])
    add_euclidean(S_group[[i]])
    add_euclidean(taus_group[[i]])

    if(dataList$positive) {

      add_euclidean(xpsi_group[i])
      add_euclidean(xtheta_group[i])

    } else {

      add_euclidean(psi_group[i])
      add_euclidean(theta_group[i])

    }

  }

  # A coordinate shared by groups has only one Euclidean tangent direction.
  if(length(euclidean)) {
    manifolds[[k]] <- list(manifold = "euclidean",
                           parameters = list(unlist(param[euclidean],
                                                    use.names = FALSE)))
  }
  control_manifold <- create_manifolds(manifolds = manifolds,
                                       structures = param)

  #### Result ####

  return(control_manifold)

}
