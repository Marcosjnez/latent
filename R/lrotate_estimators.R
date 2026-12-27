# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Function to create the estimators ####

estimators_lrotate <- function(dataList, data_param, dots, trans) {

  lambda_group <- data_param$lambda_group
  psi_group <- data_param$psi_group
  rotation <- dataList$rotation_spec
  if(is.null(rotation)) rotation <- dataList$rotation
  components <- rotation_components_lrotate(rotation)

  estimators <- vector("list", length = dataList$ngroups*length(components))
  k <- 1L

  for(i in seq_len(dataList$ngroups)) {

    p <- dataList$nitems[[i]]
    q <- dataList$nfactors[[i]]

    for(j in seq_along(components)) {

      criterion <- names(components)[j]
      extra <- rotation_component_dots_lrotate(criterion, components[[j]], dots)
      extra <- group_dots_lrotate(dots = extra, group_index = i,
                                  ngroups = dataList$ngroups)
      extra <- rotation_defaults_lrotate(rotation = criterion, dots = extra)

      items <- rotation_indices_lrotate(extra$items, p, dataList$item_label[[i]],
                                         "items")
      factors <- rotation_indices_lrotate(extra$factors, q,
                                           dataList$factor_label[[i]], "factors")
      extra$items <- extra$factors <- NULL
      extra$p <- length(items)
      extra$q <- length(factors)
      extra <- rotation_extra_lrotate(criterion, extra, items, factors, p, q)

      # Supply label submatrices to the existing estimator-index machinery.
      # No additional parameters or transformations are introduced. Overlapping
      # components contribute additively to the same gradient/Hessian entries.
      parameters <- list(trans[[lambda_group[i]]][items, factors, drop = FALSE],
                         trans[[psi_group[i]]][factors, factors, drop = FALSE])

      estimators[[k]] <- list(
        estimator = criterion,
        parameters = parameters,
        extra = extra,
        component = list(group_index = i, group_label = dataList$group_label[i],
                         component_index = j, criterion = criterion,
                         items = items, factors = factors, extra = extra)
      )
      k <- k+1L

    }

  }

  #### Result ####

  return(estimators)

}
