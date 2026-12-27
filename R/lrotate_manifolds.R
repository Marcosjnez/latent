# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Function to create the manifolds ####

manifolds_lrotate <- function(dataList, data_param, dots) {

  X_group <- data_param$X_group

  manifolds <- vector("list", length = dataList$ngroups)

  for(i in seq_len(dataList$ngroups)) {

    q <- dataList$nfactors[[i]]
    extra <- group_dots_lrotate(dots = dots,
                                group_index = i,
                                ngroups = dataList$ngroups)

    manifold <- dataList$projection

    if(manifold == "poblq" && !is.null(extra$oblique)) {
      extra$oblique <- check_oblique_lrotate(extra$oblique, q)
      manifold <- "poblq_blocks"
    }

    extra$p <- q
    extra$q <- q

    manifolds[[i]] <- list(
      manifold = manifold,
      parameters = X_group[i],
      extra = extra
    )

  }

  #### Result ####

  return(manifolds)

}
