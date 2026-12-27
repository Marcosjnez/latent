# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

#### Function to check latent structural relations ####

lcfa_structural_regressions <- function(model, ngroups = 1L) {

  .lcfa_regressions(model, ngroups)$structural

}

.lcfa_regressions <- function(model, ngroups) {

  partable <- lavaan::lavaanify(model, ngroups = ngroups)
  x_names <- vector("list", ngroups)
  structural <- FALSE
  for(i in seq_len(ngroups)) {
    tab <- partable[partable$group == i, , drop = FALSE]
    lv <- tab$lhs[tab$op == "=~"]
    indicators <- setdiff(tab$rhs[tab$op == "=~"], lv)
    paths <- tab[tab$op == "~", , drop = FALSE]
    unsupported <- !paths$lhs %in% lv | paths$rhs %in% indicators
    if(any(unsupported)) {
      stop("lcfa supports regressions of factors on other factors or on ",
           "exogenous observed predictors. Unsupported regression(s): ",
           paste(paste(paths$lhs[unsupported], "~", paths$rhs[unsupported]),
                 collapse = ", "))
    }
    x_names[[i]] <- setdiff(paths$rhs, lv)
    structural <- structural || nrow(paths) > 0L ||
      any(tab$op == "=~" & tab$rhs %in% lv)
  }

  list(structural = structural, x_names = x_names)

}
