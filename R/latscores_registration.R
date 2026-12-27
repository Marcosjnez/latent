# Keep Hessian-based generic inference from allocating enormous score matrices.
.latscores_no_derivatives <- function(x, ...) {
  stop("Factor-score uncertainty uses se() or vcov(); model-parameter derivatives are not defined for latscores objects.")
}

.latscores_register <- function() {
  # Explicit registration also supports a standalone sourced file without a
  # NAMESPACE edit. Pass function objects so dispatch works in local environments.
  registerS3method("se", "latscores", se.latscores, envir = asNamespace("latent"))
  registerS3method("latInspect", "latscores", latInspect.latscores, envir = asNamespace("latent"))
  registerS3method("vcov", "latscores", vcov.latscores, envir = asNamespace("stats"))
  for (generic in c("hessian", "information", "robust", "jacobian", "constraints_derivs")) {
    registerS3method(generic, "latscores", .latscores_no_derivatives, envir = asNamespace("latent"))
  }
  invisible(NULL)
}

methods::setMethod("show", "latscores", function(object) {
  cat(if (length(object@parameters)) "Factor scores" else "Unfitted factor-score specification", "\n")
  cat("  Method:", object@dataList$method, "\n")
  cat("  Observations:", sum(unlist(object@dataList$nobs)), "\n")
  cat("  Groups:", object@dataList$ngroups, "\n")
  cat("  Prediction errors:", if (length(utils::getFromNamespace(".fit_uncertainty", "latent")(object))) "computed" else "not stored", "\n")
  invisible(object)
})

# latent currently has an .onAttach hook but no .onLoad hook. Register on load
# so an object restored with readRDS() works before any latscores() call.
if (isNamespace(environment())) {
  .onLoad <- function(libname, pkgname) .latscores_register()
} else {
  .latscores_register()
}
