# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

rotation_components_lrotate <- function(rotation) {

  if(is.character(rotation)) {
    result <- rep(list(list()), length(rotation))
    names(result) <- unname(rotation)
  } else {
    result <- rotation
  }

  #### Result ####

  return(result)

}

rotation_component_dots_lrotate <- function(criterion, component, dots) {

  allowed <- rotation_parameters_lrotate(criterion)
  extra <- dots[intersect(names(dots), allowed)]

  # Treat the oblimin aliases at the same precedence level. A local alpha
  # overrides a shared gamma (and vice versa), rather than silently losing it.
  if(criterion == "oblimin" && any(c("alpha", "gamma") %in% names(component))) {
    extra$alpha <- extra$gamma <- NULL
  }
  for(nm in names(component)) extra[nm] <- component[nm]

  #### Result ####

  return(extra)

}

rotation_indices_lrotate <- function(index, size, labels, argument) {

  if(is.null(index)) {
    result <- seq_len(size)
  } else if(is.character(index) && is.null(dim(index))) {
    if(anyNA(index) || any(index == "") || is.null(labels)) {
      stop(argument, " must contain valid matrix names")
    }
    result <- match(index, labels)
    if(anyNA(result)) stop("Unknown ", argument, ": ", paste(index[is.na(result)], collapse = ", "))
  } else if(is.logical(index) && is.null(dim(index))) {
    if(length(index) != size || anyNA(index)) {
      stop("Logical ", argument, " must have length ", size, " and no missing values")
    }
    result <- which(index)
  } else if(is.numeric(index) && !is.complex(index) && is.null(dim(index))) {
    if(any(!is.finite(index)) || any(index < 1 | index > size | index != trunc(index))) {
      stop(argument, " must contain integer positions between 1 and ", size)
    }
    result <- as.integer(index)
  } else {
    stop(argument, " must be NULL, positive integer positions, names, or a logical vector")
  }

  if(length(result) == 0L || anyDuplicated(result)) {
    stop(argument, " must select at least one entry without duplicates")
  }

  #### Result ####

  return(result)

}

rotation_matrix_lrotate <- function(x, rows, columns, p, q, argument) {

  if(!is.matrix(x) || !(is.numeric(x) || is.logical(x)) || is.complex(x) ||
     any(!is.finite(x))) {
    stop(argument, " must be a finite numeric or logical matrix")
  }

  if(identical(dim(x), c(p, q))) {
    result <- x[rows, columns, drop = FALSE]
  } else if(identical(dim(x), c(length(rows), length(columns)))) {
    result <- x
  } else {
    stop(argument, " must have full dimensions ", p, " by ", q,
         " or selected dimensions ", length(rows), " by ", length(columns))
  }
  storage.mode(result) <- "double"

  #### Result ####

  return(result)

}

rotation_extra_lrotate <- function(criterion, extra, items, factors, p, q) {

  scalar <- switch(criterion, cf = "k", geomin = "epsilon", lclf = "epsilon",
                   oblimin = "gamma", xtarget = "w", character(0L))
  for(nm in scalar) {
    value <- extra[[nm]]
    if(length(value) != 1L || !is.numeric(value) || is.complex(value) ||
       !is.finite(value)) {
      stop("Rotation '", criterion, "' requires one finite numeric '", nm, "'")
    }
    if(nm == "epsilon" && value <= 0) stop("epsilon must be strictly positive")
  }

  if(criterion %in% c("target", "xtarget")) {
    for(nm in c("target", "weight")) {
      extra[[nm]] <- rotation_matrix_lrotate(extra[[nm]], items, factors, p, q, nm)
    }
  }
  if(criterion == "xtarget") {
    for(nm in c("psitarget", "psiweight")) {
      extra[[nm]] <- rotation_matrix_lrotate(extra[[nm]], factors, factors, q, q, nm)
    }
  }

  #### Result ####

  return(extra)

}

#### Function to create defaults for rotation-specific arguments ####

rotation_defaults_lrotate <- function(rotation, dots) {

  # These defaults make the two commonly used criteria directly usable from
  # lrotate()/lefa() without requiring an otherwise undocumented argument.

  if(rotation == "oblimin") {

    # alpha is accepted as an alias; the native criterion uses gamma.
    if(!is.null(dots$alpha)) {
      if(!is.null(dots$gamma) &&
         !isTRUE(all.equal(dots$alpha, dots$gamma, check.attributes = FALSE))) {
        stop("Supply only one of alpha and gamma for an oblimin component")
      }
      dots$gamma <- dots$alpha
    }
    dots$alpha <- NULL
    if(is.null(dots$gamma)) dots$gamma <- 0

  }

  if(rotation == "geomin" && is.null(dots$epsilon)) {
    dots$epsilon <- 0.01
  }

  if(rotation %in% c("target", "xtarget") && is.null(dots$weight) &&
     !is.null(dots$target)) {
    dots$weight <- complement_target_weights_lrotate(dots$target)
  }

  if(rotation == "xtarget" && is.null(dots$psiweight) &&
     !is.null(dots$psitarget)) {
    dots$psiweight <- complement_target_weights_lrotate(dots$psitarget)
  }

  #### Result ####

  return(dots)

}

complement_target_weights_lrotate <- function(target) {

  if(is.null(target)) {
    result <- NULL
  } else if(is.list(target) && !is.data.frame(target)) {
    result <- lapply(target, complement_target_weights_lrotate)
  } else {
    if(!is.numeric(target) && !is.logical(target)) {
      stop("Targets must be numeric/logical matrices or group-specific lists.")
    }
    result <- 1-target
  }

  #### Result ####

  return(result)

}

#### Function to select group-specific extra arguments ####

group_dots_lrotate <- function(dots, group_index, ngroups) {

  extra <- dots

  # Group-specific projection/criterion arguments may be supplied either once
  # for every group or as a list with one object per group.
  group_objects <- c("constraints", "oblique", "target", "weight",
                     "psitarget", "psiweight", "items", "factors",
                     "gamma", "alpha", "epsilon", "k", "w")

  for(nm in intersect(names(extra), group_objects)) {

    object <- extra[[nm]]

    if(is.list(object) && !is.data.frame(object)) {

      # A flat oblique list contains factor positions, not group entries.
      # Group-specific blocks use an additional (outer) list level.
      if(nm == "oblique" && !any(vapply(object, is.list, logical(1L)))) {
        next
      }

      if(length(object) != ngroups) {
        stop("Group-specific '", nm, "' must have one entry per group")
      }
      extra[nm] <- list(object[[group_index]])
    }

  }

  #### Result ####

  return(extra)

}
