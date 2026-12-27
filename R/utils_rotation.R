# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Functions to describe and validate rotation components ####

rotation_parameters_lrotate <- function(rotation) {

  parameters <- switch(rotation,
                       cf = "k",
                       geomin = "epsilon",
                       lclf = "epsilon",
                       oblimin = c("gamma", "alpha"),
                       target = c("target", "weight"),
                       varimax = character(0L),
                       varimin = character(0L),
                       xtarget = c("target", "weight", "w", "psitarget", "psiweight"),
                       stop("Unknown rotation criterion: ", rotation))
  result <- c(parameters, "items", "factors")

  #### Result ####

  return(result)

}

check_rotation_dots_lrotate <- function(dots) {

  if(length(dots) > 0L &&
     (is.null(names(dots)) || anyNA(names(dots)) || any(names(dots) == "") ||
      anyDuplicated(names(dots)))) {
    stop("Rotation parameters must have unique, non-empty names")
  }

  #### Result ####

  return(invisible(NULL))

}

check_rotation_lrotate <- function(rotation) {

  if(is.character(rotation) && is.null(dim(rotation))) {

    if(length(rotation) == 0L || anyNA(rotation) || any(rotation == "")) {
      stop("rotation must contain at least one non-missing criterion name")
    }
    rotation <- tolower(rotation)
    criteria <- unname(rotation)

  } else if(is.list(rotation) && !is.data.frame(rotation) && is.null(dim(rotation))) {

    criteria <- names(rotation)
    if(length(rotation) == 0L || is.null(criteria) || anyNA(criteria) ||
       any(criteria == "")) {
      stop("rotation must be a non-empty named list of criterion parameter lists")
    }
    criteria <- tolower(criteria)
    names(rotation) <- criteria

    for(i in seq_along(rotation)) {
      component <- rotation[[i]]
      if(!is.list(component) || is.data.frame(component) || !is.null(dim(component))) {
        stop("Every rotation component must be a parameter list; use list() for defaults")
      }
      check_rotation_dots_lrotate(component)
      unknown <- setdiff(names(component), rotation_parameters_lrotate(criteria[i]))
      if(length(unknown) > 0L) {
        stop("Unknown parameter(s) for rotation component ", i, " ('", criteria[i],
             "'): ", paste(unknown, collapse = ", "))
      }
    }

  } else {

    stop("rotation must be a character vector or a named list of parameter lists")

  }

  supported <- c("cf", "geomin", "lclf", "oblimin",
                 "target", "varimax", "varimin", "xtarget")
  unknown <- setdiff(criteria, supported)
  if(length(unknown) > 0L) {
    stop("Unknown rotation criterion: ", paste(unknown, collapse = ", "))
  }

  #### Result ####

  return(rotation)

}

rotation_names_lrotate <- function(rotation) {

  result <- if(is.character(rotation)) unname(rotation) else names(rotation)

  #### Result ####

  return(result)

}

#### Function to resolve the effective rotation projection ####

resolve_projection_lrotate <- function(projection, dots) {

  # A block specification selects orthoblique geometry. Individual blocks
  # are validated against each group's factor count when manifolds are built.
  if(projection == "oblq" && !is.null(dots[["oblique"]])) {
    projection <- "poblq"
  }

  check_poblq_arguments_lrotate(projection = projection,
                                dots = dots)

  #### Result ####

  return(projection)

}

#### Function to check partially oblique projection arguments ####

check_poblq_arguments_lrotate <- function(projection, dots) {

  constraints <- !is.null(dots$constraints)
  oblique <- !is.null(dots$oblique)

  if(constraints && oblique) {
    stop("constraints and oblique cannot be supplied together")
  }

  if(projection == "poblq" && !constraints && !oblique) {
    stop("projection = 'poblq' requires either constraints or oblique")
  }

  if(projection != "poblq" && oblique) {
    stop("oblique can only be used with projection = 'oblq' or 'poblq'")
  }

  #### Result ####

  return(invisible(NULL))

}
