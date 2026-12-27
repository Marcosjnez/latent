# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

.check_start <- function(start) {

  if(!is.list(start)) {
    stop("start must be NULL or a named list.")
  }

  if(is.null(names(start)) ||
     anyNA(names(start)) ||
     any(names(start) == "") ||
     anyDuplicated(names(start))) {
    stop("start must have unique, non-empty names.")
  }

  invisible(NULL)

}

#### Function to replace starting values with custom values ####

custom_init_param <- function(start, init_param) {

  #### Check inputs ####

  if(is.null(start)) {

    #### Result ####

    return(init_param)

  }

  .check_start(start)

  start_names <- names(start)
  start_names <- start_names[!vapply(start, is.null, logical(1L))]

  if(length(start_names) == 0L) {

    #### Result ####

    return(init_param)

  }

  if(length(init_param) == 0L) {
    stop("init_param does not contain initial parameter values.")
  }

  unknown <- setdiff(start_names, names(init_param[[1L]]))

  if(length(unknown) > 0L) {
    stop("Unknown starting-value object(s): ",
         paste(unknown, collapse = ", "))
  }

  #### Custom initial values ####

  for(nm in start_names) {

    if(!is.numeric(start[[nm]])) {
      stop("Starting values for '", nm, "' must be numeric.")
    }

    for(i in seq_along(init_param)) {

      init_param[[i]][[nm]] <-
        insert_partial_object(init_param[[i]][[nm]],
                              start[[nm]],
                              object_name = nm)

    }

  }

  #### Result ####

  return(init_param)

}
