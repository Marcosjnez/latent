# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) {
  any_multinomial <- multinomial_names <- multinomial_factor_levels <- NULL
  multinomial_prob_rows <- multinomial_log_rows <- eta_hat_list <- NULL
  any_mvmultinomial <- mvmultinomial <- new_levels <- new_K <- NULL
  indep_pairs_list <- joint_orderings <- NULL
}

#### Objects for items with a given conditional likelihood ####

objects_multinomial_lca <- function(data, patterns, multinomial, nclasses, model = NULL) {

  nmultinomial <- length(multinomial) # Number of multinomial items
  any_multinomial <- ifelse(nmultinomial > 0L, TRUE, FALSE)
  multinomial_names <- multinomial
  multinomial <- list(any_multinomial = any_multinomial,
                      nmultinomial = nmultinomial,
                      multinomial_names = multinomial_names)

  nobs <- nrow(data)

  # Transform multinomial variables into factors:

  if(any_multinomial) {

    # Transform multinomial variables into factors and drop unused levels:
    measurement <- lapply(data[, multinomial_names, drop = FALSE],
                          FUN = function(x) droplevels(factor(x)))

    # A fully fixed probability table can specify categories even when no
    # person assigned to one of them has complete structural covariates.
    fixed <- list()
    if(is.list(model)) {
      for(name in intersect(multinomial_names, names(model))) {
        block <- model[[name]]
        categories <- levels(data[[name]])
        K <- length(categories)
        if(K && is.matrix(block) && is.numeric(block) && all(is.finite(block)) &&
           identical(dim(block), c(K*2L, as.integer(nclasses))) &&
           identical(rownames(block), c(paste0("prob(", categories, ")"),
                                        paste0("logprob(", categories, ")"))) &&
           (K == 1L || nlevels(measurement[[name]]) < K)) {
          measurement[[name]] <- data[[name]]
          fixed[[name]] <- block
        }
      }
    }

    # Save levels of factor variables:
    multinomial_factor_levels <- lapply(measurement, levels)
    multinomial_factor_lengths <- unlist(lapply(multinomial_factor_levels,
                                                 FUN = length))
    multinomial_reference <- lapply(multinomial_factor_levels,
                                    FUN = \(x) x[1])

    multinomial_prob_rows <- lapply(multinomial_factor_lengths,
                                    FUN = seq_len)
    multinomial_log_rows <- lapply(multinomial_factor_lengths,
                                   FUN = \(x) x + seq_len(x))
    multinomial_rownames <- lapply(multinomial_factor_levels,
                                   FUN = \(x) c(paste0("prob(", x, ")"),
                                                paste0("logprob(", x, ")")))

    problem <- multinomial_factor_lengths < 2L & !multinomial_names %in% names(fixed)
    if(any(problem)) {
      stop("Multinomial variable(s) ",
           paste0("'", multinomial_names[problem], "'", collapse = ", "),
           " have fewer than two observed categories.")
    }

    # Transform the factor variables into integers:
    measurement <- as.data.frame(lapply(measurement, FUN = function(col) {
      if(is.factor(col)) as.integer(col) - 1L else col
    }))

    multinomial <- list(
      multinomial_names = multinomial_names,
      logmultinomial_names = multinomial_names,
      nmultinomial = nmultinomial,
      multinomial_factor_levels = multinomial_factor_levels,
      multinomial_factor_lengths = multinomial_factor_lengths,
      multinomial_reference = multinomial_reference,
      multinomial_prob_rows = multinomial_prob_rows,
      multinomial_log_rows = multinomial_log_rows,
      multinomial_rownames = multinomial_rownames
    )

    # For starting values:
    pi_hat_list <- list()
    eta_hat_list <- list()
    j <- 1L
    for(name in multinomial_names) {

      if(name %in% names(fixed)) {
        pi_hat_list[[j]] <- fixed[[name]][multinomial_prob_rows[[j]], , drop = FALSE]
        eta_hat_list[[j]] <- fixed[[name]][multinomial_log_rows[[j]], , drop = FALSE]
        j <- j+1L
        next
      }
      int_vector <- measurement[, name]
      int_vector <- int_vector[!is.na(int_vector)] # Remove missing values
      nsize <- length(int_vector)
      props <- count(int_vector, nsize, multinomial_factor_lengths[j]) / nsize
      pi_hat_list[[j]] <- props %*% t(rep(1, nclasses))
      log_props <- log(props)
      eta_hat_list[[j]] <- (log_props-log_props[1]) %*%
        t(rep(1, nclasses))
      j <- j+1L

    }

    multinomial$eta_hat_list <- eta_hat_list
    multinomial$pi_hat_list <- pi_hat_list
    multinomial$pi_hat_vector <- pi_hat_vector <- unlist(pi_hat_list)
    multinomial$vars <- (1-pi_hat_vector)/(nobs*pi_hat_vector)
    multinomial$sds <- sqrt(multinomial$vars)
    multinomial$Ks <- length(unlist(eta_hat_list))
    multinomial$multinomial_names <- multinomial_names
    multinomial$patterns_multinomial <- as.matrix(
      measurement[patterns$full2short, multinomial_names, drop = FALSE])

  }
  multinomial$any_multinomial <- any_multinomial

  return(multinomial)

}

#### Functions for conditional likelihood model structures ####

model_multinomial_lca <- function(nclasses, dataList) {

  list2env(dataList$multinomial, envir = environment())
  list2env(dataList$mvmultinomial, envir = environment())

  class_names <- dataList$class_names
  list_struct <- list()
  k <- 1L

  # Model for multinomial items:
  if(any_multinomial) {

    if(any(multinomial_factor_lengths > 30)) {
      stop("You cannot use a multinomial likelihood to model a variable with more than 30 unique categories")
    }

    # Probabilities and log-probability parameters coexist in the same item
    # matrix. The first K rows contain probabilities and the following K rows
    # contain the log parameters. For items in a residual-dependency block,
    # the probabilities are marginal and the log parameters are conditional
    # on the other variables being at their reference levels.
    for(j in seq_len(nmultinomial)) {

      list_struct[[k]] <- list(
        name = multinomial_names[j],
        type = "matrix",
        dim = c(2L*multinomial_factor_lengths[j], nclasses),
        rownames = multinomial_rownames[[j]],
        colnames = class_names
      )
      k <- k+1L

    }

    if(any_mvmultinomial) {

      for(h in seq_len(npairs)) {

        levels1 <- multinomial_factor_levels[[pairs[[h]][1]]]
        levels2 <- multinomial_factor_levels[[pairs[[h]][2]]]

        list_struct[[k]] <- list(name = loginter_names[[h]],
                                 type = "matrix",
                                 dim = c(length(levels1), length(levels2)),
                                 rownames = levels1,
                                 colnames = levels2)
        k <- k+1L

      }

      # Joint multinomial variables follow the same structure: probabilities
      # first and joint log probabilities afterwards.
      for(h in seq_len(njoints)) {

        joint_name <- paste(indep_pairs_list[[h]], collapse = ".")
        joint_levels_h <- new_levels[[joint_name]]
        partial <- seq_along(dataList$mvmultinomial$partial_cells[[joint_name]])

        list_struct[[k]] <- list(
          name = joint_name,
          type = "matrix",
          dim = c(2L*new_K[joint_name] + length(partial), nclasses),
          rownames = c(paste0("prob(", joint_levels_h, ")"),
                       paste0("logprob(", joint_levels_h, ")"),
                       if(length(partial)) paste0("marginal(", partial, ")")),
          colnames = class_names
        )
        k <- k+1L

      }

    }

  }

  return(list_struct)

}

#### Functions for conditional likelihood model constraints ####

constraints_multinomial_lca <- function(dataList, param, trans) {

  list2env(dataList$multinomial, envir = environment())
  list2env(dataList$mvmultinomial, envir = environment())

  if(any_multinomial) {

    # The probability rows are transformed quantities and therefore fixed in
    # param. The first log-probability row is fixed to zero for identification.
    for(j in seq_len(nmultinomial)) {

      name <- multinomial_names[j]
      prob_rows <- multinomial_prob_rows[[j]]
      log_rows <- multinomial_log_rows[[j]]

      param[[name]] <- trans[[name]]
      param[[name]][prob_rows, ] <- "1"
      param[[name]][log_rows[1L], ] <- "0"

    }

    if(any_mvmultinomial) {

      param[unlist(loginter_names)] <- trans[unlist(loginter_names)]
      for(j in seq_len(npairs)) {
        param[[loginter_names[[j]]]][1, ] <- "0"
        param[[loginter_names[[j]]]][, 1] <- "0"
      }

    }

  }

  return(param)

}

#### Functions for starting values of conditional likelihood model parameters ####

start_multinomial_lca <- function(param, dataList, rstarts) {

  list2env(dataList$multinomial, envir = environment())
  list2env(dataList$mvmultinomial, envir = environment())

  nobs <- dataList$nobs
  init_param <- vector("list", length = rstarts)

  for(i in seq_len(rstarts)) {

    init_param[[i]] <- list()

    # Initial values for multinomial items:
    if(any_multinomial) {

      for(j in seq_len(nmultinomial)) {

        name <- multinomial_names[j]
        sds <- sqrt((1-pi_hat_list[[j]])/(nobs*pi_hat_list[[j]]))

        init_logs <- eta_hat_list[[j]] +
          rnorm(length(eta_hat_list[[j]]), 0, sds)
        init_logs[1, ] <- 0

        init_param[[i]][[name]] <- rbind(pi_hat_list[[j]],
                                         init_logs)
        dimnames(init_param[[i]][[name]]) <- dimnames(param[[name]])

      }

      if(any_mvmultinomial) {

        for(j in seq_len(npairs)) {
          dims <- dim(param[[loginter_names[[j]]]])
          init_param[[i]][[loginter_names[[j]]]] <- matrix(
            0,
            nrow = dims[1],
            ncol = dims[2]
          )
          dimnames(init_param[[i]][[loginter_names[[j]]]]) <-
            dimnames(param[[loginter_names[[j]]]])
        }

      }

    }

  }

  return(init_param)

}

#### Functions for conditional likelihood transformations ####

transformations_multinomial_lca <- function(trans, dataList) {

  list2env(dataList, envir = environment())
  list2env(multinomial, envir = environment())
  list2env(mvmultinomial, envir = environment())

  npatterns <- dataList$npatterns
  nclasses <- dataList$nclasses
  transforms <- list()
  k <- 1L

  # Conditional item likelihoods (multinomial):
  if(any_multinomial) {

    if(!any_mvmultinomial) removed_multinomial <- character(0L)

    multinomial_softmax_names <- multinomial_names[
      !(multinomial_names %in% removed_multinomial)
    ]

    # Softmax transformations for ordinary multinomial items. Probabilities
    # occupy the first K rows and log parameters the following K rows.
    for(name in multinomial_softmax_names) {

      j <- match(name, multinomial_names)
      prob_rows <- multinomial_prob_rows[[j]]
      log_rows <- multinomial_log_rows[[j]]

      for(i in seq_len(nclasses)) {

        transforms[[k]] <- list(
          transform = "softmax",
          parameters_in = list(trans[[name]][log_rows, i]),
          parameters_out = list(trans[[name]][prob_rows, i])
        )
        k <- k+1L

      }

    }

    # Model for the joint probabilities:
    if(any_mvmultinomial) {

      for(j in seq_len(njoints)) {

        joint_name <- paste(indep_pairs_list[[j]], collapse = ".")
        joint_K <- new_K[joint_name]
        joint_prob_rows <- seq_len(joint_K)
        joint_log_rows <- joint_K + seq_len(joint_K)

        mains_names <- indep_pairs_list[[j]]
        mains <- lapply(mains_names, FUN = function(name) {
          item_j <- match(name, multinomial_names)
          trans[[name]][multinomial_log_rows[[item_j]], , drop = FALSE]
        })
        names(mains) <- mains_names

        inters_lognames <- apply(indep_pairs[[j]], MARGIN = 1,
                                 FUN = \(x) paste("log_", x, sep = "",
                                                  collapse = "x"))
        inters <- trans[inters_lognames]

        orderings <- joint_orderings[[j]][, indep_pairs_list[[j]],
                                           drop = FALSE]

        for(i in seq_len(nclasses)) {

          mains_effects <- lapply(mains, FUN = \(x) x[, i])
          for(l in mains_names) {
            mains_effects[[l]] <- mains_effects[[l]][orderings[, l]]
          }

          inters_effects <- vector("list", length = length(inters_lognames))
          for(l in seq_len(nrow(indep_pairs[[j]]))) {
            rows <- orderings[, indep_pairs[[j]][l, 1]]
            cols <- orderings[, indep_pairs[[j]][l, 2]]
            inters_effects[[l]] <- inters[[l]][cbind(rows, cols)]
          }

          pars_out <- trans[[joint_name]][joint_log_rows, i]
          transforms[[k]] <- list(
            transform = "sum_vectors",
            parameters_in = c(mains_effects, inters_effects),
            parameters_out = list(pars_out)
          )
          k <- k+1L

          pars_in_softmax <- trans[[joint_name]][joint_log_rows, i]
          pars_out_softmax <- trans[[joint_name]][joint_prob_rows, i]
          transforms[[k]] <- list(
            transform = "softmax",
            parameters_in = list(pars_in_softmax),
            parameters_out = list(pars_out_softmax)
          )
          k <- k+1L

          # Marginal probabilities for the variables involved in the joint:
          for(lprob in indep_pairs_list[[j]]) {

            item_j <- match(lprob, multinomial_names)
            prob_rows <- multinomial_prob_rows[[item_j]]
            group_level <- split(pars_out_softmax, orderings[, lprob])
            input <- do.call(Map, c(list(f = c), group_level))

            transforms[[k]] <- list(
              transform = "sum_vectors",
              parameters_in = input,
              parameters_out = list(trans[[lprob]][prob_rows, i])
            )
            k <- k+1L

          }

        }

      }

      # For a partially observed block, sum the probabilities of the complete
      # cells consistent with its observed items. A wholly missing block is skipped.
      partial_cells <- mvmultinomial$partial_cells
      for(name in names(partial_cells)) {
        for(p in seq_along(partial_cells[[name]])) {
          transforms[[k]] <- list(
            transform = "sum_vectors",
            parameters_in = lapply(partial_cells[[name]][[p]], function(r) trans[[name]][r, ]),
            parameters_out = list(trans[[name]][2L*new_K[name] + p, ])
          )
          k <- k+1L
        }
      }
      likelihood_names <- colnames(patterns_mvmultinomial_recoded)
      likelihood_probs <- lapply(likelihood_names, FUN = function(name) {

        K_name <- new_K[name]
        rows <- c(seq_len(K_name), 2L*K_name + seq_along(partial_cells[[name]]))
        trans[[name]][rows, , drop = FALSE]

      })
      names(likelihood_probs) <- likelihood_names

      transforms[[k]] <- list(
        transform = "multinomial",
        parameters_in = list(likelihood_probs, trans$loglik),
        parameters_out = list(trans$loglik),
        extra = list(y = patterns_mvmultinomial_recoded,
                     S = npatterns, J = new_J,
                     I = nclasses, K = vapply(likelihood_probs, nrow, integer(1L)))
      )
      k <- k+1L

    } else {

      K <- unlist(lapply(multinomial_factor_levels, FUN = length))
      item_probs <- lapply(seq_len(nmultinomial), FUN = function(j) {
        trans[[multinomial_names[j]]][multinomial_prob_rows[[j]], ,
                                      drop = FALSE]
      })
      names(item_probs) <- multinomial_names

      transforms[[k]] <- list(
        transform = "multinomial",
        parameters_in = list(item_probs, trans$loglik),
        parameters_out = list(trans$loglik),
        extra = list(y = patterns_multinomial, S = npatterns,
                     J = nmultinomial, I = nclasses, K = K)
      )
      k <- k+1L

    }

  }

  return(transforms)

}
