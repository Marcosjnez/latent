# Author: Marcos Jimenez
# Modification date: 13/09/2026

#' Sorted Parameter Structures for Inspection
#'
#' @param fit A fitted llca, lcfa, lefa, or lrotate result.
#'
#' @return A list with four elements: \code{parameters},
#'   \code{transformed_pars}, \code{param}, and \code{trans}. These are copies
#'   of the corresponding estimate and label structures, not a fitted object.
#'   Original labels and factor/class names travel with their entries. The
#'   \code{order} and \code{signs} attributes describe the display permutation
#'   and signs for use by \code{latInspect()}; nothing is stored in fit.
#'
#' @details
#' Classes are ordered by decreasing frequency-weighted posterior size.
#' Factors are ordered by decreasing \code{colSums(lambda^2)*diag(latent_cov)}
#' and oriented so their largest absolute loading is positive. Ties retain the
#' original order. Fixed modeled CFA loadings retain their specified order and
#' signs. Target rotations and components selecting factors retain factor order.
#' The original multinomial reference class and all parameter labels are kept.
#'
#' @examples
#' set.seed(18)
#' fit <- lca(data = values, nclasses = 2L, multinomial = names(values),
#'            control = list(rstarts = 1L, cores = 1L))
#' sorted <- sort_latent(fit)
#' attr(sorted, "order")
#'
#' @export
sort_latent <- function(fit) {

  if(!inherits(fit, "latent")) {
    stop("fit must inherit from class 'latent'.")
  }

  result <- list(parameters = fit@parameters,
                 transformed_pars = fit@transformed_pars,
                 param = fit@modelInfo$param,
                 trans = fit@modelInfo$trans)
  orderings <- NULL
  signs <- list()

  if(length(fit@transformed_pars) == 0L) {
    #### Result ####
    return(result)
  }

  if(inherits(fit, "llca")) {

    index <- .llca_order(.llca_posterior(fit), .llca_weights(fit))
    return(.sort_llca_blocks(fit, result, index))

  } else {

    rotation <- !is.null(fit@modelInfo$data_param$X_group)
    data_param <- if(rotation) fit@modelInfo$data_param else fit@dataList$data_param
    if(is.null(data_param$lambda_group)) {
      #### Result ####
      return(result)
    }
    # Fixed markers are identification choices, not reporting indeterminacies.
    if(!rotation && inherits(fit@dataList$LAV, "lavaan")) {
      tab <- lavaan::parTable(fit@dataList$LAV)
      if(any(tab$op == "=~" & !is.na(tab$free) & tab$free == 0L)) {
        #### Result ####
        return(result)
      }
    }

    reorder <- TRUE
    if(rotation) {
      specification <- fit@dataList$rotation_spec
      if(is.null(specification)) specification <- fit@dataList$rotation
      criteria <- if(is.character(specification)) specification else names(specification)
      reorder <- !any(criteria %in% c("target", "xtarget"))
      components <- if(is.character(specification)) rep(list(list()), length(criteria)) else specification
      for(component in components) {
        factors <- if("factors" %in% names(component)) component$factors else fit@dataList$args$factors
        if(!is.null(factors)) reorder <- FALSE
      }
    }

    orderings <- vector("list", length(data_param$lambda_group))
    for(i in seq_along(data_param$lambda_group)) {
      lambda_name <- data_param$lambda_group[i]
      psi_name <- data_param$psi_group[i]
      latent_cov_name <- if(is.null(data_param$latent_cov_group)) {
        psi_name
      } else {
        data_param$latent_cov_group[i]
      }
      alpha_name <- data_param$alpha_group[i]
      latent_means_name <- if(is.null(data_param$latent_means_group)) {
        alpha_name
      } else {
        data_param$latent_means_group[i]
      }
      B_name <- if(!is.null(data_param$B_group) &&
                   data_param$B_group[i] %in% names(fit@transformed_pars)) {
        data_param$B_group[i]
      } else {
        character(0L)
      }
      A_name <- if(!is.null(data_param$A_group) &&
                   data_param$A_group[i] %in% names(fit@transformed_pars)) {
        data_param$A_group[i]
      } else {
        character(0L)
      }
      lambda <- fit@transformed_pars[[lambda_name]]
      latent_cov <- fit@transformed_pars[[latent_cov_name]]
      q <- ncol(lambda)
      if(!is.matrix(lambda) || !is.numeric(lambda) || any(!is.finite(lambda)) ||
         !is.matrix(latent_cov) || !is.numeric(latent_cov) ||
         any(!is.finite(latent_cov)) || length(q) != 1L || q < 1L ||
         !identical(dim(latent_cov), c(q, q))) {
        stop("Invalid factor loading/covariance blocks for sorting.")
      }
      if(any(diag(latent_cov) < 0)) {
        warning("A negative factor variance was found; sorting does not repair the solution.")
      }
      contribution <- colSums(lambda^2)*diag(latent_cov)
      if(any(!is.finite(contribution))) stop("Non-finite factor contributions.")
      index <- if(reorder) order(-contribution, seq_len(q)) else seq_len(q)
      largest <- lambda[cbind(max.col(t(abs(lambda)), ties.method = "first"), seq_len(q))]
      direction <- ifelse(largest[index] < 0, -1, 1)
      orderings[[i]] <- index
      X_name <- if(rotation) data_param$X_group[i] else data_param$xpsi_group[i]
      # Packed Cholesky coordinates belong to the original factor order.
      if(length(X_name) && !is.matrix(result$trans[[X_name]])) {
        X_name <- character(0L)
      }
      Xinv_name <- if(rotation) data_param$Xinv_group[i] else character(0L)
      covariance_names <- unique(c(psi_name, latent_cov_name))
      factor_row_blocks <- unique(c(alpha_name, latent_means_name,
                                    data_param$Gamma_group[i],
                                    data_param$latent_slopes_group[i]))
      structural_names <- unique(c(B_name, A_name))
      row_factor_names <- unique(c(covariance_names, factor_row_blocks,
                                   structural_names, Xinv_name))
      column_factor_names <- unique(c(lambda_name, covariance_names,
                                      structural_names, X_name))
      blocks <- intersect(unique(c(lambda_name, covariance_names, factor_row_blocks,
                                   structural_names, X_name, Xinv_name)),
                          names(result$transformed_pars))

      for(nm in blocks) {
        x <- result$transformed_pars[[nm]]
        rows <- if(nm %in% row_factor_names) index else seq_len(nrow(x))
        columns <- if(nm %in% column_factor_names) index else seq_len(ncol(x))
        row_sign <- if(nm %in% row_factor_names) {
          direction
        } else {
          rep(1, length(rows))
        }
        column_sign <- if(nm %in% column_factor_names) {
          direction
        } else {
          rep(1, length(columns))
        }
        multiplier <- outer(row_sign, column_sign)
        signs[[nm]] <- multiplier

        for(part in names(result)) {
          if(!(nm %in% names(result[[part]]))) next
          x <- result[[part]][[nm]][rows, columns, drop = FALSE]
          if(part %in% c("parameters", "transformed_pars")) {
            x <- x*multiplier
          } else if(part == "param") {
            # Sign numeric fixed values, never turn labels into new aliases.
            numeric_values <- suppressWarnings(as.numeric(x))
            fixed <- is.finite(numeric_values) & c(multiplier) < 0
            x[fixed] <- -numeric_values[fixed]
          }
          result[[part]][[nm]] <- x
        }
      }
    }

  }

  attr(result, "order") <- orderings
  attr(result, "signs") <- signs

  #### Result ####

  return(result)

}

# Weights and posteriors refer to patterns in LCA and to visits in an HMM.
.llca_weights <- function(fit) {
  data <- fit@dataList
  if(is.null(data$lengths)) return(as.numeric(data$pattern_weights))
  rep(data$trajectory_weights, data$lengths)
}

.llca_posterior <- function(fit) {
  if(!is.null(fit@dataList$lengths)) return(.hmm_quantities(fit, "smoothed"))
  logposterior <- fit@Optim$outputs$estimators$matrices[[1L]][[1L]]
  exp(matrix(logposterior, nrow = fit@dataList$npatterns))
}

.llca_order <- function(posterior, weights) {
  if(nrow(posterior) != length(weights) || any(!is.finite(weights)) ||
     any(weights < 0) || sum(weights) <= 0) {
    stop("Invalid posterior probabilities or pattern weights for sorting.")
  }
  if(any(!is.finite(posterior)) || any(abs(rowSums(posterior)-1) > 1e-06)) {
    stop("Posterior probabilities must be finite and sum to one.")
  }
  order(-colSums(posterior*weights), seq_len(ncol(posterior)))
}

.sort_llca_blocks <- function(fit, result, index) {
  q <- length(index)
  blocks <- unique(c("beta", "theta", "class", "loglik",
                     fit@dataList$gaussian$gaussian_names,
                     fit@dataList$mvgaussian$mvgaussian_names,
                     fit@dataList$multinomial$multinomial_names,
                     names(fit@dataList$mvmultinomial$indep_pairs_list)))

  for(part in names(result)) {
    for(nm in intersect(blocks, names(result[[part]]))) {
      x <- result[[part]][[nm]]
      if(!is.matrix(x) || ncol(x) != q) {
        stop("A class-specific parameter block has incompatible dimensions.")
      }
      result[[part]][[nm]] <- x[, index, drop = FALSE]
    }
    if(!is.null(fit@dataList$lengths)) {
      for(nm in intersect(c("transition", "logtransition", "transition_beta"), names(result[[part]]))) {
        x <- result[[part]][[nm]]
        result[[part]][[nm]] <- if(is.matrix(x)) x[index, index, drop = FALSE] else {
          x[index, index, , drop = FALSE]
        }
      }
    }
    # Covariance blocks have a class-specific name, not a class axis.
    sigma <- fit@dataList$mvgaussian$sigma_names
    if(length(sigma) == q) {
      block_names <- names(result[[part]])
      present <- intersect(sigma, block_names)
      block_names[match(present, block_names)] <- intersect(sigma[index], present)
      result[[part]] <- result[[part]][block_names]
    }
  }
  attr(result, "order") <- index
  attr(result, "signs") <- list()
  result
}
