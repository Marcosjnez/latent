# The covariates at each departing visit describe the move to its successor.
.hmm_transition_setup <- function(d, formula) {
  destinations <- seq_len(nrow(d$data))[-d$initial_rows]
  data <- d$data[destinations - 1L, , drop = FALSE]
  terms <- stats::terms(formula, data = data)
  if(length(attr(terms, "offset"))) stop("Offsets are not supported in transition formulas.")
  if(!length(attr(terms, "term.labels"))) {
    if(attr(terms, "intercept") == 1L) return(d)
    stop("Use transition = ~ 1 for a common matrix, or supply transition predictors.")
  }
  frame <- stats::model.frame(terms, data, na.action = stats::na.pass, drop.unused.levels = TRUE)
  X <- stats::model.matrix(terms, frame)
  if(nrow(X) != length(destinations) || any(!is.finite(X))) {
    stop("Transition predictors must be observed and finite at every departing visit.")
  }

  # Store one fitted matrix for each distinct design row.
  patterns <- make_patterns(as.data.frame(unname(X)), any_continuous = FALSE)
  d$transition_design <- X[patterns$full2short, , drop = FALSE]
  rownames(d$transition_design) <- patterns$pattern_names
  d$transition_index <- rep.int(1L, nrow(d$data))
  d$transition_index[destinations] <- patterns$short2full
  d$transition_terms <- attr(frame, "terms")
  d$transition_levels <- stats::.getXlevels(d$transition_terms, frame)
  d$transition_contrasts <- attr(X, "contrasts")
  d$variables <- union(d$variables, intersect(all.vars(terms), names(data)))
  d
}

.hmm_transition_design <- function(dataList, newdata) {
  if(!is.data.frame(newdata) || !nrow(newdata)) stop("newdata must be a nonempty data frame.")
  terms <- dataList$transition_terms
  missing <- setdiff(intersect(all.vars(terms), names(dataList$data)), names(newdata))
  if(length(missing)) stop("Missing transition predictors in newdata: ", paste(missing, collapse = ", "))
  frame <- stats::model.frame(terms, newdata, xlev = dataList$transition_levels,
                              na.action = stats::na.pass)
  stats::.checkMFClasses(attr(terms, "dataClasses"), frame)
  X <- stats::model.matrix(terms, frame, contrasts.arg = dataList$transition_contrasts)
  if(nrow(X) != nrow(newdata) || any(!is.finite(X)) ||
     !identical(colnames(X), colnames(dataList$transition_design))) {
    stop("newdata must supply valid values for the fitted transition predictors.")
  }
  X
}
