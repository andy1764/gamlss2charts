# Internal helpers for the predict_score.gamlss method

# ---- internal: batch-baseline offsets for the gamlss method ------------------
# Per-parameter link-scale predictions with `rm.term` dropped, via predict.gamlss.
# Needs the fitting data: found from the model call, or passed as `traindata`.
.pop_offset_gamlss <- function(object, scoredata, rm.term, params, traindata = NULL) {
  # Keep only the variables the model actually uses
  model_vars <- unique(unlist(lapply(params, function(p)
    all.vars(object[[paste0(p, ".formula")]]))))
  scoredata <- scoredata[, intersect(model_vars, names(scoredata)), drop = FALSE]

  #loop over moments
  out <- lapply(params, function(p) {
    fo <- object[[paste0(p, ".formula")]]
    drop_term <- !is.null(rm.term) && !is.null(fo) && rm.term %in% all.vars(fo)
    #eval if rm.term is present
    if (drop_term) {
      #use training data to predict without rm.term
      args <- list(object, what = p, newdata = scoredata, type = "terms")
      if (!is.null(traindata)) args$data <- traindata
      tm <- do.call(predict, args)
      ic <- attr(tm, "constant"); if (is.null(ic)) ic <- 0 #intercept constant
      # drop only columns whose variables include rm.term (matches "random(site)"
      # and "site", but not look-alikes such as "prestige_site")
      drop <- vapply(colnames(tm), function(cn) {
        v <- tryCatch(all.vars(stats::reformulate(cn)), error = function(e) character(0))
        rm.term %in% v
      }, logical(1))
      ic <- ic - .term_centring_gamlss(object, p, colnames(tm)[drop])
      ic + rowSums(tm[, !drop, drop = FALSE]) #add back preserved cols
    } else {
      #use training data to predict
      args <- list(object, what = p, newdata = scoredata, type = "link")
      if (!is.null(traindata)) args$data <- traindata
      as.numeric(do.call(predict, args))
    }
  })
  as.data.frame(setNames(out, params))
}

# ---- internal: centring constant of dropped parametric terms -----------------
# type = "terms" centres each term over the fitting sample, so dropping its column
# leaves it at the sample mean. Subtracting this zeroes its columns, as gamlss2 does.
.term_centring_gamlss <- function(object, p, labs) {
  X  <- object[[paste0(p, ".x")]]
  tl <- attr(terms(object[[paste0(p, ".formula")]]), "term.labels")
  cols <- attr(X, "assign") %in% match(labs, tl)
  if (!any(cols)) return(0)
  cf <- coef(object, p)[colnames(X)[cols]]
  cf[is.na(cf)] <- 0
  sum(colMeans(X[, cols, drop = FALSE]) * cf)
}

# ---- internal: levels of the batch column ------------------------------------
# Observed values of `rm.term`, so character columns work as well as factors.
.rm_levels <- function(data, rm.term) {
  unique(as.character(stats::na.omit(data[[rm.term]])))
}

# Every rm.term level in newdata must appear in refdata.
.check_ref_levels <- function(newdata, refdata, rm.term) {
  if (is.null(rm.term)) return(invisible())
  miss <- setdiff(.rm_levels(newdata, rm.term), .rm_levels(refdata, rm.term))
  if (length(miss))
    stop("Not all levels of rm.term in newdata are present in refdata: ",
         paste(miss, collapse = ", "))
}

# With adjust = TRUE, newdata and refdata must share one rm.term level: the
# adjustment model estimates a single shift for that batch.
.check_single_batch <- function(newdata, refdata, rm.term) {
  if (is.null(rm.term)) return(invisible())
  for (nm in c("newdata", "refdata"))
    if (!rm.term %in% names(get(nm)))
      stop("`rm.term` ('", rm.term, "') is not a column of ", nm, ".")
  new_lv <- unique(as.character(newdata[[rm.term]]))
  ref_lv <- unique(as.character(refdata[[rm.term]]))
  if (length(new_lv) != 1L || length(ref_lv) != 1L || !identical(new_lv, ref_lv))
    stop("with adjust = TRUE, `rm.term` ('", rm.term, "') must be a single ",
         "batch level shared by newdata and refdata (the adjustment estimates ",
         "one shift for that batch). newdata level(s): ",
         paste(new_lv, collapse = ", "), "; refdata level(s): ",
         paste(ref_lv, collapse = ", "), ".")
}
