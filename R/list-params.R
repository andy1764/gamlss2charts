# Internal helpers for the predict_score.list method

# ---- internal: supplied parameters as link-scale columns ---------------------
# Coerce `p` (data.frame, named list or matrix) to a data.frame with one column
# per family parameter, in the family's order; extra elements (e.g. predictAll's
# `y`) are dropped. `scale = "response"` maps each column through its link.
.list_params <- function(p, fam, n, what, scale) {
  if (is.null(p))
    stop("`object$", what, "` is missing: supply the parameters for ",
         if (what == "new") "newdata" else "refdata", ".")
  if (is.matrix(p)) p <- as.data.frame(p)
  p <- as.list(p)
  miss <- setdiff(fam$names, names(p))
  if (length(miss))
    stop("`object$", what, "` is missing parameter(s) ", paste(miss, collapse = ", "),
         " of the ", fam$family, " family.")
  p <- p[fam$names]
  len <- lengths(p)
  if (any(len != n))
    stop("`object$", what, "` has ", paste(unique(len), collapse = "/"), " rows but ",
         if (what == "new") "newdata" else "refdata", " has ", n, ".")
  if (scale == "response")
    p <- lapply(stats::setNames(nm = fam$names), function(x)
      gamlss.dist::make.link.gamlss(fam$links[[x]])$linkfun(p[[x]]))
  as.data.frame(p)
}
