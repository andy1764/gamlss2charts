#' Get GAMLSS-based scores for new data, using gamlss2 fit
#'
#' Compute scores on new data based on a gamlss2/gamlss fit. Gets scores for
#' new data input as `newdata`. If specified, fits an adjustment model for
#' the new dataset (e.g. adjusting for batch effects). Adjustment model is fit
#' using reference data input as `refdata` and specified in `newformula`.
#'
#' @param object Object of class `gamlss2`, `gamlss`, or a `list` of params.
#'   See details
#' @param newdata Data frame containing new observations
#' @param refdata Data frame containing reference observations, typically
#'   healthy individuals. Can overlap with `newdata`. If NULL, uses newdata
#' @param rm.term String indicating factor to remove from original model fit,
#'   usually a batch variable (e.g. setting random effects to zero). Not used by
#'   the `list` method, whose parameters should already exclude it.
#' @param adjust Whether to fit adjustment parameters on the new data (e.g.
#'   getting batch adjustments for a new site)
#' @param which.params Parameters to adjust. If `NULL` (the default) AND
#'  `newformula` is also `NULL`, defaults to the moments that contain
#'  `rm.term`, or every moment if `rm.term` is `NULL`. Ignored if `newformula`
#'  is specified.
#' @param newformula If `adjust=TRUE`, adjustment fit uses this formula. If
#'  `NULL` (recommended), it is derived automatically from `which.params` or
#'  `rm.term`. If specified, overrides automatic generation. See Details.
#' @param type Type of score to compute. See Details
#' @param traindata Data originally used to fit `object` (`gamlss` method only).
#'   Needed when \link[gamlss]{predict.gamlss} cannot find it from the model's
#'   call, e.g. when the fit was made inside a function. See Details.
#' @param feat Name of the outcome column in `newdata` and `refdata` (`list`
#'   method only).
#' @param family Distribution family of the supplied parameters, as a function,
#'   family object or name, e.g. `GG`, `GG()` or `"GG"` (`list` method only).
#' @param scale Scale of the supplied parameters: `"link"` (default) or
#'   `"response"` (`list` method only). See Details.
#'
#' @return Vector of scores of length equal to number of rows in `newdata`
#' @export
#'
#' @details
#' When `adjust=FALSE`, essentially the same as \link[gamlss2]{predict.gamlss2}
#' or \link[gamlss]{predict.gamlss}. When `adjust=TRUE`, estimates an adjustment
#' model using `refdata`. By default, the adjustment model includes all model
#' parameters that originally included `rm.term` (usually a batch
#' variable) or the parameters specified via `which.params`. A formula can be
#' supplied via `newformula`, but this should be done with caution.
#'
#' For \link[gamlss]{gamlss} fits, every term involving
#' `rm.term` is dropped from the predictions: a random effect is set to the
#' population mean (0), and a fixed factor's coded columns are set to zero (its
#' reference level under the default treatment contrasts), as the
#' \link[gamlss2]{gamlss2} method does for main effects. With `adjust=TRUE` the
#' site-specific shift is then estimated by the adjustment model. If
#' `newdata` contains levels of `rm.term` that were seen in training, their
#' fitted effects are still dropped, and with `adjust = TRUE` the shift is
#' re-estimated from `newdata` as if they were a new batch.
#'
#' The \link[gamlss]{gamlss} method predicts through \link[gamlss]{predict.gamlss},
#' which refits smooth terms and so needs the original fitting data. It is found
#' from the model's call, or can be passed as `traindata`. To score a
#' \link[gamlss]{gamlss} fit without the original data, predict its parameters
#' elsewhere and pass them as a `list` (see below).
#'
#' Lists of parameters can be provided as `object`. `object$new` holds the
#' parameters for `newdata`, and `object$ref` those for `refdata` (needed when
#' `refdata` is given with `adjust=TRUE`). Each is a data frame or named list
#' with one element per parameter of `family`, named as in the family (e.g.
#' `mu`, `sigma`, `nu`), and one value per row of the matching data; other
#' elements are ignored. Parameters are on the link scale by default; set
#' `scale="response"` for parameters on their natural scale, such as the output
#' of \link[gamlss]{predictAll}. **The parameters should already exclude the batch**
#' **effect**, so the list method has no `rm.term`, and by default it adjusts every
#' parameter.
#'
#' For `type="cent"`, this is called out-of-sample centile scoring.
#' `type="resid"` returns the residuals and `type="zscore"` returns z-scores.
#' `type="quantile"` returns the quantile residuals (matching centile scores to
#' an N(0,1) distribution). `type="parameter"` returns the fitted parameters.
#' `type="logLik"` returns the log-likelihood of `newdata` under the scored
#' parameters, summed over observations. `type="model"` returns the fitted
#' adjustment model and requires `adjust=TRUE`. The latter two `type`s are
#' currently implemented for the `gamlss2` and `list` methods only.
#'
#' @rdname predict_score
#' @examples
#' train <- iris[1:100,]
#' train$Species <- droplevels(train$Species)
#' ft <- gamlss2(Sepal.Length ~ Sepal.Width + Species | Species,
#'   family = BCCG(), data = train)
#' predict_score(ft, iris[-(1:100),], rm.term = "Species") |> hist()
#'
#' # example for gamlss
#' if (require("gamlss")) {
#'   train <- iris[1:100,]
#'   train$Species <- droplevels(train$Species)
#'   ft <- gamlss(Sepal.Length ~ Sepal.Width + Species, ~ Species,
#'     family = BCCG(), data = train)
#'   predict_score(ft, iris[-(1:100),], rm.term = "Species") |> hist()
#' }
#'
#' @references Bethlehem, R. A. I., Seidlitz, J., White, S. R., Vogel, J. W., Anderson, K. M., Adamson, C., Adler, S., Alexopoulos, G. S., Anagnostou, E., Areces-Gonzalez, A., Astle, D. E., Auyeung, B., Ayub, M., Bae, J., Ball, G., Baron-Cohen, S., Beare, R., Bedford, S. A., Benegal, V., … Alexander-Bloch, A. F. (2022). Brain charts for the human lifespan. Nature, 604(7906), Article 7906. https://doi.org/10.1038/s41586-022-04554-y
#'
#' Dinga, R., Fraza, C. J., Bayer, J. M. M., Kia, S. M., Beckmann, C. F., & Marquand, A. F. (2021). Normative modeling of neuroimaging data using generalized additive models of location scale and shape (p. 2021.06.14.448106). bioRxiv. https://doi.org/10.1101/2021.06.14.448106
# S3 generic. Dispatches on the class of `object` to one of the three methods
# below (.gamlss2, .gamlss, or .list). `...` forwards all other arguments.
predict_score <- function(object, ...) UseMethod("predict_score")

#' @rdname predict_score
#' @export
predict_score.gamlss2 <-
  function(object, newdata, refdata = NULL,
           # `type` default is the first element, "cent" (centile score).
           type = c("cent", "resid", "zscore", "quantile", "parameter", "logLik", "model"),
           rm.term = NULL, adjust = TRUE, which.params = NULL,
           newformula = NULL) {
    type = match.arg(type)
    if (type == "model" && !adjust)
      stop("type = \"model\" needs adjust = TRUE: no adjustment model is fit otherwise.")

    if (!is.null(rm.term) && !adjust) {
      warning("`rm.term` is set with `adjust = FALSE`: the '", rm.term, "' effect ",
              "is removed but not re-estimated/batch-adjusted for the new data.\n",
              "See predict_score() documentation details.")
    }

    if(object$family$family != "NO" & type == "zscore") {
      warning("Z-scores may not be valid for families other than NO")
    }

    feat <- all.vars(formula(object))[1]
    mterms <- c("Intercept", setdiff(all.vars(formula(object)), c(feat, rm.term)))
    spec <- .resolve_adjust_spec(.moment_formulas_gamlss2(object), which.params, rm.term)

    # Replace newformula and which.params with defaults
    if (is.null(newformula)) {
      newformula <- spec$newformula
      which.params <- spec$which.params
    } else {
      which.params <- spec$which.params
    }

    # include newdata factor levels to avoid errors
    if (!is.null(rm.term)) {
      for (par in which.params) {
        oldlevels <- object$xlevels[[par]][[rm.term]]
        newlevels <- setdiff(.rm_levels(newdata, rm.term), oldlevels)
        object$xlevels[[par]][[rm.term]] <- c(oldlevels, newlevels)
        object$mf.xlevels[[rm.term]] <- c(oldlevels, newlevels)
      }
    }

    if (adjust) {
      # Use newdata as reference data unless provided
      if (is.null(refdata)) {
        refdata <- newdata
      } else {
        #confirm all newdata levels are in refdata
        .check_ref_levels(newdata, refdata, rm.term)
      }

      .check_single_batch(newdata, refdata, rm.term)

      # Get offsets for refdata
      refdata$y <- refdata[[feat]]
      pred2 <- predict(object, newdata = refdata, type = "link", terms = mterms)
      refdata <- cbind(refdata, pred2)
      fit2 <- gamlss2(newformula, data = refdata, family = object$family)

      # Get offsets for newdata
      newdata$y <- newdata[[feat]]
      pred <- predict(object, newdata = newdata, type = "link", terms = mterms)
      newdata <- cbind(newdata, pred)

      # Apply fit2 estimates (shifts to the original parameters) to newdata
      shift <- predict(fit2, newdata = newdata, type = "link")
      # Apply shift and offset
      params <- family(fit2)$map2par(pred + shift)
    } else {
      params <- predict(object, newdata = newdata, type = "parameter", terms = mterms)
    }

    # Compute the requested score using the family's own distribution functions.
    switch(
      type,
      "cent" = object$family$cdf(newdata[,feat], par = params),        # CDF at y -> centile in [0,1]
      "resid" = newdata[,feat] - params[,1],                           # raw residual y - mu
      "zscore" = (newdata[,feat] - params[,1])/params[,2],             # (y - mu)/sigma
      "quantile" = object$family$rqres(newdata[,feat], par = params),  # (randomized) quantile residuals on N(0,1) scale
      "parameter" = params,                                            # the fitted parameters themselves
      "logLik" = sum(object$family$pdf(newdata[,feat], par = params, log = TRUE)),
      "model" = fit2
    )
  }

#' @rdname predict_score
#' @export
predict_score.gamlss <-
  function(object, newdata, refdata = NULL,
           type = c("cent", "resid", "zscore", "quantile", "parameter"),
           adjust = TRUE, rm.term = NULL,
           newformula = NULL,
           which.params = NULL,
           traindata = NULL) {
    type = match.arg(type)

    if (!is.null(rm.term) && !adjust) {
      warning("`rm.term` is set with `adjust = FALSE`: the '", rm.term, "' effect ",
              "is removed but not re-estimated/batch-adjusted for the new data.\n",
              "See predict_score() documentation details.")
    }

    if(object$family[1] != "NO" & type == "zscore") {
      warning("Z-scores may not be valid for families other than NO")
    }

    feat <- as.character(formula(object))[2]
    spec <- .resolve_adjust_spec(.moment_formulas_gamlss(object), which.params, rm.term)

    # Replace newformula and which.params with defaults
    if (is.null(newformula)) {
      newformula <- spec$newformula
      which.params <- spec$which.params
    } else {
      which.params <- spec$which.params
    }

    if (is.null(refdata)) {
      refdata <- newdata
    } else {
      #confirm all newdata levels are in refdata
      .check_ref_levels(newdata, refdata, rm.term)
    }

    # Informative error for unseen levels of a NON-rm.term factor
    known_levels <- list()
    for (p in object$parameters) {
      xl <- object[[paste0(p, ".xlevels")]]
      for (fv in setdiff(names(xl), rm.term))
        known_levels[[fv]] <- union(known_levels[[fv]], xl[[fv]])
    }
    for (fv in names(known_levels)) {
      for (nm in c("newdata", "refdata")) {
        d <- if (nm == "newdata") newdata else refdata
        if (fv %in% names(d)) {
          unseen <- setdiff(na.omit(as.character(unique(d[[fv]]))), known_levels[[fv]])
          if (length(unseen))
            stop("factor `", fv, "` in ", nm, " has new level", paste(unseen, collapse = ", "),
                 ". Only `rm.term` may introduce unseen levels.")
        }
      }
    }

    # Append unseen rm.term levels to each moment's xlevels so predict() accepts
    # them. A random(site) term never appears in *.xlevels, so it matches nothing.
    if (!is.null(rm.term)) {
      for (p in object$parameters) {
        slot <- paste0(p, ".xlevels")
        if (rm.term %in% names(object[[slot]])) {
          oldlevels <- object[[slot]][[rm.term]]
          newlevels <- setdiff(.rm_levels(refdata, rm.term), oldlevels)
          object[[slot]][[rm.term]] <- c(oldlevels, newlevels)
        }
      }
    }

    if (adjust) {
      .check_single_batch(newdata, refdata, rm.term)

      # get offsets for refdata and fit adjustment model
      off_ref <- .pop_offset_gamlss(object, refdata, rm.term, object$parameters,
                                    traindata)
      refdata <- cbind(refdata, off_ref)   # add mu/sigma... columns for the offsets
      refdata$y <- refdata[[feat]]         # `newformula` LHS is `y`
      fit2 <- gamlss2::gamlss2(newformula, data = refdata, family = object$family[1])

      # get offsets for newdata (same computation on the observations to score)
      off_new <- .pop_offset_gamlss(object, newdata, rm.term, object$parameters,
                                    traindata)
      newdata <- cbind(newdata, off_new)

      # apply fit2 estimates, which are shifts to the original parameters
      shift <- predict(fit2, newdata = newdata, type = "link")
      params <- family(fit2)$map2par(off_new + shift)
    } else {
      # No adjustment: every moment, with rm.term dropped as in the offsets above
      pnames <- object$parameters
      links <- as.list(.pop_offset_gamlss(object, newdata, rm.term, pnames, traindata))
      # Inverse link per moment; a data.frame like map2par() returns above
      params <- as.data.frame(lapply(setNames(nm = pnames), function(x)
        gamlss.dist::make.link.gamlss(object[[paste0(x, ".link")]])$linkinv(links[[x]])))
    }

    switch(
      type,
      "cent" = do.call(get(paste0("p", object$family[1])), c(list(q = newdata[,feat]), params)),
      "resid" = newdata[,feat] - params[,1],                          # raw residual y - mu
      # quantile residuals: push the CDF value through qnorm() to get an N(0,1)-scale value.
      "quantile" = qnorm(do.call(get(paste0("p", object$family[1])), c(list(q = newdata[,feat]), params))),
      "zscore" = (newdata[,feat] - params[,1])/params[,2],            # (y - mu)/sigma
      "parameter" = params
    )
  }

#' @rdname predict_score
#' @export
predict_score.list <-
  function(object, newdata, refdata = NULL, feat, family,
           type = c("cent", "resid", "zscore", "quantile", "parameter", "logLik", "model"),
           adjust = TRUE,
           newformula = NULL,
           which.params = NULL,
           scale = c("link", "response")) {
    type = match.arg(type)
    scale = match.arg(scale)
    if (type == "model" && !adjust)
      stop("type = \"model\" needs adjust = TRUE: no adjustment model is fit otherwise.")

    newdata$y <- newdata[[feat]]  # `newformula` LHS is `y`
    # gamlss2 family object (map2par/cdf/rqres/pdf), as gamlss2() builds it
    fam <- utils::getFromNamespace("complete_family", "gamlss2")(family)

    if(fam$family != "NO" & type == "zscore") {
      warning("Z-scores may not be valid for families other than NO")
    }

    # reformat to df of link-scale params, one column per family parameter, in order
    pred <- .list_params(object$new, fam, nrow(newdata), "new", scale)

    if (adjust) {
      if (is.null(refdata)) {
        if (!is.null(object$ref))
          stop("`object$ref` is given but `refdata` is not: pass the reference data ",
               "as `refdata`, or drop `object$ref`.")
        refdata <- newdata
        pred2 <- pred
      } else {
        refdata$y <- refdata[[feat]]
        pred2 <- .list_params(object$ref, fam, nrow(refdata), "ref", scale)
      }

      # Default: adjust every moment, as the other methods do without rm.term;
      # the rest are frozen with offset(p) - 1
      if (is.null(which.params)) which.params <- fam$names
      bad <- setdiff(which.params, fam$names)
      if (length(bad))
        stop("`which.params` has parameter(s) not in the ", fam$family, " family: ",
             paste(bad, collapse = ", "), ".")
      if (is.null(newformula))
        newformula <- .build_adjust_formula(fam$names, which.params)

      # get offsets for refdata and fit adjustment model
      refdata <- cbind(refdata, pred2)
      fit2 <- gamlss2::gamlss2(newformula, data = refdata, family = family)

      # get offsets for newdata
      newdata <- cbind(newdata, pred)

      # apply fit2 estimates, which are shifts to the original parameters
      shift <- predict(fit2, newdata = newdata, type = "link")
      params <- fit2$family$map2par(pred + shift[names(pred)])
    } else {
      # No adjustment: map the supplied link-scale params straight to natural scale.
      params <- fam$map2par(pred)
    }

    # Same scoring switch as the gamlss2 method.
    switch(
      type,
      "cent" = fam$cdf(y = newdata[,feat], par = params),
      "resid" = newdata[,feat] - params[,1],
      "zscore" = (newdata[,feat] - params[,1])/params[,2],
      "quantile" = fam$rqres(newdata[,feat], par = params),
      "parameter" = params,
      "logLik" = sum(fam$pdf(newdata[,feat], par = params, log = TRUE)),
      "model" = fit2
    )
  }
