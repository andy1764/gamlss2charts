# Informative errors/warnings, and the cases-vs-controls (refdata != newdata) use.

test_that("unseen level of a NON-rm.term factor errors informatively (gamlss)", {
  skip_if_not_installed("gamlss")
  d <- split_site(sim_site_normal(extra_factor = TRUE))
  fitB <- gamlss(y ~ x + z + site, sigma.formula = ~1, family = NO, data = d$train, trace = FALSE)
  nd <- d$new
  nd$z <- "D"   # level not seen in the fit, and NOT the batch term
  # message should name the offending factor and mention its unseen level
  expect_error(
    predict_score(fitB, newdata = nd, refdata = nd, type = "cent", adjust = TRUE,
                  rm.term = "site", newformula = y ~ offset(mu), which.params = "mu",
                  traindata = d$train),
    regexp = "has new level"
  )
})

test_that("rm.term with adjust=FALSE warns (removed but not re-estimated)", {
  skip_if_not_installed("gamlss2")
  d <- split_site(sim_site_normal())
  fitB <- gamlss2(y ~ x + site | 1, family = NO, data = d$train)
  expect_warning(
    predict_score(fitB, newdata = d$new, refdata = d$new, type = "cent", adjust = FALSE,
                  rm.term = "site", which.params = "mu"),
    regexp = "adjust = FALSE"
  )
})

test_that("Cases & controls: newdata (patients) differs from refdata (controls)", {
  skip_if_not_installed("gamlss2")
  d <- split_site(sim_site_normal())
  set.seed(2)
  idx <- sample(nrow(d$new), 150, replace = TRUE)   # different size than the controls
  patients <- d$new[idx, ]
  patients$y <- patients$y + rnorm(150, 0, 0.75)     # + patient noise
  rownames(patients) <- NULL

  fitA  <- gamlss2(y ~ x + site | 1, family = NO, data = d$full)
  centA <- fitA$family$cdf(patients$y, par = predict(fitA, newdata = patients, type = "parameter"))
  fitB  <- gamlss2(y ~ x + site | 1, family = NO, data = d$train)
  centB <- predict_score(fitB, newdata = patients, refdata = d$new, type = "cent",
                         adjust = TRUE, rm.term = "site",
                         newformula = y ~ offset(mu), which.params = "mu")
  expect_equal(length(centB), nrow(patients))   # scores follow newdata, not refdata
  expect_agree(centA, centB)
})

test_that("character rm.term column scores the same as a factor", {
  skip_if_not_installed("gamlss")
  skip_if_not_installed("gamlss2")
  d <- split_site(sim_site_normal())
  nd_chr <- d$new
  nd_chr$site <- as.character(nd_chr$site)
  score <- function(fit, nd, ...)
    predict_score(fit, newdata = nd, type = "cent", rm.term = "site", ...)

  fit1 <- gamlss(y ~ x + site, sigma.formula = ~1, family = NO, data = d$train, trace = FALSE)
  expect_equal(suppressWarnings(score(fit1, nd_chr, traindata = d$train)),
               suppressWarnings(score(fit1, d$new, traindata = d$train)))

  fit2 <- gamlss2(y ~ x + site | 1, family = NO, data = d$train)
  expect_equal(score(fit2, nd_chr), score(fit2, d$new))
})

test_that("newdata rm.term level missing from refdata errors (character column)", {
  skip_if_not_installed("gamlss2")
  d <- split_site(sim_site_normal())
  fit2 <- gamlss2(y ~ x + site | 1, family = NO, data = d$train)
  nd <- d$new;    nd$site <- "siteNEW"
  rd <- d$new;    rd$site <- "siteOTHER"
  expect_error(predict_score(fit2, newdata = nd, refdata = rd, rm.term = "site"),
               regexp = "present in refdata: siteNEW")
})

test_that("adjust=FALSE gamlss: every type works, any link (inverse sigma link)", {
  skip_if_not_installed("gamlss")
  d <- split_site(sim_site_normal())
  fit <- gamlss(y ~ x, sigma.formula = ~ x, family = NO(sigma.link = "inverse"),
                data = d$train, trace = FALSE)
  score <- function(type)
    predict_score(fit, newdata = d$train, type = type, adjust = FALSE, traindata = d$train)

  # without rm.term, scoring the training data reproduces the fitted values
  par <- score("parameter")
  expect_s3_class(par, "data.frame")
  expect_equal(par$mu, fitted(fit, "mu"), ignore_attr = TRUE)
  expect_equal(par$sigma, fitted(fit, "sigma"), ignore_attr = TRUE)
  expect_equal(score("resid"), d$train$y - par$mu)
  expect_equal(score("zscore"), (d$train$y - par$mu) / par$sigma)
  expect_equal(score("cent"), pNO(d$train$y, par$mu, par$sigma))
  expect_equal(score("quantile"), qnorm(score("cent")))
})

test_that("list method: adjust=FALSE scores match the fitted gamlss2 model", {
  skip_if_not_installed("gamlss2")
  d <- split_site(sim_site_normal())
  fit <- gamlss2(y ~ x | x, family = NO, data = d$train)
  par <- predict(fit, newdata = d$new, type = "parameter")
  lnk <- predict(fit, newdata = d$new, type = "link")
  score <- function(type)
    predict_score(list(new = lnk), newdata = d$new, feat = "y", family = "NO",
                  type = type, adjust = FALSE)
  expect_equal(score("cent"), fit$family$cdf(y = d$new$y, par = par))
  expect_equal(score("resid"), d$new$y - par$mu)
})
