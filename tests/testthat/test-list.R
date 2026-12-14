# predict_score.list() against the gamlss2 method. Given the same population
# (site-dropped) parameters, both fit the same adjustment model, so scores should
# agree exactly, not just up to sampling noise.

# Link-scale params with `site` dropped, as the gamlss2 method computes them.
# site is set to a training level only so model.frame() accepts the new site.
pop_link <- function(fit, nd, train, type = "link") {
  nd$site <- factor(levels(train$site)[1], levels = levels(train$site))
  predict(fit, newdata = nd, type = type, terms = c("Intercept", "x"))
}

setup_gg <- function() {
  d <- split_site(sim_site_gg())
  fit <- gamlss2(y ~ x + site | site, family = GG, data = d$train)
  ref <- d$new[1:200, ]
  list(d = d, fit = fit, ref = ref,
       obj = list(new = pop_link(fit, d$new, d$train), ref = pop_link(fit, ref, d$train)))
}

test_that("list method matches the gamlss2 method for adjust=TRUE", {
  skip_if_not_installed("gamlss2")
  dn <- split_site(sim_site_normal())
  fn <- gamlss2(y ~ x + site | site, family = NO, data = dn$train)
  s <- setup_gg()
  cases <- list(
    list(fit = fn, d = dn, fam = "NO"),
    list(fit = s$fit, d = s$d, fam = "GG"))
  for (cs in cases) for (wp in list("mu", c("mu", "sigma"))) for (with_ref in c(FALSE, TRUE)) {
    new <- cs$d$new
    ref <- if (with_ref) new[1:200, ] else NULL
    obj <- list(new = pop_link(cs$fit, new, cs$d$train))
    if (with_ref) obj$ref <- pop_link(cs$fit, ref, cs$d$train)
    info <- paste(cs$fam, paste(wp, collapse = "+"), if (with_ref) "refdata" else "no refdata")
    for (type in c("parameter", "cent", "quantile", "logLik")) {
      g2 <- predict_score(cs$fit, new, refdata = ref, rm.term = "site",
                          which.params = wp, type = type)
      li <- predict_score(obj, new, refdata = ref, feat = "y", family = cs$fam,
                          which.params = wp, type = type)
      expect_equal(li, g2, tolerance = 1e-12, ignore_attr = TRUE,
                   info = paste(info, type))
    }
  }
})

test_that("list method adjusts every moment by default", {
  skip_if_not_installed("gamlss2")
  d <- split_site(sim_site_gg())
  fit <- gamlss2(y ~ x + site | site | site, family = GG, data = d$train)
  g2 <- predict_score(fit, d$new, rm.term = "site", type = "parameter")  # adjusts all 3
  li <- predict_score(list(new = pop_link(fit, d$new, d$train)), d$new, feat = "y",
                      family = GG, type = "parameter")
  expect_equal(li, g2, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("scale = 'response' gives the same scores as link-scale input", {
  skip_if_not_installed("gamlss2")
  s <- setup_gg()  # GG links: log mu, log sigma, identity nu
  resp <- list(new = pop_link(s$fit, s$d$new, s$d$train, type = "parameter"),
               ref = pop_link(s$fit, s$ref, s$d$train, type = "parameter"))
  for (adj in c(TRUE, FALSE)) {
    a <- predict_score(s$obj, s$d$new, refdata = s$ref, feat = "y", family = GG,
                       adjust = adj, type = "parameter")
    b <- predict_score(resp, s$d$new, refdata = s$ref, feat = "y", family = GG,
                       adjust = adj, type = "parameter", scale = "response")
    expect_equal(b, a, tolerance = 1e-12, info = paste("adjust =", adj))
  }
  # adjust = FALSE returns the supplied parameters
  expect_equal(predict_score(resp, s$d$new, feat = "y", family = GG, adjust = FALSE,
                             type = "parameter", scale = "response"),
               resp$new, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("parameter order, list input and extra elements don't change scores", {
  skip_if_not_installed("gamlss2")
  s <- setup_gg()
  score <- function(new) predict_score(list(new = new), s$d$new, feat = "y",
                                       family = GG, which.params = "mu", type = "cent")
  base <- score(s$obj$new)
  expect_equal(score(s$obj$new[, c("sigma", "nu", "mu")]), base)
  expect_equal(score(c(as.list(s$obj$new), list(y = s$d$new$y))), base)
  expect_equal(score(as.matrix(s$obj$new)), base)
})

test_that("family may be a name, function or family object", {
  skip_if_not_installed("gamlss2")
  s <- setup_gg()
  score <- function(family) predict_score(s$obj["new"], s$d$new, feat = "y",
                                          family = family, type = "zscore")
  expect_warning(base <- score("GG"), "Z-scores")
  expect_equal(suppressWarnings(score(GG)), base)
  expect_equal(suppressWarnings(score(GG())), base)
})

test_that("list method errors informatively on bad input", {
  skip_if_not_installed("gamlss2")
  s <- setup_gg()
  new <- s$d$new
  score <- function(obj, ...) predict_score(obj, new, feat = "y", family = GG, ...)
  expect_error(score(s$obj["new"], refdata = s$ref), "object\\$ref` is missing")
  expect_error(score(s$obj), "`refdata` is not")   # ref params but no refdata
  expect_no_error(score(s$obj, adjust = FALSE))     # nothing estimated: ref unused
  expect_error(score(list(new = s$obj$new[, c("mu", "sigma")])), "missing parameter\\(s\\) nu")
  expect_error(score(list(new = s$obj$new[1:10, ])), "has 10 rows but newdata has")
  expect_error(score(s$obj["new"], which.params = c("mu", "tau")), "not in the GG family: tau")
  expect_error(score(s$obj["new"], adjust = FALSE, type = "model"), "needs adjust = TRUE")
  # params arrive with the batch effect already removed, so there is no rm.term
  expect_error(score(s$obj["new"], rm.term = "site"), "unused argument")
})

test_that("gamlss2 method: type = 'model' needs adjust = TRUE", {
  skip_if_not_installed("gamlss2")
  s <- setup_gg()
  expect_error(predict_score(s$fit, s$d$new, rm.term = "site", adjust = FALSE,
                             type = "model"),
               "needs adjust = TRUE")
  expect_s3_class(predict_score(s$fit, s$d$new, rm.term = "site", type = "model"),
                  "gamlss2")
})

test_that("list method scores a single row (no model fit on newdata)", {
  skip_if_not_installed("gamlss2")
  nd <- data.frame(y = 1.5)
  cent <- predict_score(list(new = data.frame(mu = 1, sigma = log(0.5))), nd,
                        feat = "y", family = NO, adjust = FALSE)
  expect_equal(cent, pnorm(1.5, 1, 0.5))
})
