# Where a dropped rm.term sits in the gamlss method. Compared UNCENTRED against
# the coefficients: centred agreement checks cannot see a constant offset.

skip_if_not_installed("gamlss")

# unbalanced sites, so a frequency-weighted mean differs from the reference level
sim_unbalanced <- function(ctr) {
  set.seed(3)
  n  <- c(a = 600, b = 200, c = 100); sh <- c(a = 0, b = 0.8, c = -0.6)
  d <- do.call(rbind, lapply(names(n), function(s) {
    x <- runif(n[[s]], 0, 10)
    data.frame(x = x, y = rnorm(n[[s]], 2 + 0.5 * x + sh[[s]], 1), site = s)
  }))
  d$site <- factor(d$site)
  contrasts(d$site) <- get(ctr)(3)
  d
}

for (ctr in c("contr.treatment", "contr.sum")) {
  test_that(paste("adjust=FALSE zeroes a fixed-factor rm.term's columns,", ctr), {
    d   <- sim_unbalanced(ctr)
    fit <- gamlss(y ~ x + site, sigma.formula = ~ site, family = NO, data = d, trace = FALSE)
    nd  <- d[c(1, 700, 850), ]
    p   <- suppressWarnings(predict_score(fit, nd, type = "parameter", adjust = FALSE,
                                          rm.term = "site", traindata = d))
    cm <- coef(fit, "mu"); cs <- coef(fit, "sigma")
    expect_equal(p$mu, unname(cm["(Intercept)"] + cm["x"] * nd$x), tolerance = 1e-8)
    expect_equal(p$sigma, rep(unname(exp(cs["(Intercept)"])), 3), tolerance = 1e-8)
  })
}

test_that("adjust=FALSE matches the gamlss2 method for a fixed-factor rm.term", {
  skip_if_not_installed("gamlss2")
  d  <- sim_unbalanced("contr.sum")
  nd <- d[c(1, 700, 850), ]
  f1 <- gamlss(y ~ x + site, family = NO, data = d, trace = FALSE)
  f2 <- gamlss2(y ~ x + site | 1, family = NO, data = d)
  p1 <- suppressWarnings(predict_score(f1, nd, type = "parameter", adjust = FALSE,
                                       rm.term = "site", traindata = d))
  p2 <- suppressWarnings(predict_score(f2, nd, type = "parameter", adjust = FALSE,
                                       rm.term = "site"))
  expect_equal(p1$mu, p2$mu, tolerance = 1e-4)
})

test_that("adjust=FALSE sets a random(rm.term) to the population value", {
  d   <- sim_unbalanced("contr.treatment")
  fit <- gamlss(y ~ x + random(site), family = NO, data = d, trace = FALSE)
  nd  <- d[c(1, 700, 850), ]
  p   <- suppressWarnings(predict_score(fit, nd, type = "parameter", adjust = FALSE,
                                        rm.term = "site", traindata = d))
  cm <- coef(fit, "mu")
  expect_equal(p$mu, unname(cm["(Intercept)"] + cm["x"] * nd$x), tolerance = 1e-6)
})
