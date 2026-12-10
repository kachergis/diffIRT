# Regression tests for bugs fixed in 1.6.0, and the S3 methods.

fit_small <- function(...) {
  s <- sim_data(200, 5, "D", seed = 51)
  list(s = s, f = quiet_fit(s$rt, s$x, control = list(adaptive = FALSE), ...))
}

test_that("constraint labels need not be numbered in order of appearance", {
  s <- sim_data(200, 5, "D", seed = 51); J <- 5
  f1 <- quiet_fit(s$rt, s$x, control = list(adaptive = FALSE))
  f2 <- quiet_fit(s$rt, s$x, constrain = (3 * J + 2):1, control = list(adaptive = FALSE))
  expect_equal(f2$totLL, f1$totLL, tolerance = 1e-4)
  expect_equal(f2$par, f1$par, tolerance = 1e-3)
  expect_equal(colnames(f2$hist)[1:2], c("omega2V*", "omega2A*"))   # column q is label q
  # equality constraints with out-of-order labels
  cn <- c(rep(2, J), 3:(J + 2), (J + 3):(2 * J + 2), 1, 2 * J + 3)
  f3 <- quiet_fit(s$rt, s$x, constrain = cn, control = list(adaptive = FALSE))
  f4 <- quiet_fit(s$rt, s$x, constrain = "ai.equal", control = list(adaptive = FALSE))
  expect_equal(f3$totLL, f4$totLL, tolerance = 1e-4)
})

test_that("starting values work when each person answers one item (traditional diffusion model)", {
  set.seed(52); d <- simdiffT(200, 2, 1, .3, 1)
  expect_equal(dim(d$rt), c(200, 1)); expect_true(all(d$x %in% 0:1))
  st <- diffIRT:::get.start(d$rt, d$x, 1:5, rep(NA, 5), 1)
  expect_true(all(is.finite(st)))
  f <- quiet_fit(d$rt, d$x, constrain = c(1, 2, 3, 0, 4), start = c(NA, NA, NA, 0, NA),
                 control = list(adaptive = FALSE))
  expect_equal(f$conv, 0)
  expect_equal(1 / f$par[1], 2, tolerance = .15)                     # a[i] estimates 1/a
})

test_that("invalid items and control settings give clear errors", {
  s <- sim_data(50, 5, "D", seed = 53)
  rt <- s$rt; rt[, 2] <- NA
  expect_error(quiet_fit(rt, s$x), "Item\\(s\\) 2")
  expect_error(quiet_fit(s$rt, s$x, control = list(eps = 0)), "eps")
  expect_error(quiet_fit(s$rt, s$x, control = list(eps = -1)), "eps")
})

test_that("S3 methods return sensible values", {
  r <- fit_small(se = TRUE); f <- r$f; J <- 5
  expect_identical(nobs(f), 200L)
  ll <- logLik(f)
  expect_equal(as.numeric(ll), -f$totLL / 2)
  expect_equal(attr(ll, "df"), f$npars)
  expect_equal(AIC(f), f$AIC)
  expect_equal(BIC(f), f$BIC)
  cf <- coef(f)
  expect_equal(dim(cf$item), c(J, 3)); expect_equal(dim(cf$pop), c(1, 2))
  expect_equal(as.vector(cf$item), f$par[1:(3 * J)])
  expect_equal(dim(vcov(f)), c(f$npars, f$npars))
  expect_output(expect_identical(print(f), f), "Item parameter estimates")
  expect_output(expect_identical(summary(f), f), "no. of parameters: 17")
  f0 <- quiet_fit(r$s$rt, r$s$x, constrain = "ai.equal", control = list(adaptive = FALSE))
  expect_output(tab <- anova(f0, f), "Likelihood Ratio Table")
  expect_s3_class(tab, "data.frame")
  expect_equal(tab$df[2], as.character(f$npars - f0$npars))
  expect_error(anova(f, f0), "nested")
  expect_error(vcov(f0), "se = TRUE")
})

test_that("print and summary of RespFit return their argument", {
  f <- fit_small()$f
  r <- RespFit(f)
  expect_output(expect_identical(print(r), r), "Mr =")
  expect_output(expect_identical(summary(r), r), "Univariate")
})

test_that("QQdiff restores the graphics parameters", {
  f <- fit_small()$f
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  old <- graphics::par("mfrow")
  q1 <- QQdiff(f, 1:2, plot = 1, quant = 20)
  expect_equal(graphics::par("mfrow"), old)
  expect_equal(dim(q1$qexp), c(20, 2))
  expect_error(QQdiff(f, 0), "Non existent")
})

test_that("the predicted density is 0 for missing RTs, not the previous value", {
  q <- quad(7)
  d <- diffIRT:::mdiffIRT(c(1.5, -999, 1.5), log(.6), 0, log(.5), log(.09), log(.25), q$A, q$W, 1, 1e-6)
  expect_equal(d[2], 0)
  expect_equal(d[1], d[3])
  expect_gt(d[1], 0)
})

test_that("simdiff warns, rather than prints, about parameters outside the model", {
  expect_warning(simdiff(5, 2, ai = c(1, -1), vi = c(0, 0), gamma = rep(1, 5), theta = rep(0, 5),
                         ter = c(.3, .3)), "a\\[i\\]")
})
