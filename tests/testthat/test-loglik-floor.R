# Subjects with a very small (but non-zero) likelihood: long tests, or RTs in milliseconds.
# Before 1.6.0, any subject with log L <= log(1e-300) was treated as failed (zero gradient,
# frozen adaptive grid), and fits with such subjects silently stopped at their starting values.

# the true parameters of s on the internal scale, with RTs multiplied by cc
rescaled <- function(s, cc, model = "D") {
  J <- ncol(s$rt); p <- true_par(s, model)
  p[1:J] <- p[1:J] - log(cc) / 2                     # a scales with sqrt(time)
  p[J + 1:J] <- p[J + 1:J] / sqrt(cc)                # D model: v and theta scale with 1/sqrt(time)
  p[2 * J + 1:J] <- p[2 * J + 1:J] + log(cc)
  p[3 * J + 2] <- p[3 * J + 2] - log(cc)
  s$rt <- s$rt * cc
  list(s = s, p = p)
}

test_that("per-subject log-likelihoods below log(1e-300) are kept, and the gradient is right", {
  r <- rescaled(sim_data(20, 60, "D", seed = 81), 1e6)
  ob <- objective(r$s, "D"); J <- 60; a <- ob$args
  ll <- diffIRT:::calcSubjLL(r$p, a$rt, a$x, 20, J, 1, a$A, a$W, 7, 1e-6, NULL, a$start, 1:(3 * J + 2))
  expect_true(all(is.finite(ll)))
  expect_true(all(ll < log(1e-300)))
  expect_equal(-2 * sum(ll), ob$L(r$p), tolerance = 1e-10)
  expect_lt(max(grad_rel_error(ob$L, ob$G(r$p), r$p)), 1e-3)
  aq <- ob$moments(r$p); aq <- ob$moments(r$p, aq)
  expect_lt(max(grad_rel_error(function(q) ob$L(q, aq), ob$G(r$p, aq), r$p)), 1e-3)
})

test_that("a subject with zero likelihood is flagged and penalized below any real value", {
  s <- sim_data(40, 6, "D", seed = 82); J <- 6
  s$rt[1, ] <- 1e-4                                   # faster than every Ter: density 0
  ob <- objective(s, "D"); p <- true_par(s); a <- ob$args
  ll <- diffIRT:::calcSubjLL(p, a$rt, a$x, 40, J, 1, a$A, a$W, 7, 1e-6, NULL, a$start, 1:(3 * J + 2))
  expect_equal(ll[1], -Inf)
  expect_true(all(is.finite(ll[-1])))
  expect_equal(ob$L(p), -2 * (sum(ll[-1]) + J * log(1e-300)), tolerance = 1e-10)
  aq <- ob$moments(p)
  expect_equal(ob$L(p, aq), -2 * (sum(ll[-1]) + J * log(1e-300)), tolerance = 1e-3)
})

test_that("diffIRT reports subjlogLik and counts only zero likelihoods as failures", {
  s <- sim_data(150, 5, "D", seed = 83)
  f <- quiet_fit(s$rt, s$x)
  expect_equal(-2 * sum(f$subjlogLik), f$totLL, tolerance = 1e-6)
  expect_equal(f$subjLL, exp(f$subjlogLik))
  expect_equal(f$nr_fail, 0)
})

test_that("fits do not depend on the time unit (100 items in seconds and in milliseconds)", {
  skip_on_cran()
  set.seed(11); J <- 100; s <- simdiff(150, J, model = "D")
  f1 <- quiet_fit(s$rt, s$x); f2 <- quiet_fit(s$rt * 1000, s$x)
  expect_gt(mean(f2$subjlogLik < log(1e-300)), .9)   # nearly every subject below the old floor
  expect_equal(f2$totLL - f1$totLL, 2 * sum(!is.na(s$rt)) * log(1000), tolerance = 1e-5)
  expect_equal(f2$par[1:J] * sqrt(1000), f1$par[1:J], tolerance = .03)
  expect_equal(f2$par[2 * J + 1:J] / 1000, f1$par[2 * J + 1:J], tolerance = .01)
  expect_equal(f2$par[3 * J + 1], f1$par[3 * J + 1], tolerance = .01)
})

test_that("PersonFit with adaptive grids matches a 61-point reference grid", {
  s <- sim_data(150, 15, "D", seed = 84, miss = .1)
  f <- quiet_fit(s$rt, s$x)
  st <- function(...) { set.seed(1); diffIRT:::personStats(f, f$par.log, 20, ...)$ll }
  ref <- st(61, FALSE)
  expect_lt(max(abs(st(7, TRUE) - ref)), .01)
  expect_gt(max(abs(st(11, FALSE) - ref)), .05)       # the fixed grid of earlier versions
  pf <- PersonFit(f, nsim = 100, seed = 2)
  expect_true(pf$adaptive); expect_equal(pf$nq, 7)
  expect_equal(pf$persons$ll, f$subjlogLik, tolerance = .01)   # same statistic as the fit's
  pf0 <- PersonFit(f, nsim = 100, seed = 2, control = list(adaptive = FALSE))
  expect_false(pf0$adaptive); expect_equal(pf0$nq, 11)
})
