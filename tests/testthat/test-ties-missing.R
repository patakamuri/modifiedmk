test_that("spear() uses mid-ranks for ties", {
  x <- c(3, 1, 1, 4, 1, 5, 9, 2, 6, 5)
  rho <- cor(seq_along(x), x, method = "spearman")
  expect_equal(unname(spear(x)[1]), rho)
  expect_equal(unname(spear(x)[2]), rho * sqrt(length(x) - 1))
})

test_that("spear() drops non-finite values from the time index too", {
  x <- c(1.1, 2.3, NA, 2.9, 4.2, 3.8, 5.5, 6.1)
  ok <- !is.na(x)
  rho <- cor(seq_along(x)[ok], x[ok], method = "spearman")
  expect_equal(unname(suppressWarnings(spear(x))[1]), rho)
})

test_that("Sen's slope uses the original time spacing when values are removed", {
  x <- c(1.2, 1.9, NA, 4.1, 5.0, NA, NA, 7.8, 9.1, 10.0)
  t <- which(!is.na(x)); y <- x[t]
  d <- outer(y, y, "-") / outer(t, t, "-")
  sen <- median(d[lower.tri(d)])
  expect_equal(unname(suppressWarnings(mkttest(x))["Sen's slope"]), sen)
  expect_equal(unname(suppressWarnings(mmkh(x))["Sen's slope"]), sen)
  expect_equal(unname(suppressWarnings(mmkh3lag(x))["Sen's slope"]), sen)
  expect_equal(unname(suppressWarnings(mmky(x))["Sen's slope"]), sen)
  expect_equal(unname(suppressWarnings(mmky1lag(x))["Sen's slope"]), sen)
})

test_that("results without missing values are unchanged", {
  x <- c(Nile)
  expect_equal(unname(mkttest(x)["Sen's slope"]), -2.6)
})
