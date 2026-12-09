#--------------------------------------------------------------------------------------
#
#    test-ctwas_classify_lasso_cv.R
#      - Used in ctwas_copy_weights.R (function in ctwas_functions.R)
#
#--------------------------------------------------------------------------------------

library(testthat)

test_that("genes are kept only with a lasso CV p-value below the threshold", {
  expect_equal(classify_lasso_cv(c(0.01, 0.05, 0.2, NA), p_max = 0.05),
               c("pass", "lasso_cv_p", "lasso_cv_p", "no_lasso_cv"))
})

test_that("p_max is used", {
  expect_equal(classify_lasso_cv(c(0.01, 0.05), p_max = 0.01),
               c("lasso_cv_p", "lasso_cv_p"))
})

test_that("p_max NULL or NA switches the filter off", {
  expect_equal(classify_lasso_cv(c(0.01, 0.5, NA), p_max = NULL), rep("pass", 3))
  expect_equal(classify_lasso_cv(c(0.01, 0.5, NA), p_max = NA), rep("pass", 3))
})
