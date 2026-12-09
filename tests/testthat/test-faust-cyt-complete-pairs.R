test_that("FAUST cytokine screening retains finite pairs and counts distinct visits", {
  x <- data.frame(
    pop = "tcrgd", stim = "mtb", combn = "IFNg+",
    pheno = c(rep("retained", 5L), rep("insufficient", 3L)),
    SubjectID = c("p1", "p1", "p2", "p3", "p4", "p5", "p5", "p6"),
    VisitType = c("D0", "D180", "D0", "D0", "D0", "D0", "D0", "D0"),
    freq_stim = c(1, 2, 3, 4, Inf, 1, 1, 2),
    freq_uns = c(0, 1, 2, NA, 1, 0, 0, NaN)
  )
  actual <- .faust_cyt_complete_pairs(x, 2L)
  expect_equal(as.data.frame(actual), x[1:3, ])
  expect_equal(nrow(.faust_cyt_complete_pairs(x, 4L)), 0L)
  expect_error(.faust_cyt_complete_pairs(x, NA_real_), "positive whole number")
})
