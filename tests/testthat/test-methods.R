test_that("print shows the groups, contrasts and diagnostics", {
    expect_snapshot(print(fake_result()))
})

test_that("summary adds the ROPE split, priors and sampler", {
    expect_snapshot(summary(fake_result()))
})

test_that("summary lists convergence problems", {
    out <- capture.output(summary(fake_result(diagnostics = fake_diagnostics(FALSE))))
    expect_true(any(grepl("PROBLEMS", out)))
    expect_true(any(grepl("3 divergent", out)))
})

test_that("print adapts to a raw ROPE, no ROPE and reference contrasts", {
    raw <- capture.output(print(fake_result(rope = 0.2, rope.scale = "raw")))
    expect_true(any(grepl("|difference| <= 0.2 (shannon units)", raw,
                          fixed = TRUE)))
    none <- capture.output(print(fake_result(rope = NULL)))
    expect_false(any(grepl("ROPE", none)))
    ref <- fake_result(contrast = "reference")
    expect_equal(ref$contrasts$contrast,
                 c("Elderly - Adult", "Middle age - Adult"))
})

test_that("probabilities of 0 or 1 are printed as bounds", {
    expect_equal(.fmt_p(c(0, 0.5, 1)), c("<0.001", "0.500", ">0.999"))
})

test_that("as.data.frame returns the requested table", {
    res <- fake_result()
    expect_identical(as.data.frame(res), res$contrasts)
    expect_identical(as.data.frame(res, what = "groups"), res$groups)
    res$diagnostics <- NULL
    expect_error(as.data.frame(res, what = "diagnostics"), "no diagnostics")
})

test_that("diagnostics flag every failed check", {
    expect_length(.diagnostic_problems(fake_diagnostics(TRUE)), 0)
    bad <- fake_diagnostics(FALSE)
    bad$max_treedepth <- 2L
    expect_length(.diagnostic_problems(bad), 4)
    expect_warning(.warn_diagnostics(bad), "may not have converged")
    expect_silent(.warn_diagnostics(fake_diagnostics(TRUE)))
})
