test_that("report_text gives one standard sentence per contrast", {
    expect_snapshot(writeLines(report_text(fake_result())))
})

test_that("report_text states the direction of the estimate", {
    res <- fake_result(contrast = "reference")
    txt <- report_text(res)
    # Elderly - Adult and Middle age - Adult are both negative
    expect_match(txt[2], "was 0.57 lower in Middle age than in Adult")
    expect_match(txt[2], "P(Adult > Middle age) = 0.998", fixed = TRUE)
})

test_that("report_text leaves out what was not computed", {
    txt <- report_text(fake_result(rope = NULL, effects = NULL))
    expect_false(any(grepl("Cohen|negligible", txt)))
})

test_that("report_methods describes model, sampler and checks", {
    expect_snapshot(writeLines(strwrap(report_methods(fake_result()))))
    bad <- report_methods(fake_result(diagnostics = fake_diagnostics(FALSE)))
    expect_match(bad, "Convergence checks flagged: R-hat up to 1.050")
    ref <- report_methods(fake_result(contrast = "reference"))
    expect_match(ref, "compared with Adult")
})

test_that("report_table formats the contrasts and groups", {
    res <- fake_result()
    k <- report_table(res)
    expect_equal(names(k), c("Contrast", "Difference [95% CrI]", "Cohen's d",
                             "P(>0)", "P(ROPE)"))
    expect_equal(k[[2]][2], "0.57 [0.18, 0.96]")
    g <- report_table(res, "groups")
    expect_equal(names(g), c("Group", "n", "Mean [95% CrI]", "SD [95% CrI]"))
    expect_equal(nrow(g), 3)
})
