test_that("group and contrast plots build", {
    res <- fake_result()
    for (p in list(plot(res), plot(res, show.data = FALSE),
                   plot(res, type = "contrasts"),
                   plot(res, type = "contrasts", scale = "d"))) {
        expect_s3_class(p, "ggplot")
        expect_no_error(ggplot2::ggplot_build(p))
    }
})

test_that("the contrast plot has one row per contrast, first on top", {
    p <- plot(fake_result(), type = "contrasts")
    lv <- levels(p$data$contrast)
    expect_length(lv, 3)
    expect_match(lv[3], "^Adult - Elderly\nP\\(>0\\) = 0.705")
})

test_that("the ROPE is converted to the scale of the contrast plot", {
    res <- fake_result()
    # ROPE in d units, plotted in d units: the ROPE itself
    expect_equal(.contrast_draws(res, "d")$rope, rep(0.1, 3))
    # plotted as a difference: scaled by the median pooled sd
    raw <- .contrast_draws(res, "difference")$rope
    pooled <- sqrt((res$draws$sigma[, "Adult"]^2 +
                    res$draws$sigma[, "Elderly"]^2) / 2)
    expect_equal(raw[1], 0.1 * median(pooled))
    # no ROPE, no band
    expect_true(all(is.na(.contrast_draws(fake_result(rope = NULL), "d")$rope)))
    expect_no_error(ggplot2::ggplot_build(
        plot(fake_result(rope = NULL), type = "contrasts")
    ))
})

test_that("many groups get distinct colours", {
    expect_length(unique(.group_colours(letters[1:12])), 12)
    expect_equal(names(.group_colours(c("a", "b"))), c("a", "b"))
})

test_that("the predictive check needs the fit", {
    expect_error(plot(fake_result(), type = "ppc"), "keep.fit = TRUE")
})
