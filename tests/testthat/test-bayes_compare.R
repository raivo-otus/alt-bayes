# These tests fit the model with Stan. The first fit of the session compiles
# it, which takes about a minute; the rest reuse it.

# Three groups with known means and sds, from normal quantiles, so the data
# are the same on every run.
known_groups <- function(means, sd = 1, n = 25, names = NULL) {
    k <- length(means)
    names <- if (is.null(names)) paste0("grp", seq_len(k)) else names
    data.frame(
        y = unlist(lapply(means, function(m) {
            stats::qnorm(stats::ppoints(n), m, sd)
        })),
        g = factor(rep(names, each = n), levels = names)
    )
}

test_that("bayes_compare recovers a known difference", {
    skip_on_cran()
    df <- known_groups(c(10, 10, 12))
    res <- bayes_compare(df, "y", "g", pooling = "none", chains = 2,
                         iter = 2000, seed = 1)

    expect_s3_class(res, "bayes_compare")
    expect_true(res$diagnostics$ok)
    expect_equal(res$groups$group, c("grp1", "grp2", "grp3"))
    expect_equal(res$contrasts$contrast,
                 c("grp1 - grp2", "grp1 - grp3", "grp2 - grp3"))
    expect_equal(dim(res$draws$mu), c(2000L, 3L))
    expect_s3_class(res$fit, "brmsfit")

    # group means on the scale of the outcome, near the truth
    expect_equal(res$groups$mean, c(10, 10, 12), tolerance = 0.05)
    # grp1 - grp3 = -2: the CrI covers it and excludes 0
    k <- res$contrasts[2, ]
    expect_true(k$lower < -2 && k$upper > -2 && k$upper < 0)
    expect_lt(k$p_greater, 0.01)
    expect_gt(k$p_below_rope, 0.99)
    # grp1 - grp2 = 0
    expect_true(res$contrasts$lower[1] < 0 && res$contrasts$upper[1] > 0)

    # the predictive check simulates on the scale of the outcome
    p <- plot(res, type = "ppc", ndraws = 10)
    expect_s3_class(p, "ggplot")
    expect_equal(mean(p$data$value[p$data$is_y]), mean(df$y))
    expect_equal(mean(p$data$value[!p$data$is_y]), mean(df$y), tolerance = 0.1)
})

test_that("later fits reuse the compiled model, for any number of groups", {
    skip_on_cran()
    # level names brms would otherwise rewrite
    names <- c("Middle age", "Adult (18-40)")
    df <- known_groups(c(2, 3), sd = 0.5, n = 15, names = names)
    expect_no_message(
        time <- system.time(
            res <- bayes_compare(df, "y", "g", contrast = "reference",
                                 chains = 2, iter = 1000, seed = 2,
                                 keep.fit = FALSE)
        ),
        message = "compiling"
    )
    expect_lt(time[["elapsed"]], 10)
    expect_equal(res$groups$group, names)
    expect_equal(res$contrasts$contrast, "Adult (18-40) - Middle age")
    expect_null(res$fit)
    expect_equal(names(res$data), c("y", "g"))
})

test_that("the seed makes results reproducible", {
    skip_on_cran()
    df <- known_groups(c(0, 1), n = 10)
    a <- bayes_compare(df, "y", "g", chains = 2, iter = 2000, seed = 3,
                       keep.fit = FALSE)
    b <- bayes_compare(df, "y", "g", chains = 2, iter = 2000, seed = 3,
                       keep.fit = FALSE)
    expect_identical(a$contrasts, b$contrasts)
})

test_that("with 3 or more groups the means are partially pooled", {
    skip_on_cran()
    df <- known_groups(c(10, 10, 12))
    res <- bayes_compare(df, "y", "g", chains = 4, iter = 2000, seed = 1,
                         keep.fit = FALSE)
    expect_equal(res$settings$pooling, "partial")
    expect_equal(res$settings$sampler$adapt_delta, 0.999)
    expect_true(res$diagnostics$ok)
    expect_length(res$draws$tau, 4000)
    expect_true(all(res$draws$tau > 0))
    # with 25 samples per group and well separated means, shrinkage is small
    expect_equal(res$groups$mean, c(10, 10, 12), tolerance = 0.05)
    expect_gt(res$contrasts$pd[2], 0.99)
    expect_match(report_methods(res), "partially pooled")

    # two groups: auto does not pool
    two <- bayes_compare(known_groups(c(0, 1), n = 10), "y", "g", chains = 2,
                         iter = 1000, seed = 1, keep.fit = FALSE)
    expect_equal(two$settings$pooling, "none")
    expect_null(two$draws$tau)
})

test_that("partial pooling shrinks a small, extreme group toward the rest", {
    skip_on_cran()
    # four groups of 15 near 0 and one of 6 at 1.5
    four <- known_groups(c(-0.2, 0, 0.1, 0.2), n = 15)
    df <- data.frame(
        y = c(four$y, stats::qnorm(stats::ppoints(6), 1.5, 1)),
        g = factor(c(as.character(four$g), rep("grp5", 6)))
    )
    # 4 chains: the ESS threshold of 400 assumes them
    none <- bayes_compare(df, "y", "g", pooling = "none", chains = 4,
                          iter = 2000, seed = 4, keep.fit = FALSE)
    expect_no_message(
        time <- system.time(
            partial <- bayes_compare(df, "y", "g", pooling = "partial",
                                     chains = 4, iter = 2000, seed = 4,
                                     keep.fit = FALSE)
        ),
        message = "compiling"
    )
    expect_lt(time[["elapsed"]], 30)
    expect_true(partial$diagnostics$ok)
    grand <- mean(df$y)
    m_none <- none$groups$mean[5]
    m_partial <- partial$groups$mean[5]
    # between the grand mean and the sample mean of 1.5, and pulled further
    # toward the grand mean than the unpooled estimate
    expect_gt(m_partial, grand)
    expect_lt(m_partial, 1.5)
    expect_lt(m_partial, m_none)
    # so the contrasts with grp5 are less certain
    expect_equal(partial$contrasts$contrast[4], "grp1 - grp5")
    expect_lte(partial$contrasts$pd[4], none$contrasts$pd[4])

    # both compiled models are kept for the rest of the session
    expect_true(all(c("none", "partial") %in% ls(.model_cache())))
})
