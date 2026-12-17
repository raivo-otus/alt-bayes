test_that("contrast summaries match values worked out by hand", {
    mu <- cbind(A = c(3, 5), B = c(1, 1))
    sigma <- cbind(A = c(1, 1), B = c(1, 1))
    pairs <- data.frame(group1 = "A", group2 = "B")
    out <- .contrast_table(mu, sigma, pairs, ci = 0.95, rope = 0.1)
    # differences 2 and 4; 2.5% and 97.5% quantiles of c(2, 4)
    expect_equal(out$estimate, 3)
    expect_equal(c(out$lower, out$upper), c(2.05, 3.95))
    # pooled sd is 1, so d equals the difference
    expect_equal(c(out$d, out$d_lower, out$d_upper), c(3, 2.05, 3.95))
    expect_equal(out$p_greater, 1)
    expect_equal(out$pd, 1)
    expect_equal(c(out$p_below_rope, out$p_in_rope, out$p_above_rope),
                 c(0, 0, 1))
    expect_equal(out$contrast, "A - B")
})

test_that("Cohen's d pools the sds as their root mean square", {
    # sqrt((1^2 + 7^2) / 2) = 5, so d is 10 / 5 and 20 / 5
    expect_equal(.cohens_d(c(11, 21), c(1, 1), c(1, 1), c(7, 7)), c(2, 4))
})

test_that("probabilities split the draws by sign and by the ROPE", {
    mu <- cbind(A = c(-1, 1, 2, 3), B = 0)
    sigma <- cbind(A = rep(1, 4), B = rep(1, 4))
    pairs <- data.frame(group1 = "A", group2 = "B")
    out <- .contrast_table(mu, sigma, pairs, ci = 0.9, rope = 1.5,
                           rope.scale = "raw")
    expect_equal(out$p_greater, 0.75)
    expect_equal(out$pd, 0.75)
    # -1 and 1 inside [-1.5, 1.5]; 2 and 3 above it
    expect_equal(c(out$p_below_rope, out$p_in_rope, out$p_above_rope),
                 c(0, 0.5, 0.5))
})

test_that("swapping the groups flips the signs", {
    mu <- cbind(A = c(3, 4, 2), B = c(1, 1.5, 2.5))
    sigma <- cbind(A = c(1, 2, 1), B = c(1, 1, 3))
    ab <- .contrast_table(mu, sigma, data.frame(group1 = "A", group2 = "B"),
                          ci = 0.95, rope = 0.1)
    ba <- .contrast_table(mu, sigma, data.frame(group1 = "B", group2 = "A"),
                          ci = 0.95, rope = 0.1)
    expect_equal(ab$estimate, -ba$estimate)
    expect_equal(ab$d, -ba$d)
    expect_equal(ab$p_greater, 1 - ba$p_greater)
    expect_equal(ab$pd, ba$pd)
    expect_equal(ab$p_above_rope, ba$p_below_rope)
})

test_that("no ROPE columns without a ROPE, no d without cohens_d", {
    mu <- cbind(A = c(3, 5), B = c(1, 1))
    pairs <- data.frame(group1 = "A", group2 = "B")
    out <- .contrast_table(mu, mu, pairs, ci = 0.95, rope = NULL,
                           effects = NULL)
    expect_named(out, c("contrast", "group1", "group2", "estimate", "lower",
                        "upper", "p_greater", "pd"))
})

test_that("log2 fold change is reported only for positive means", {
    mu <- cbind(A = c(4, 16), B = c(2, 2))
    pairs <- data.frame(group1 = "A", group2 = "B")
    out <- .contrast_table(mu, mu, pairs, ci = 0.95, effects = "log2fc")
    # log2(4 / 2) = 1 and log2(16 / 2) = 3
    expect_equal(out$log2fc, 2)

    mu[1, "B"] <- -1
    expect_warning(
        out <- .contrast_table(mu, mu, pairs, ci = 0.95, effects = "log2fc"),
        "not positive"
    )
    expect_true(is.na(out$log2fc))
})

test_that("pairwise and reference contrasts pick the right pairs", {
    lv <- c("a", "b", "c", "d", "e")
    pw <- .contrast_pairs(lv[1:3], "pairwise")
    expect_equal(paste(pw$group1, pw$group2), c("a b", "a c", "b c"))
    ref <- .contrast_pairs(lv[1:3], "reference")
    expect_equal(paste(ref$group1, ref$group2), c("b a", "c a"))
    expect_equal(nrow(.contrast_pairs(lv, "pairwise")), choose(5, 2))
    expect_equal(nrow(.contrast_pairs(lv, "reference")), 4)
})

test_that("the group table summarises each group's draws", {
    mu <- cbind(A = c(1, 2, 3), B = c(5, 6, 7))
    sigma <- cbind(A = c(0.5, 1, 1.5), B = c(2, 2, 2))
    out <- .group_table(mu, sigma, n = c(B = 4L, A = 3L), ci = 0.5)
    expect_equal(out$group, c("A", "B"))
    expect_equal(out$n, c(3L, 4L))
    expect_equal(out$mean, c(2, 6))
    # 25% and 75% quantiles of c(1, 2, 3)
    expect_equal(c(out$mean_lower[1], out$mean_upper[1]), c(1.5, 2.5))
    expect_equal(out$sd, c(1, 2))
})

test_that("pd and the ROPE share agree with bayestestR", {
    skip_if_not_installed("bayestestR")
    x <- fake_draws(0.2, 0.3, 7919)
    mu <- cbind(A = x, B = 0)
    sigma <- cbind(A = rep(1, length(x)), B = rep(1, length(x)))
    out <- .contrast_table(mu, sigma, data.frame(group1 = "A", group2 = "B"),
                           ci = 0.95, rope = 0.1)
    expect_equal(out$pd, as.numeric(bayestestR::p_direction(x)))
    expect_equal(
        out$p_in_rope,
        bayestestR::rope(x, range = c(-0.1, 0.1), ci = 1)$ROPE_Percentage
    )
})
