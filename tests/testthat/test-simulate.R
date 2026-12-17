test_that("scenarios are complete and uniquely named", {
    s <- simulation_scenarios()
    expect_false(anyNA(s))
    expect_false(anyDuplicated(s$scenario) > 0)
    expect_true(all(s$dist %in% c("normal", "t3", "outliers", "skewed")))
    expect_true(any(s$shift == 0) && any(s$shift != 0))
    expect_true(all(s$pattern %in% c("one", "spread")))
    # many groups, for the multiplicity question
    expect_true(any(s$k == 10 & s$shift == 0))
})

test_that("the spread pattern spaces the means evenly", {
    set.seed(5)
    d <- simulate_groups(k = 5, n = 10, shift = 2, pattern = "spread")
    expect_equal(attr(d, "mu"), c(g1 = 0, g2 = 0.5, g3 = 1, g4 = 1.5, g5 = 2))
    expect_equal(attr(simulate_groups(3, 5), "mu"), c(g1 = 0, g2 = 0, g3 = 0))
    expect_error(simulate_groups(3, 5, pattern = "zigzag"))
})

test_that("simulated groups have the right sizes and means", {
    set.seed(1)
    d <- simulate_groups(k = 3, n = 4000, n1 = 2000, sd1 = 3, shift = 1)
    expect_equal(as.vector(table(d$group)), c(2000, 4000, 4000))
    expect_equal(attr(d, "mu"), c(g1 = 0, g2 = 0, g3 = 1))
    expect_equal(as.vector(tapply(d$y, d$group, mean)), c(0, 0, 1),
                 tolerance = 0.1)
    expect_equal(as.vector(tapply(d$y, d$group, sd)), c(3, 1, 1),
                 tolerance = 0.1)
})

test_that("every error distribution has mean 0 and sd 1", {
    set.seed(2)
    for (dist in c("normal", "t3", "outliers", "skewed")) {
        z <- .unit_errors(2e5, dist)
        expect_equal(mean(z), 0, tolerance = 0.02, label = dist)
        expect_equal(sd(z), 1, tolerance = 0.05, label = dist)
    }
    expect_error(.unit_errors(5, "cauchy"), "unknown distribution")
})

test_that("classical comparisons share bayes_compare's direction", {
    g <- factor(rep(c("a", "b", "c"), each = 6))
    y <- c(1:6, 11:16, 5:10) + c(0.3, -0.2, 0.1, 0, 0.4, -0.1)
    out <- classical_compare(y, g)
    expect_equal(unique(out$method), c("Welch", "Tukey", "Games-Howell", "Dunn"))
    means <- c(tapply(y, g, mean))
    for (m in c("Welch", "Tukey", "Games-Howell")) {
        r <- out[out$method == m, ]
        expect_equal(paste(r$group1, r$group2), c("a b", "a c", "b c"))
        expect_equal(r$estimate, unname(means[r$group1] - means[r$group2]))
        expect_true(all(r$lower < r$estimate & r$estimate < r$upper))
    }
})

test_that("Games-Howell and Dunn agree with rstatix", {
    skip_if_not_installed("rstatix")
    set.seed(3)
    df <- data.frame(
        y = c(rnorm(8, 0, 1), rnorm(12, 1, 3), rnorm(10, 0.5, 1)),
        g = factor(rep(c("a", "b", "c"), c(8, 12, 10)))
    )
    gh <- .games_howell(df$y, df$g, 0.95)
    ref <- rstatix::games_howell_test(df, y ~ g)
    # rstatix reports group2 - group1
    expect_equal(gh$estimate, -ref$estimate, tolerance = 1e-6)
    expect_equal(gh$p, ref$p.adj, tolerance = 1e-3)
    expect_equal(gh$lower, -ref$conf.high, tolerance = 1e-6)

    dn <- .dunn(round(df$y, 1), df$g)
    ref <- rstatix::dunn_test(transform(df, y = round(y, 1)), y ~ g,
                              p.adjust.method = "BH")
    expect_equal(dn$p, ref$p.adj, tolerance = 1e-6)
})

test_that("the summary counts errors, power and coverage", {
    # two replicates of a 3-group scenario: g1 - g2 is null, the rest not
    results <- data.frame(
        scenario = "s", method = "M", k = 3L, n = 10L, n1 = 10L, sd1 = 1,
        shift = 1, dist = "normal", pattern = "one",
        tar_batch = 1L, tar_rep = rep(1:2, each = 3),
        group1 = c("g1", "g1", "g2"), group2 = c("g2", "g3", "g3"),
        truth = c(0, -1, -1),
        estimate = c(0.5, -0.8, 0.2), lower = c(0.1, -1.5, -0.5),
        upper = c(0.9, -0.1, 0.9),
        p = NA_real_, pd = NA_real_, p_in_rope = c(0.97, 0.1, 0.1),
        detect = c(TRUE, TRUE, TRUE, FALSE, TRUE, FALSE),
        converged = TRUE, seconds = c(1, 1, 1, 3, 3, 3)
    )
    s <- summarise_simulation(results)
    expect_equal(s$reps, 2)
    expect_equal(s$fpr, 0.5)       # null contrast detected in rep 1 only
    expect_equal(s$fwer, 0.5)
    # non-null: rep 1 detects both, but g2 - g3 has the wrong sign;
    # rep 2 detects g1 - g3 only
    expect_equal(s$power, 2 / 4)
    # null rows: [0.1, 0.9] misses 0 (twice); non-null rows all cover -1
    # except [-0.5, 0.9] (twice)
    expect_equal(s$coverage, 2 / 6)
    expect_equal(s$coverage_null, 0)
    expect_equal(s$coverage_alt, 2 / 4)
    # non-null estimates -0.8, 0.2, -0.8, 0.2 against -1: errors 0.2, 1.2,
    # 0.2, 1.2 toward zero
    expect_equal(s$bias_alt, -0.7)
    expect_true(is.na(s$divergent))
    expect_equal(s$equivalence, 1)
    expect_equal(s$converged, 1)
    expect_equal(s$seconds, 2)
})

test_that("one replicate gives rows for every method and pair", {
    skip_on_cran()
    set.seed(4)
    out <- simulate_replicate(k = 3, n = 8, n1 = 8, sd1 = 1, shift = 1,
                              dist = "normal", chains = 2, iter = 1000)
    expect_equal(nrow(out), 6 * 3)
    expect_setequal(unique(out$method),
                    c("Bayesian", "Bayesian pooled", "Welch", "Tukey",
                      "Games-Howell", "Dunn"))
    expect_equal(out$truth[out$method == "Bayesian pooled"], c(0, -1, -1))
    expect_type(out$divergent, "logical")
    expect_equal(out$truth[out$method == "Bayesian"], c(0, -1, -1))
    expect_type(out$detect, "logical")
})
