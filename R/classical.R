# Classical pairwise comparisons, for the validation study. Each returns one
# row per pair of groups, in the order and direction of bayes_compare()'s
# pairwise contrasts (group1 - group2, pairs in the order of the levels), so
# the methods can be compared row by row. Written with base R only.

# Pairs of levels in bayes_compare()'s order.
.level_pairs <- function(g) {
    .contrast_pairs(levels(g), "pairwise")
}

.classical_rows <- function(method, pairs, estimate, lower, upper, p) {
    data.frame(method = method, group1 = pairs$group1, group2 = pairs$group2,
               estimate = estimate, lower = lower, upper = upper, p = p)
}

#' Classical pairwise comparisons of group means
#'
#' Four classical ways to compare every pair of groups, used as references in
#' the validation study:
#' * `"Welch"`: Welch t-tests of each pair, not adjusted for multiple
#'   comparisons (like the probabilities of [bayes_compare()]);
#' * `"Tukey"`: Tukey's honest significant differences after one-way ANOVA
#'   (equal variances);
#' * `"Games-Howell"`: the Games-Howell test (unequal variances);
#' * `"Dunn"`: Dunn's rank test with Benjamini-Hochberg adjustment, the usual
#'   follow-up of Kruskal-Wallis. It gives no estimate or interval.
#'
#' @param y Numeric outcome.
#' @param g Factor of groups.
#' @param level Confidence level of the intervals.
#' @return A data frame with one row per method and pair: `method`, `group1`,
#'   `group2`, `estimate` (mean of `group1` minus mean of `group2`), `lower`,
#'   `upper` and `p`.
#' @keywords internal
#' @export
classical_compare <- function(y, g, level = 0.95) {
    g <- droplevels(as.factor(g))
    rbind(
        .welch_pairs(y, g, level),
        .tukey_pairs(y, g, level),
        .games_howell(y, g, level),
        .dunn(y, g)
    )
}

.welch_pairs <- function(y, g, level) {
    pairs <- .level_pairs(g)
    tests <- lapply(seq_len(nrow(pairs)), function(i) {
        stats::t.test(y[g == pairs$group1[i]], y[g == pairs$group2[i]],
                      conf.level = level)
    })
    .classical_rows(
        "Welch", pairs,
        estimate = vapply(tests, function(t) unname(-diff(t$estimate)), 1),
        lower = vapply(tests, function(t) t$conf.int[1], 1),
        upper = vapply(tests, function(t) t$conf.int[2], 1),
        p = vapply(tests, function(t) t$p.value, 1)
    )
}

.tukey_pairs <- function(y, g, level) {
    pairs <- .level_pairs(g)
    hsd <- stats::TukeyHSD(stats::aov(y ~ g), conf.level = level)$g
    # TukeyHSD reports later level minus earlier level: flip it
    h <- hsd[paste0(pairs$group2, "-", pairs$group1), , drop = FALSE]
    .classical_rows("Tukey", pairs, estimate = -h[, "diff"],
                    lower = -h[, "upr"], upper = -h[, "lwr"],
                    p = h[, "p adj"])
}

.games_howell <- function(y, g, level) {
    pairs <- .level_pairs(g)
    k <- nlevels(g)
    m <- tapply(y, g, mean)
    v <- tapply(y, g, stats::var) / tabulate(g)
    n <- tabulate(g)
    names(n) <- levels(g)
    a <- pairs$group1
    b <- pairs$group2
    diff <- m[a] - m[b]
    se <- sqrt(v[a] + v[b])
    df <- (v[a] + v[b])^2 / (v[a]^2 / (n[a] - 1) + v[b]^2 / (n[b] - 1))
    crit <- stats::qtukey(level, nmeans = k, df = df) / sqrt(2)
    p <- stats::ptukey(abs(diff / se) * sqrt(2), nmeans = k, df = df,
                       lower.tail = FALSE)
    .classical_rows("Games-Howell", pairs, estimate = unname(diff),
                    lower = unname(diff - crit * se),
                    upper = unname(diff + crit * se), p = unname(p))
}

.dunn <- function(y, g) {
    pairs <- .level_pairs(g)
    r <- rank(y)
    N <- length(y)
    n <- tabulate(g)
    names(n) <- levels(g)
    rbar <- tapply(r, g, mean)
    ties <- table(r)
    tie_corr <- sum(ties^3 - ties) / (12 * (N - 1))
    a <- pairs$group1
    b <- pairs$group2
    z <- (rbar[a] - rbar[b]) /
        sqrt((N * (N + 1) / 12 - tie_corr) * (1 / n[a] + 1 / n[b]))
    p <- stats::p.adjust(2 * stats::pnorm(-abs(z)), method = "BH")
    .classical_rows("Dunn", pairs, estimate = NA_real_, lower = NA_real_,
                    upper = NA_real_, p = unname(p))
}
