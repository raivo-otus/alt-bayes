# Summaries of posterior draws: group table and contrast table. Pure functions
# of the draws, so they are tested without fitting a model.

# Median and equal-tailed credible interval of a vector of draws.
.summarise_vec <- function(x, ci) {
    a <- (1 - ci) / 2
    q <- stats::quantile(x, probs = c(a, 1 - a), names = FALSE)
    c(stats::median(x), q)
}

# Probability of direction: the share of draws with the sign of the median.
.pd <- function(x) {
    max(mean(x > 0), mean(x < 0))
}

# Cohen's d per draw, with the sds pooled as their root mean square, which
# allows the two groups unequal sds.
.cohens_d <- function(mu_1, mu_2, sd_1, sd_2) {
    (mu_1 - mu_2) / sqrt((sd_1^2 + sd_2^2) / 2)
}

#' Which pairs of groups to compare
#'
#' @param levels Group names; the first is the reference.
#' @param contrast `"pairwise"` for every pair, in the order of `levels`, or
#'   `"reference"` for every other group against the first.
#' @return A data frame with `group1` and `group2`; each contrast is
#'   `group1 - group2`.
#' @noRd
.contrast_pairs <- function(levels, contrast) {
    if (contrast == "pairwise") {
        p <- utils::combn(levels, 2L)
        data.frame(group1 = p[1L, ], group2 = p[2L, ])
    } else {
        data.frame(group1 = levels[-1L], group2 = levels[1L])
    }
}

#' Table of group means and sds
#'
#' @return One row per group: `group`, `n`, and the posterior median and
#'   credible interval of the mean (`mean`, `mean_lower`, `mean_upper`) and of
#'   the sd (`sd`, `sd_lower`, `sd_upper`).
#' @noRd
.group_table <- function(mu, sigma, n, ci) {
    s_mu <- vapply(colnames(mu), function(g) .summarise_vec(mu[, g], ci),
                   numeric(3))
    s_sd <- vapply(colnames(sigma), function(g) .summarise_vec(sigma[, g], ci),
                   numeric(3))
    data.frame(
        group = colnames(mu),
        n = as.integer(n[colnames(mu)]),
        mean = s_mu[1L, ], mean_lower = s_mu[2L, ], mean_upper = s_mu[3L, ],
        sd = s_sd[1L, ], sd_lower = s_sd[2L, ], sd_upper = s_sd[3L, ],
        row.names = NULL
    )
}

#' Table of contrasts between groups
#'
#' For each pair, the difference `group1 - group2` per draw, summarised as a
#' posterior median and credible interval, with the probability that it is
#' positive (`p_greater`), the probability of direction (`pd`) and, if `rope`
#' is set, the probabilities that it lies below, inside and above the region
#' of practical equivalence.
#'
#' @param rope Half-width of the region of practical equivalence, or `NULL`.
#' @param rope.scale `"d"` (the ROPE is in units of Cohen's d) or `"raw"` (in
#'   units of the outcome).
#' @param effects Extra effect sizes: any of `"cohens_d"` and `"log2fc"`.
#' @return A data frame with one row per contrast.
#' @noRd
.contrast_table <- function(mu, sigma, pairs, ci, rope = NULL,
                            rope.scale = "d", effects = "cohens_d") {
    rows <- lapply(seq_len(nrow(pairs)), function(i) {
        a <- pairs$group1[i]
        b <- pairs$group2[i]
        diff <- mu[, a] - mu[, b]
        d <- .cohens_d(mu[, a], mu[, b], sigma[, a], sigma[, b])
        s <- .summarise_vec(diff, ci)
        row <- data.frame(
            contrast = paste(a, "-", b), group1 = a, group2 = b,
            estimate = s[1L], lower = s[2L], upper = s[3L]
        )
        if ("cohens_d" %in% effects) {
            s <- .summarise_vec(d, ci)
            row$d <- s[1L]
            row$d_lower <- s[2L]
            row$d_upper <- s[3L]
        }
        if ("log2fc" %in% effects) {
            if (all(mu[, c(a, b)] > 0)) {
                s <- .summarise_vec(log2(mu[, a] / mu[, b]), ci)
            } else {
                warning("log2 fold change of '", a, "' over '", b, "' is ",
                        "undefined: some draws of the means are not positive",
                        call. = FALSE)
                s <- rep(NA_real_, 3L)
            }
            row$log2fc <- s[1L]
            row$log2fc_lower <- s[2L]
            row$log2fc_upper <- s[3L]
        }
        row$p_greater <- mean(diff > 0)
        row$pd <- .pd(diff)
        if (!is.null(rope)) {
            x <- if (rope.scale == "d") d else diff
            row$p_below_rope <- mean(x < -rope)
            row$p_in_rope <- mean(abs(x) <= rope)
            row$p_above_rope <- mean(x > rope)
        }
        row
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}
