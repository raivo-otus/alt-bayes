# The validation study: simulated data with known group means, analysed with
# bayes_compare() (with and without partial pooling) and the classical
# methods, and summarised as error rates, power and interval coverage.
# _targets.R runs it.

#' Scenarios of the validation study
#'
#' Each scenario fixes the number of groups, their sizes, their sds, the true
#' differences and the distribution of the data. All groups have sd 1 and `n`
#' samples except that the first group may have another size (`n1`) and sd
#' (`sd1`). The group means follow `pattern`: with `"one"`, all are 0 except
#' the last, which is `shift`; with `"spread"`, they are evenly spaced from 0
#' to `shift`. Scenarios with `shift = 0` measure false positives; the others
#' measure power, and with `"one"` and more than 2 groups also false
#' positives among the groups that do not differ.
#'
#' @return A data frame with one row per scenario: `scenario` (a name), `k`,
#'   `n`, `n1`, `sd1`, `shift`, `dist` and `pattern`.
#' @keywords internal
#' @export
simulation_scenarios <- function() {
    s <- data.frame(
        k     = c(2, 2, 2, 2, 2, 2, 3, 3, 5,   2, 2, 2, 2, 3, 3,
                  10, 5, 5, 10),
        n     = c(10, 30, 10, 10, 10, 30, 5, 10, 10,   10, 30, 10, 10, 10, 10,
                  10, 10, 10, 10),
        n1    = c(10, 30, 10, 10, 10, 5, 5, 10, 10,   10, 30, 10, 10, 10, 10,
                  10, 10, 10, 10),
        sd1   = c(1, 1, 3, 1, 1, 3, 1, 1, 1,   1, 1, 1, 1, 1, 3,
                  1, 1, 1, 1),
        shift = c(0, 0, 0, 0, 0, 0, 0, 0, 0,   1, 0.5, 1, 1, 1, 1,
                  0, 1, 1.5, 2),
        dist  = c("normal", "normal", "normal", "t3", "skewed", "normal",
                  "normal", "normal", "normal",
                  "normal", "normal", "outliers", "skewed", "normal", "normal",
                  "normal", "normal", "normal", "normal"),
        pattern = c(rep("one", 17), "spread", "spread")
    )
    s$k <- as.integer(s$k)
    s$n <- as.integer(s$n)
    s$n1 <- as.integer(s$n1)
    s$scenario <- paste0(
        ifelse(s$shift == 0, "null", "alt"), "_k", s$k, "_n",
        ifelse(s$n1 == s$n, s$n, paste0(s$n1, "v", s$n)),
        ifelse(s$sd1 != 1, paste0("_sd", s$sd1), ""),
        ifelse(s$shift != 0, paste0("_shift", s$shift), ""),
        ifelse(s$pattern != "one", paste0("_", s$pattern), ""),
        "_", s$dist
    )
    s[c("scenario", "k", "n", "n1", "sd1", "shift", "dist", "pattern")]
}

# Errors with mean 0 and sd 1, of the given shape.
.unit_errors <- function(n, dist) {
    switch(dist,
        normal = stats::rnorm(n),
        # t with 3 degrees of freedom has variance 3
        t3 = stats::rt(n, df = 3) / sqrt(3),
        # 5% of the samples from a distribution 5 times as wide
        outliers = {
            z <- stats::rnorm(n)
            out <- stats::runif(n) < 0.05
            z[out] <- 5 * z[out]
            z / sqrt(0.95 + 0.05 * 25)
        },
        # right-skewed: lognormal with sdlog 0.8, centred and scaled
        skewed = {
            s <- 0.8
            x <- stats::rlnorm(n, 0, s)
            (x - exp(s^2 / 2)) / sqrt((exp(s^2) - 1) * exp(s^2))
        },
        stop("unknown distribution '", dist, "'", call. = FALSE)
    )
}

#' Simulate data of one scenario
#'
#' @param k,n,n1,sd1,shift,dist,pattern A scenario; see
#'   [simulation_scenarios()].
#' @return A data frame with `y` and `group` (factor `g1` to `gk`), and the
#'   true group means as the attribute `mu`.
#' @keywords internal
#' @export
simulate_groups <- function(k, n, n1 = n, sd1 = 1, shift = 0,
                            dist = "normal", pattern = c("one", "spread")) {
    pattern <- match.arg(pattern)
    sizes <- c(n1, rep(n, k - 1))
    mu <- switch(pattern,
        one = c(rep(0, k - 1), shift),
        spread = shift * (seq_len(k) - 1) / (k - 1)
    )
    sd <- c(sd1, rep(1, k - 1))
    groups <- paste0("g", seq_len(k))
    y <- unlist(lapply(seq_len(k), function(i) {
        mu[i] + sd[i] * .unit_errors(sizes[i], dist)
    }))
    out <- data.frame(y = y,
                      group = factor(rep(groups, sizes), levels = groups))
    attr(out, "mu") <- stats::setNames(mu, groups)
    out
}

# Rows of one bayes_compare() fit for simulate_replicate().
.bayes_rows <- function(data, pooling, method, chains, iter) {
    seconds <- system.time(
        res <- suppressMessages(suppressWarnings(bayes_compare(
            data, "y", "group", pooling = pooling, chains = chains,
            iter = iter, cores = 1, keep.fit = FALSE
        )))
    )[["elapsed"]]
    k_tab <- res$contrasts
    data.frame(
        method = method, group1 = k_tab$group1, group2 = k_tab$group2,
        estimate = k_tab$estimate, lower = k_tab$lower, upper = k_tab$upper,
        p = NA_real_, pd = k_tab$pd, p_in_rope = k_tab$p_in_rope,
        detect = k_tab$pd > 0.975, converged = res$diagnostics$ok,
        divergent = res$diagnostics$divergent > 0, seconds = seconds
    )
}

#' Analyse one simulated dataset with every method
#'
#' Simulates a dataset of the scenario, compares the groups with
#' [bayes_compare()] and [classical_compare()], and records for every method
#' and pair of groups the estimate, interval, p-value or posterior
#' probabilities, the true difference and the decision. A difference is
#' declared when p < 0.05 (classical) or pd > 0.975 (Bayesian), the two-sided
#' 5% level.
#'
#' The Bayesian methods are `"Bayesian"`, without pooling, and, with 3 or
#' more groups, `"Bayesian pooled"`, with partial pooling of the group means
#' (the default of [bayes_compare()] there).
#'
#' @inheritParams simulate_groups
#' @param chains,iter Passed to [bayes_compare()].
#' @return A data frame with one row per method and pair.
#' @keywords internal
#' @export
simulate_replicate <- function(k, n, n1, sd1, shift, dist, pattern = "one",
                               chains = 4, iter = 2000) {
    data <- simulate_groups(k, n, n1, sd1, shift, dist, pattern)
    mu <- attr(data, "mu")

    bayes <- .bayes_rows(data, "none", "Bayesian", chains, iter)
    if (k >= 3L) {
        bayes <- rbind(bayes, .bayes_rows(data, "partial", "Bayesian pooled",
                                          chains, iter))
    }

    seconds <- system.time(
        classical <- classical_compare(data$y, data$group)
    )[["elapsed"]]
    classical$pd <- NA_real_
    classical$p_in_rope <- NA_real_
    classical$detect <- classical$p < 0.05
    classical$converged <- NA
    classical$divergent <- NA
    classical$seconds <- seconds / length(unique(classical$method))

    out <- rbind(bayes, classical)
    out$truth <- unname(mu[out$group1] - mu[out$group2])
    out
}

#' Summarise the validation study
#'
#' @param results Rows from [simulate_replicate()], with the scenario columns
#'   and the replicate identifiers `tar_batch` and `tar_rep` that
#'   `tarchetypes::tar_map_rep()` adds.
#' @param equivalence Posterior probability in the ROPE above which the
#'   Bayesian result counts as showing a negligible difference.
#' @return One row per scenario and method:
#'   * `reps`: replicates;
#'   * `fpr`: share of truly null contrasts declared different;
#'   * `fwer`: share of replicates with at least one such false positive;
#'   * `power`: share of truly non-null contrasts declared different in the
#'     right direction;
#'   * `coverage`, `width`: share of intervals that contain the true
#'     difference, and their mean width;
#'   * `coverage_null`, `coverage_alt`: coverage of the truly null and the
#'     truly non-null contrasts. Partial pooling shrinks large differences,
#'     so it can lower the second;
#'   * `bias`, `rmse`: of the estimates;
#'   * `bias_alt`: mean error of the truly non-null contrasts in the
#'     direction of the true difference; negative when estimates understate
#'     the size of true differences, as shrinkage does;
#'   * `equivalence`: share of truly null contrasts with `p_in_rope` above
#'     `equivalence` (Bayesian only);
#'   * `converged`: share of fits that passed all checks, and `divergent`:
#'     share of fits with divergent transitions (Bayesian only);
#'   * `seconds`: median time per replicate;
#'   * `fpr_se`, `power_se`: Monte Carlo standard errors.
#' @keywords internal
#' @export
summarise_simulation <- function(results, equivalence = 0.95) {
    results$null <- results$truth == 0
    results$rep_id <- paste(results$tar_batch, results$tar_rep)
    cells <- split(results, list(results$scenario, results$method),
                   drop = TRUE)
    rows <- lapply(cells, function(d) {
        nul <- d[d$null, ]
        alt <- d[!d$null, ]
        rate <- function(x) if (length(x) == 0L) NA_real_ else mean(x)
        right_dir <- is.na(alt$estimate) |
            sign(alt$estimate) == sign(alt$truth)
        err <- d$estimate - d$truth
        covers <- function(x) x$lower <= x$truth & x$truth <= x$upper
        out <- data.frame(
            scenario = d$scenario[1], method = d$method[1],
            k = d$k[1], n = d$n[1], n1 = d$n1[1], sd1 = d$sd1[1],
            shift = d$shift[1], dist = d$dist[1], pattern = d$pattern[1],
            reps = length(unique(d$rep_id)),
            fpr = rate(nul$detect),
            fwer = if (nrow(nul) == 0L) NA_real_ else
                mean(tapply(nul$detect, nul$rep_id, any)),
            power = rate(alt$detect & right_dir),
            coverage = rate(covers(d)),
            coverage_null = rate(covers(nul)),
            coverage_alt = rate(covers(alt)),
            width = rate(d$upper - d$lower),
            bias = rate(err),
            bias_alt = rate((alt$estimate - alt$truth) * sign(alt$truth)),
            rmse = if (all(is.na(err))) NA_real_ else sqrt(mean(err^2)),
            equivalence = if (all(is.na(nul$p_in_rope))) NA_real_ else
                mean(nul$p_in_rope > equivalence),
            converged = if (all(is.na(d$converged))) NA_real_ else
                mean(d$converged[!duplicated(d$rep_id)]),
            divergent = if (all(is.na(d$divergent))) NA_real_ else
                mean(d$divergent[!duplicated(d$rep_id)]),
            seconds = stats::median(d$seconds[!duplicated(d$rep_id)])
        )
        out$fpr_se <- sqrt(out$fpr * (1 - out$fpr) / nrow(nul))
        out$power_se <- sqrt(out$power * (1 - out$power) / nrow(alt))
        out
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out[order(match(out$scenario, simulation_scenarios()$scenario),
              out$method), ]
}
