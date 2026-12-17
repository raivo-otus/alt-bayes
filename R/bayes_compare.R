#' Compare groups with a robust Bayesian model
#'
#' A probabilistic alternative to the Welch t-test (two groups) and to ANOVA or
#' Kruskal-Wallis with post-hoc tests (more groups), for a continuous outcome
#' such as the Shannon index. It estimates the mean and sd of every group and
#' reports the difference between groups with credible intervals and posterior
#' probabilities instead of p-values.
#'
#' @section Model:
#' The outcome is standardised (mean 0, sd 1) and modelled with a Student-t
#' distribution, with a mean and an sd for each group and a common
#' degrees-of-freedom parameter `nu`, which makes the model robust to outliers.
#' Without pooling (`pooling = "none"`), each group mean has its own prior:
#'
#' \deqn{y_i \sim t(\nu, \mu_{g[i]}, \sigma_{g[i]}), \quad
#'   \mu_g \sim N(0, 2.5), \quad \log \sigma_g \sim N(0, 1), \quad
#'   \nu \sim \Gamma(2, 0.1)}
#'
#' With partial pooling (`pooling = "partial"`), the group means are drawn
#' from a common normal distribution whose sd \eqn{\tau}, the between-group
#' sd, is estimated from the data:
#'
#' \deqn{\mu_g = \alpha + r_g, \quad r_g \sim N(0, \tau), \quad
#'   \alpha \sim N(0, 2.5), \quad \tau \sim N^+(0, 1)}
#'
#' This shrinks the group means toward each other, the more so the less the
#' data tell them apart. Comparisons among many groups then become more
#' cautious by themselves, without a separate correction for multiple
#' comparisons (Gelman, Hill and Yajima 2012). The sds are not pooled, so
#' groups may still differ in spread. The default, `pooling = "auto"`, pools
#' with 3 or more groups; with 2 groups \eqn{\tau} would rest on a single
#' difference.
#'
#' The priors are weakly informative on the standardised scale. All results
#' are reported on the scale of the outcome. The models are fitted with
#' [brms::brm()]. The first call in an R session that uses a model compiles
#' it, which takes a minute or so; later calls reuse it and take about a
#' second without pooling and a few seconds with it.
#'
#' @section Results:
#' For each contrast `A - B`:
#' * `estimate`, `lower`, `upper`: posterior median of the difference in means
#'   and its equal-tailed credible interval (CrI) of mass `ci`.
#' * `d`, `d_lower`, `d_upper`: the same for Cohen's d, the difference divided
#'   by the root mean square of the two group sds.
#' * `p_greater`: posterior probability that the mean of A is greater than the
#'   mean of B.
#' * `pd`: probability of direction, the larger of `p_greater` and
#'   `1 - p_greater`. Without pooling and under weak priors, the two-sided
#'   p-value of an unadjusted classical test is close to `2 * (1 - pd)`;
#'   with partial pooling, pd is lower, because the differences are shrunk.
#' * `p_below_rope`, `p_in_rope`, `p_above_rope`: posterior probabilities that
#'   the difference is meaningfully negative, practically zero, or
#'   meaningfully positive, given the region of practical equivalence
#'   (ROPE) `[-rope, rope]`. A high `p_in_rope` supports "no meaningful
#'   difference", which a non-significant p-value cannot.
#'
#' These are probabilities about the group means, not about single new
#' samples.
#'
#' @param x A data frame, or a `SummarizedExperiment` (such as a
#'   `TreeSummarizedExperiment`), whose `colData` is used.
#' @param outcome Name of the numeric outcome column, for example `"shannon"`.
#' @param group Name of the column that defines the groups. Its levels set the
#'   order of the groups; a character column is sorted alphabetically.
#' @param contrast `"pairwise"` compares every pair of groups; `"reference"`
#'   compares every other group with the reference group.
#' @param reference The reference group: the first group in tables and
#'   plots, and the comparison group when `contrast = "reference"`. Defaults
#'   to the first level.
#' @param pooling How the group means are modelled (see Model): `"auto"`
#'   (partial pooling with 3 or more groups, none with 2), `"none"` or
#'   `"partial"`.
#' @param rope Half-width of the region of practical equivalence, or `NULL` to
#'   skip it. The default, 0.1 in units of Cohen's d, is half of what Cohen
#'   called a small effect.
#' @param rope.scale Units of `rope`: `"d"` (Cohen's d, comparable across
#'   outcomes) or `"raw"` (units of the outcome).
#' @param ci Mass of the credible intervals.
#' @param effects Effect sizes reported besides the difference in means: any
#'   of `"cohens_d"` and `"log2fc"` (log2 ratio of the means; only meaningful
#'   for a positive outcome measured on a ratio scale), or `NULL`.
#' @param chains,iter Number of Markov chains and iterations per chain (half
#'   of them warmup).
#' @param cores Number of chains run in parallel.
#' @param seed Seed for the sampler, for reproducible results; `NULL` for a
#'   random one.
#' @param keep.fit Keep the fitted `brmsfit` in the result (needed for
#'   `plot(type = "ppc")`).
#' @param ... Passed to [brms::brm()], for example `control = list(adapt_delta =
#'   0.99)`. The model with partial pooling uses `adapt_delta = 0.999` (brms's
#'   default is 0.8) unless `control` sets it.
#'
#' @return An object of class `bayes_compare`, a list with
#' * `groups`: posterior summaries of each group's mean and sd;
#' * `contrasts`: one row per contrast (see Results);
#' * `diagnostics`: convergence checks (R-hat, effective sample sizes,
#'   divergent transitions) and `ok`, whether all passed;
#' * `draws`: posterior draws of the group means (`mu`) and sds (`sigma`),
#'   one column per group, on the scale of the outcome, of `nu`, and, with
#'   partial pooling, of the between-group sd `tau` (on the scale of the
#'   outcome; `NULL` without pooling);
#' * `data`: the outcome and groups used;
#' * `settings`: the arguments (with `pooling` resolved to `"none"` or
#'   `"partial"`), priors, sampler settings and software versions;
#' * `fit`: the `brmsfit`, or `NULL`.
#'
#' Use `print()`, `summary()`, `as.data.frame()`, `plot()`, [report_text()]
#' and [report_methods()] on it.
#'
#' @references
#' Gelman A, Hill J, Yajima M (2012). Why we (usually) don't have to worry
#' about multiple comparisons. *Journal of Research on Educational
#' Effectiveness* 5(2), 189-211.
#'
#' Kruschke JK (2013). Bayesian estimation supersedes the t test. *Journal of
#' Experimental Psychology: General* 142(2), 573-603.
#'
#' Makowski D, Ben-Shachar MS, Chen SHA, Lüdecke D (2019). Indices of effect
#' existence and significance in the Bayesian framework. *Frontiers in
#' Psychology* 10, 2767.
#'
#' Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner PC (2021).
#' Rank-normalization, folding, and localization: an improved R-hat for
#' assessing convergence of MCMC. *Bayesian Analysis* 16(2), 667-718.
#'
#' @export
#' @examples
#' \donttest{
#' df <- data.frame(
#'     shannon = c(rnorm(15, 2.0, 0.4), rnorm(15, 1.5, 0.4), rnorm(15, 2.1, 0.6)),
#'     age = rep(c("adult", "middle", "elderly"), each = 15)
#' )
#' res <- bayes_compare(df, outcome = "shannon", group = "age", seed = 1)
#' res
#' report_text(res)
#' plot(res, type = "contrasts")
#' }
bayes_compare <- function(x, outcome, group,
                          contrast = c("pairwise", "reference"),
                          reference = NULL,
                          pooling = c("auto", "none", "partial"),
                          rope = 0.1, rope.scale = c("d", "raw"),
                          ci = 0.95, effects = "cohens_d",
                          chains = 4, iter = 2000,
                          cores = getOption("mc.cores", 1L), seed = NULL,
                          keep.fit = TRUE, ...) {
    contrast <- match.arg(contrast)
    pooling <- match.arg(pooling)
    rope.scale <- match.arg(rope.scale)
    .check_args(rope, ci, effects, chains, iter, keep.fit)

    prep <- .prepare_data(x, outcome, group, reference)
    pooling <- .resolve_pooling(pooling, length(prep$levels))
    fit <- .fit_model(prep$data, pooling, chains = chains, iter = iter,
                      cores = cores, seed = seed, ...)
    draws <- .extract_draws(fit, prep, pooling)
    diagnostics <- .diagnose(fit)
    .warn_diagnostics(diagnostics)

    data <- data.frame(prep$y, prep$group)
    names(data) <- c(outcome, group)
    control <- .sampler_control(pooling, list(...)[["control"]])
    new_bayes_compare(
        mu = draws$mu, sigma = draws$sigma, n = prep$n, nu = draws$nu,
        tau = draws$tau, pooling = pooling,
        outcome = outcome, group = group,
        ci = ci, rope = rope, rope.scale = rope.scale,
        contrast = contrast, effects = effects,
        data = data, diagnostics = diagnostics,
        sampler = list(
            chains = chains, iter = iter, warmup = floor(iter / 2),
            seed = seed,
            # brms's default is 0.8
            adapt_delta = if (is.null(control$adapt_delta)) 0.8 else
                control$adapt_delta,
            versions = vapply(c("altbayes", "brms", "rstan"), .pkg_version,
                              character(1))
        ),
        fit = if (keep.fit) fit
    )
}

# Version of an installed or loaded package; NA when R/ is only sourced, as
# targets::tar_source() does, and the package itself is not installed.
.pkg_version <- function(pkg) {
    tryCatch(as.character(utils::packageVersion(pkg)),
             error = function(e) NA_character_)
}

.check_args <- function(rope, ci, effects, chains, iter, keep.fit) {
    if (!is.numeric(ci) || length(ci) != 1L || is.na(ci) || ci <= 0 || ci >= 1) {
        stop("`ci` must be a single number between 0 and 1", call. = FALSE)
    }
    if (!is.null(rope) &&
        (!is.numeric(rope) || length(rope) != 1L || is.na(rope) || rope <= 0)) {
        stop("`rope` must be a single positive number, or NULL", call. = FALSE)
    }
    bad <- setdiff(effects, c("cohens_d", "log2fc"))
    if (length(bad) > 0L) {
        stop("unknown `effects`: ", paste(bad, collapse = ", "),
             "; use \"cohens_d\", \"log2fc\" or NULL", call. = FALSE)
    }
    for (arg in list(list(chains, "chains"), list(iter, "iter"))) {
        v <- arg[[1L]]
        if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 1 ||
            v != round(v)) {
            stop("`", arg[[2L]], "` must be a positive whole number",
                 call. = FALSE)
        }
    }
    if (!isTRUE(keep.fit) && !isFALSE(keep.fit)) {
        stop("`keep.fit` must be TRUE or FALSE", call. = FALSE)
    }
}

#' Build a bayes_compare object from posterior draws
#'
#' Summarises draws of the group means and sds into the group and contrast
#' tables. [bayes_compare()] calls it after fitting; tests call it with made-up
#' draws, so the methods, plots and reports can be checked without Stan.
#'
#' @param mu,sigma Matrices of draws of the group means and sds: one row per
#'   draw, one column per group, with the group names as column names.
#' @param n Named vector of samples per group.
#' @param pooling `"none"` or `"partial"`: the model the draws come from.
#' @param tau Draws of the between-group sd with partial pooling, or `NULL`.
#' @param sampler A list with `chains`, `iter`, `warmup`, `seed`,
#'   `adapt_delta` and `versions`, or an empty list.
#' @inheritParams bayes_compare
#' @return An object of class `bayes_compare`.
#' @noRd
new_bayes_compare <- function(mu, sigma, n, outcome = "y", group = "group",
                              ci = 0.95, rope = 0.1, rope.scale = "d",
                              contrast = "pairwise", effects = "cohens_d",
                              pooling = "none", nu = NULL, tau = NULL,
                              data = NULL, diagnostics = NULL,
                              sampler = list(), fit = NULL) {
    stopifnot(
        is.matrix(mu), is.matrix(sigma),
        identical(colnames(mu), colnames(sigma)), !is.null(colnames(mu)),
        all(colnames(mu) %in% names(n)),
        pooling %in% c("none", "partial"),
        (pooling == "partial") == !is.null(tau)
    )
    pairs <- .contrast_pairs(colnames(mu), contrast)
    structure(
        list(
            groups = .group_table(mu, sigma, n, ci),
            contrasts = .contrast_table(mu, sigma, pairs, ci, rope,
                                        rope.scale, effects),
            diagnostics = diagnostics,
            draws = list(mu = mu, sigma = sigma, nu = nu, tau = tau),
            data = data,
            settings = list(
                outcome = outcome, group = group, contrast = contrast,
                reference = colnames(mu)[1L], pooling = pooling, ci = ci,
                rope = rope, rope.scale = rope.scale, effects = effects,
                priors = .prior_text(pooling), sampler = sampler
            ),
            fit = fit
        ),
        class = "bayes_compare"
    )
}
