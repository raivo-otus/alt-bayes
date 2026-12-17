# Standard text and tables for reporting a group comparison.

#' Report a group comparison in words
#'
#' One sentence per contrast, in a fixed format: the difference in means with
#' its credible interval, Cohen's d, the probability of the direction of the
#' difference and the probability that it is negligible.
#'
#' @param x A `bayes_compare` object from [bayes_compare()].
#' @param digits Decimals for estimates. Probabilities always have three.
#' @return A character vector, one sentence per contrast. Print it with
#'   `writeLines()`, or use it in inline code of a Quarto document.
#' @export
#' @examples
#' \donttest{
#' df <- data.frame(y = c(rnorm(10, 1), rnorm(10, 2)), g = rep(c("a", "b"), each = 10))
#' writeLines(report_text(bayes_compare(df, "y", "g")))
#' }
report_text <- function(x, digits = 2) {
    stopifnot(inherits(x, "bayes_compare"))
    s <- x$settings
    k <- x$contrasts
    ci <- paste0(format(100 * s$ci), "% CrI")
    vapply(seq_len(nrow(k)), function(i) {
        r <- k[i, ]
        up <- r$estimate >= 0
        hi <- if (up) r$group1 else r$group2
        lo <- if (up) r$group2 else r$group1
        d <- if (!is.null(r$d)) {
            paste0("; Cohen's d = ", .fmt_ci(r$d, r$d_lower, r$d_upper, digits))
        }
        rope <- if (!is.null(r$p_in_rope)) {
            paste0("; P(negligible, ", .rope_label(x), ") = ",
                   .fmt_p(r$p_in_rope))
        }
        paste0(
            "Mean ", s$outcome, " was ", .fmt(abs(r$estimate), digits), " ",
            if (up) "higher" else "lower", " in ", r$group1, " than in ",
            r$group2, " (", ci, " of ", r$group1, " - ", r$group2, ": ",
            .fmt(r$lower, digits), " to ", .fmt(r$upper, digits), d, "). ",
            "P(", hi, " > ", lo, ") = ", .fmt_p(r$pd), rope, "."
        )
    }, character(1))
}

#' Report the method of a group comparison
#'
#' A methods paragraph that states the model (with or without partial pooling
#' of the group means), the priors, the software, the sampler settings, the
#' convergence checks and the quantities reported, in line with the Bayesian
#' Analysis Reporting Guidelines (Kruschke 2021).
#'
#' @inheritParams report_text
#' @return A single string.
#' @references
#' Gelman A, Hill J, Yajima M (2012). Why we (usually) don't have to worry
#' about multiple comparisons. *Journal of Research on Educational
#' Effectiveness* 5(2), 189-211.
#'
#' Kruschke JK (2021). Bayesian analysis reporting guidelines. *Nature Human
#' Behaviour* 5, 1282-1291.
#' @export
report_methods <- function(x) {
    stopifnot(inherits(x, "bayes_compare"))
    s <- x$settings
    sm <- s$sampler
    d <- x$diagnostics
    model <- if (.pooled(x)) {
        tau <- .summarise_vec(x$draws$tau, s$ci)
        paste0(
            "Differences in ", s$outcome, " between ", s$group, " groups were ",
            "estimated with a Bayesian model in which ", s$outcome,
            " followed a Student-t distribution with a separate standard ",
            "deviation for each group and a shared degrees-of-freedom ",
            "parameter, which makes the estimates robust to outliers ",
            "(Kruschke 2013). The group means were partially pooled: they ",
            "were modelled as draws from a common normal distribution whose ",
            "standard deviation (tau, the between-group standard deviation) ",
            "was estimated from the data. This shrinks the group means toward ",
            "each other, the more so the less the data tell them apart, and ",
            "makes comparisons among many groups more cautious without a ",
            "separate correction for multiple comparisons (Gelman, Hill and ",
            "Yajima 2012). The outcome was standardised before fitting; the ",
            "priors, on that scale, were normal(0, 2.5) on the overall mean, ",
            "half-normal(0, 1) on tau, normal(0, 1) on the log standard ",
            "deviations and gamma(2, 0.1) on the degrees of freedom. The ",
            "posterior median of tau was ", .fmt(tau[1L]), " (",
            format(100 * s$ci), "% CrI ", .fmt(tau[2L]), " to ",
            .fmt(tau[3L]), ") in units of ", s$outcome, "."
        )
    } else {
        paste0(
            "Differences in ", s$outcome, " between ", s$group, " groups were ",
            "estimated with a Bayesian model in which ", s$outcome,
            " followed a Student-t distribution with a separate mean and ",
            "standard deviation for each group and a shared ",
            "degrees-of-freedom parameter, which makes the estimates robust ",
            "to outliers (Kruschke 2013). The outcome was standardised before ",
            "fitting; the priors, on that scale, were normal(0, 2.5) on the ",
            "group means, normal(0, 1) on the log standard deviations and ",
            "gamma(2, 0.1) on the degrees of freedom."
        )
    }
    software <- if (length(sm) > 0L) {
        paste0(
            " The model was fitted with brms ", sm$versions[["brms"]],
            " (B\u00fcrkner 2017) and rstan ", sm$versions[["rstan"]], ", with ",
            sm$chains, " chains of ", sm$iter, " iterations (", sm$warmup,
            " warmup)",
            if (!is.null(sm$adapt_delta)) {
                paste0(" and a target acceptance rate (adapt_delta) of ",
                       sm$adapt_delta)
            },
            if (!is.null(d)) paste0(", giving ", d$draws, " posterior draws"),
            "."
        )
    }
    convergence <- if (!is.null(d)) {
        if (d$ok) {
            paste0(
                " All R-hat values were below ", .rhat_max, ", bulk and tail ",
                "effective sample sizes were at least ",
                .fmt(min(d$min_ess_bulk, d$min_ess_tail), 0),
                " and there were no divergent transitions."
            )
        } else {
            paste0(" Convergence checks flagged: ",
                   paste(.diagnostic_problems(d), collapse = "; "), ".")
        }
    }
    contrasts <- if (s$contrast == "pairwise") {
        " Every pair of groups was compared."
    } else {
        paste0(" Every group was compared with ", s$reference, ".")
    }
    quantities <- paste0(
        " We report posterior medians with ", format(100 * s$ci), "% ",
        "equal-tailed credible intervals and the posterior probability of the ",
        "direction of each difference",
        if (!is.null(s$rope)) {
            paste0(", and the probability that the difference lies within a ",
                   "region of practical equivalence of ", .rope_label(x))
        },
        " (Makowski et al. 2019)."
    )
    effect <- if ("cohens_d" %in% s$effects) {
        paste0(" Cohen's d was computed for each posterior draw as the ",
               "difference in means divided by the root mean square of the ",
               "two group standard deviations.")
    }
    paste0(model, software, convergence, contrasts, quantities, effect)
}

#' Standard results table of a group comparison
#'
#' The contrasts or the groups as a table of formatted text, ready for
#' `knitr::kable()` in a report or manuscript.
#'
#' @inheritParams report_text
#' @param what `"contrasts"` or `"groups"`.
#' @return A data frame of character columns.
#' @export
report_table <- function(x, what = c("contrasts", "groups")) {
    stopifnot(inherits(x, "bayes_compare"))
    what <- match.arg(what)
    ci <- paste0(" [", format(100 * x$settings$ci), "% CrI]")
    if (what == "groups") {
        out <- .group_display(x)
        names(out) <- c("Group", "n", paste0("Mean", ci), paste0("SD", ci))
        return(out)
    }
    out <- .contrast_display(x)
    names(out)[1:2] <- c("Contrast", paste0("Difference", ci))
    out
}
