# print(), summary() and as.data.frame() for bayes_compare objects.

# Fixed-point number(s) as text.
.fmt <- function(x, digits = 2) {
    ifelse(is.na(x), "NA", formatC(x, format = "f", digits = digits))
}

# Estimate with its interval: "0.57 [0.21, 0.93]".
.fmt_ci <- function(est, lower, upper, digits = 2) {
    paste0(.fmt(est, digits), " [", .fmt(lower, digits), ", ",
           .fmt(upper, digits), "]")
}

# A probability estimated from draws. Draws cannot show a probability of
# exactly 0 or 1, so those are printed as bounds.
.fmt_p <- function(p, digits = 3) {
    lim <- 10^-digits
    ifelse(p < lim, paste0("<", .fmt(lim, digits)),
           ifelse(p > 1 - lim, paste0(">", .fmt(1 - lim, digits)),
                  .fmt(p, digits)))
}

.ci_label <- function(x) {
    paste0(format(100 * x$settings$ci), "% CrI")
}

.rope_label <- function(x) {
    s <- x$settings
    if (is.null(s$rope)) {
        return(NULL)
    }
    if (s$rope.scale == "d") {
        paste0("|d| <= ", format(s$rope))
    } else {
        paste0("|difference| <= ", format(s$rope), " (", s$outcome, " units)")
    }
}

.diagnostics_line <- function(x) {
    d <- x$diagnostics
    if (is.null(d)) {
        return("Diagnostics: not available")
    }
    paste0(
        "Diagnostics: ", if (d$ok) "OK" else "PROBLEMS, see summary()",
        " (max R-hat ", .fmt(d$max_rhat, 3),
        ", min ESS ", .fmt(min(d$min_ess_bulk, d$min_ess_tail), 0),
        ", ", d$divergent, " divergent transitions)"
    )
}

.print_table <- function(df) {
    print(df, row.names = FALSE, right = FALSE)
}

.group_display <- function(x) {
    g <- x$groups
    data.frame(
        group = g$group, n = g$n,
        mean = .fmt_ci(g$mean, g$mean_lower, g$mean_upper),
        sd = .fmt_ci(g$sd, g$sd_lower, g$sd_upper),
        check.names = FALSE
    )
}

.contrast_display <- function(x) {
    k <- x$contrasts
    out <- data.frame(contrast = k$contrast,
                      difference = .fmt_ci(k$estimate, k$lower, k$upper))
    if (!is.null(k$d)) {
        out[["Cohen's d"]] <- .fmt_ci(k$d, k$d_lower, k$d_upper)
    }
    if (!is.null(k$log2fc)) {
        out[["log2 FC"]] <- .fmt_ci(k$log2fc, k$log2fc_lower, k$log2fc_upper)
    }
    out[["P(>0)"]] <- .fmt_p(k$p_greater)
    if (!is.null(k$p_in_rope)) {
        out[["P(ROPE)"]] <- .fmt_p(k$p_in_rope)
    }
    out
}

.pooled <- function(x) {
    identical(x$settings$pooling, "partial")
}

# Posterior median and CrI of the between-group sd, as text; NULL without
# pooling.
.tau_line <- function(x, digits = 2) {
    if (!.pooled(x)) {
        return(NULL)
    }
    s <- .summarise_vec(x$draws$tau, x$settings$ci)
    paste0("Between-group sd of the means (tau): ",
           .fmt_ci(s[1L], s[2L], s[3L], digits))
}

.header <- function(x) {
    s <- x$settings
    sampler <- if (length(s$sampler) > 0L) {
        paste0("; ", s$sampler$chains, " chains x ",
               s$sampler$iter - s$sampler$warmup, " draws")
    }
    model <- if (.pooled(x)) {
        "partially pooled means and group-specific sds"
    } else {
        "group-specific means and sds"
    }
    c(
        paste0("Bayesian group comparison: ", s$outcome, " by ", s$group),
        paste0("Robust (Student-t) model with ", model, sampler)
    )
}

#' Print a group comparison
#'
#' Shows the group means and sds, the between-group sd with partial pooling,
#' the contrasts and a one-line diagnostics check. Estimates are posterior
#' medians with credible intervals.
#'
#' @param x A `bayes_compare` object from [bayes_compare()].
#' @param ... Not used.
#' @return `x`, invisibly.
#' @export
print.bayes_compare <- function(x, ...) {
    cat(.header(x), sep = "\n")
    cat("\nGroups (posterior median [", .ci_label(x), "])\n", sep = "")
    .print_table(.group_display(x))
    tau <- .tau_line(x)
    if (!is.null(tau)) {
        cat(tau, "\n", sep = "")
    }
    cat("\nContrasts (posterior median [", .ci_label(x), "])\n", sep = "")
    .print_table(.contrast_display(x))
    cat("\nP(>0): probability that the first mean of the contrast is greater.\n")
    rope <- .rope_label(x)
    if (!is.null(rope)) {
        cat("P(ROPE): probability of a negligible difference, ", rope, ".\n",
            sep = "")
    }
    cat(.diagnostics_line(x), "\n", sep = "")
    invisible(x)
}

#' Summarise a group comparison
#'
#' Everything `print()` shows, plus the split of each contrast into
#' meaningfully negative, negligible and meaningfully positive, the priors,
#' the sampler settings and the full diagnostics.
#'
#' @param object A `bayes_compare` object from [bayes_compare()].
#' @param ... Not used.
#' @return An object of class `summary.bayes_compare`, printed by its print
#'   method.
#' @export
summary.bayes_compare <- function(object, ...) {
    structure(list(object = object), class = "summary.bayes_compare")
}

#' @export
print.summary.bayes_compare <- function(x, ...) {
    obj <- x$object
    print(obj)
    k <- obj$contrasts
    if (!is.null(k$p_in_rope)) {
        cat("\nDirection and size (ROPE ", .rope_label(obj), ")\n", sep = "")
        .print_table(data.frame(
            contrast = k$contrast,
            `P(below ROPE)` = .fmt_p(k$p_below_rope),
            `P(in ROPE)` = .fmt_p(k$p_in_rope),
            `P(above ROPE)` = .fmt_p(k$p_above_rope),
            pd = .fmt_p(k$pd),
            check.names = FALSE
        ))
    }
    cat("\nPriors\n")
    cat(paste0("  ", obj$settings$priors), sep = "\n")
    s <- obj$settings$sampler
    if (length(s) > 0L) {
        cat("\nSampler: ", s$chains, " chains, ", s$iter, " iterations (",
            s$warmup, " warmup), ",
            if (!is.null(s$adapt_delta)) {
                paste0("adapt_delta ", s$adapt_delta, ", ")
            },
            "seed ", if (is.null(s$seed)) "random" else s$seed,
            "\nVersions: ",
            paste(names(s$versions), s$versions, collapse = ", "), "\n",
            sep = "")
    }
    if (!is.null(obj$diagnostics)) {
        problems <- .diagnostic_problems(obj$diagnostics)
        if (length(problems) > 0L) {
            cat("\nConvergence problems:\n")
            cat(paste0("  * ", problems), sep = "\n")
        }
    }
    invisible(x)
}

#' Results of a group comparison as a data frame
#'
#' @param x A `bayes_compare` object from [bayes_compare()].
#' @param row.names,optional Not used.
#' @param what Which table: `"contrasts"`, `"groups"` or `"diagnostics"`.
#' @param ... Not used.
#' @return A data frame; see [bayes_compare()] for the columns.
#' @export
as.data.frame.bayes_compare <- function(x, row.names = NULL, optional = FALSE,
                                        what = c("contrasts", "groups",
                                                 "diagnostics"), ...) {
    what <- match.arg(what)
    out <- x[[what]]
    if (is.null(out)) {
        stop("this result has no ", what, " table", call. = FALSE)
    }
    out
}
