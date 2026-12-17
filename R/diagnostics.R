# Convergence diagnostics of a fitted model, with the thresholds of
# Vehtari et al. (2021): R-hat below 1.01 and bulk and tail effective sample
# sizes of at least 400.

.rhat_max <- 1.01
.ess_min <- 400

#' Diagnose a fitted model
#'
#' @param fit A `brmsfit`.
#' @return A one-row data frame: `max_rhat`, `min_ess_bulk`, `min_ess_tail`
#'   (over the group means and sds, nu and, with partial pooling, the group
#'   effects and their sd), `divergent` (divergent transitions),
#'   `max_treedepth` (transitions that hit the maximum tree depth), `draws`
#'   (post-warmup draws) and `ok` (all checks pass).
#' @noRd
.diagnose <- function(fit) {
    variables <- grep("^b_|^sd_|^r_|^nu$", posterior::variables(fit),
                      value = TRUE)
    s <- posterior::summarise_draws(
        posterior::as_draws_df(fit, variable = variables),
        "rhat", "ess_bulk", "ess_tail"
    )
    out <- data.frame(
        max_rhat = max(s$rhat),
        min_ess_bulk = min(s$ess_bulk),
        min_ess_tail = min(s$ess_tail),
        divergent = rstan::get_num_divergent(fit$fit),
        max_treedepth = rstan::get_num_max_treedepth(fit$fit),
        draws = posterior::ndraws(fit)
    )
    out$ok <- length(.diagnostic_problems(out)) == 0L
    out
}

# One line per failed check, in words.
.diagnostic_problems <- function(diag) {
    c(
        if (diag$max_rhat >= .rhat_max)
            sprintf("R-hat up to %.3f (should be below %.2f)",
                    diag$max_rhat, .rhat_max),
        if (min(diag$min_ess_bulk, diag$min_ess_tail) < .ess_min)
            sprintf("effective sample size down to %.0f (should be %d or more)",
                    min(diag$min_ess_bulk, diag$min_ess_tail), .ess_min),
        if (diag$divergent > 0)
            sprintf("%d divergent transition(s)", diag$divergent),
        if (diag$max_treedepth > 0)
            sprintf("%d transition(s) hit the maximum tree depth",
                    diag$max_treedepth)
    )
}

# One warning that lists every failed check, with what to try.
.warn_diagnostics <- function(diag) {
    problems <- .diagnostic_problems(diag)
    if (length(problems) == 0L) {
        return(invisible(NULL))
    }
    warning(
        "the sampler may not have converged:\n",
        paste0("  * ", problems, collapse = "\n"),
        "\nTry more iterations (`iter`) or, after divergent transitions, a ",
        "higher `adapt_delta` in `control` (the default is 0.8 without pooling ",
        "and 0.999 with partial pooling). Check `plot(x, type = \"ppc\")`.",
        call. = FALSE
    )
}
