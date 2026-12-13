# Effect sizes computed from posterior draws. Notebooks load these functions
# with pkgload::load_all(); tests are in tests/testthat/. After editing the
# roxygen comments run roxygen2::roxygenise() in the shell.

#' Standardized effect size (Cohen's d) from posterior draws
#'
#' Computes Cohen's d for every posterior draw, with the standard deviations
#' pooled as the root mean square of the two groups, and summarises the draws.
#'
#' @param mu_1,mu_2 Numeric vectors of posterior draws of the two group means.
#' @param sd_1,sd_2 Numeric vectors of posterior draws of the two group standard
#'   deviations, on the scale of the response. `brms` models `sigma` on the log
#'   scale when it has its own formula: such draws need `exp()` first. Values
#'   that are not positive are an error.
#'
#' @return A list with `d`, the posterior mean of Cohen's d, and `ci`, its 2.5%
#'   and 97.5% quantiles (a 95% credible interval).
#'
#' @export
#' @examples
#' calc_cohenD_post(c(3, 4), c(1, 2), c(1, 1), c(1, 1))
calc_cohenD_post <- function(mu_1, mu_2, sd_1, sd_2) {
    # Draws of log(sigma) passed by mistake usually include values below zero
    if (any(c(sd_1, sd_2) <= 0)) {
        stop("standard deviations must be positive; are these draws of ",
             "log(sigma)? If so, use exp() first", call. = FALSE)
    }
    diff <- mu_1 - mu_2
    pooled_sd <- sqrt((sd_1^2 + sd_2^2) / 2)
    d <- diff / pooled_sd
    mean_d <- mean(d)
    ci_d <- stats::quantile(d, probs = c(0.025, 0.975))
    res <- list(
        "d" = mean_d,
        "ci" = ci_d
    )
    return(res)
}

#' Log2 fold change from posterior draws
#'
#' Computes the log2 ratio of two group means for every posterior draw and
#' summarises the draws.
#'
#' @inheritParams calc_cohenD_post
#'
#' @return A list with `logfc`, the posterior mean of the log2 fold change of
#'   `mu_1` over `mu_2`, and `ci`, its 2.5% and 97.5% quantiles (a 95%
#'   credible interval).
#'
#' @export
#' @examples
#' calc_logfc_post(c(4, 8), c(2, 2))
calc_logfc_post <- function(mu_1, mu_2) {
    logfc <- log2(mu_1 / mu_2)
    mean_logfc <- mean(logfc)
    ci_logfc <- stats::quantile(logfc, probs = c(0.025, 0.975))
    res <- list(
        "logfc" = mean_logfc,
        "ci" = ci_logfc
    )
    return(res)
}
