# Posterior draws of the group means and sds, on the scale of the outcome.

# Draws of the named variables as a plain matrix (draws in rows).
.draws_matrix <- function(fit, variables) {
    m <- posterior::as_draws_matrix(fit, variable = variables)
    matrix(as.numeric(m), nrow = nrow(m), dimnames = list(NULL, variables))
}

#' Group means and sds from the fitted model
#'
#' Reads the draws of the group coefficients and undoes the standardisation:
#' `mu = center + scale * b` and `sigma = scale * exp(b_sigma)`, since brms
#' models sigma on the log scale.
#'
#' @param fit A `brmsfit` from `.fit_model()`.
#' @param prep The output of `.prepare_data()`.
#' @return A list with `mu` and `sigma`, matrices with one row per draw and
#'   one column per group (named by the group), and `nu`, a vector.
#' @noRd
.extract_draws <- function(fit, prep) {
    b <- .draws_matrix(fit, paste0("b_group", prep$codes))
    b_sigma <- .draws_matrix(fit, paste0("b_sigma_group", prep$codes))
    mu <- prep$center + prep$scale * b
    sigma <- prep$scale * exp(b_sigma)
    colnames(mu) <- colnames(sigma) <- prep$levels
    list(mu = mu, sigma = sigma, nu = as.numeric(.draws_matrix(fit, "nu")))
}
