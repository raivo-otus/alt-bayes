# The model and its fitting. The outcome is standardised before fitting and
# the priors are fixed on that scale, so the Stan code is the same for every
# dataset and every number of groups: the model is compiled once per R session
# and later fits reuse it through update().

# Holds the first fitted model of the session, which later fits update. The
# environment is kept in an R option rather than in the package: when R/ is
# sourced (targets::tar_source()) into a pipeline worker, the worker's global
# environment is reset between tasks, but its options are not, so the model is
# compiled once per worker instead of once per task.
.model_cache <- function() {
    cache <- getOption("altbayes.model_cache")
    if (!is.environment(cache)) {
        cache <- new.env(parent = emptyenv())
        options(altbayes.model_cache = cache)
    }
    cache
}

.model_formula <- function() {
    brms::bf(y ~ 0 + group, sigma ~ 0 + group)
}

# Weakly informative priors on the standardised scale (outcome with mean 0
# and sd 1): group means within a few sds of the overall mean, group sds within
# about e^-2 to e^2 times the overall sd, and brms's default prior on nu.
.model_priors <- function() {
    c(
        brms::prior_string("normal(0, 2.5)", class = "b"),
        brms::prior_string("normal(0, 1)", class = "b", dpar = "sigma"),
        brms::prior_string("gamma(2, 0.1)", class = "nu")
    )
}

# The priors as text, for settings and reports.
.prior_text <- function() {
    c(
        mu = "normal(0, 2.5) on each group mean (standardised scale)",
        sigma = "normal(0, 1) on each group log sd (standardised scale)",
        nu = "gamma(2, 0.1) on the degrees of freedom"
    )
}

# Sampler warnings that .diagnose() reports itself, in one message.
.sampler_warning <- function(msg) {
    grepl(paste(
        "divergent transitions", "maximum treedepth", "Effective Samples Size",
        "R-hat", "Rhat", "pairs\\(\\)", "mc-stan.org/misc/warnings",
        sep = "|"
    ), msg)
}

#' Fit the model, compiling it only once per session
#'
#' @param data The `data` element of `.prepare_data()`.
#' @param ... Passed to [brms::brm()] or `update()`; overrides the defaults
#'   set here (`refresh = 0`, `silent = 2`).
#' @return A `brmsfit`.
#' @noRd
.fit_model <- function(data, chains, iter, cores, seed, ...) {
    args <- utils::modifyList(
        list(chains = chains, iter = iter, cores = cores,
             seed = if (is.null(seed)) NA else seed,
             refresh = 0, silent = 2),
        list(...)
    )
    cache <- .model_cache()
    template <- cache$template
    fit <- withCallingHandlers(
        if (is.null(template)) {
            message("compiling the Stan model (once per R session)")
            fit <- do.call(brms::brm, c(
                list(formula = .model_formula(), data = data,
                     family = brms::student(), prior = .model_priors()),
                args
            ))
            cache$template <- fit
            fit
        } else {
            do.call(stats::update, c(
                list(object = template, newdata = data, recompile = FALSE),
                args
            ))
        },
        warning = function(w) {
            if (.sampler_warning(conditionMessage(w))) {
                invokeRestart("muffleWarning")
            }
        }
    )
    fit
}

#' Forget the compiled model
#'
#' The first call of [bayes_compare()] in an R session compiles the Stan model
#' and keeps it; later calls reuse it. This removes the kept model, so the next
#' call compiles again. It is rarely needed, for example to time the
#' compilation.
#'
#' @return `NULL`, invisibly.
#' @export
clear_model_cache <- function() {
    cache <- .model_cache()
    rm(list = ls(cache), envir = cache)
    invisible(NULL)
}
