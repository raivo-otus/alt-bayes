# The models and their fitting. The outcome is standardised before fitting and
# the priors are fixed on that scale, so the Stan code is the same for every
# dataset and every number of groups: each model is compiled once per R
# session and later fits reuse it through update().

# Holds the first fit of each model in the session, which later fits update.
# The environment is kept in an R option rather than in the package: when R/ is
# sourced (targets::tar_source()) into a pipeline worker, the worker's global
# environment is reset between tasks, but its options are not, so each model
# is compiled once per worker instead of once per task.
.model_cache <- function() {
    cache <- getOption("altbayes.model_cache")
    if (!is.environment(cache)) {
        cache <- new.env(parent = emptyenv())
        options(altbayes.model_cache = cache)
    }
    cache
}

#' The two models
#'
#' Both have a Student-t likelihood with a log sd per group and a shared
#' degrees-of-freedom parameter. They differ in the group means:
#' * `"none"`: a mean per group, each with its own prior;
#' * `"partial"`: an overall mean plus group effects drawn from a normal
#'   distribution with an estimated sd (tau), which shrinks the group means
#'   toward each other (partial pooling).
#'
#' Weakly informative priors on the standardised scale (outcome with mean 0
#' and sd 1): means within a few sds of the overall mean, tau mostly below the
#' sd of the outcome, group sds within about e^-2 to e^2 times the overall sd,
#' and brms's default prior on nu. The partially pooled model has a funnel
#' when tau is near zero; brms's non-centred parameterisation and a higher
#' `adapt_delta` (0.999) keep the sampler out of it.
#'
#' @param pooling `"none"` or `"partial"`.
#' @return A list with the brms `formula`, the `priors` and the default
#'   sampler `control`.
#' @noRd
.model_spec <- function(pooling = c("none", "partial")) {
    pooling <- match.arg(pooling)
    shared <- c(
        brms::prior_string("normal(0, 1)", class = "b", dpar = "sigma"),
        brms::prior_string("gamma(2, 0.1)", class = "nu")
    )
    switch(pooling,
        none = list(
            formula = brms::bf(y ~ 0 + group, sigma ~ 0 + group),
            priors = c(brms::prior_string("normal(0, 2.5)", class = "b"),
                       shared),
            control = list()
        ),
        partial = list(
            formula = brms::bf(y ~ 1 + (1 | group), sigma ~ 0 + group),
            priors = c(
                brms::prior_string("normal(0, 2.5)", class = "Intercept"),
                brms::prior_string("normal(0, 1)", class = "sd"),
                shared
            ),
            control = list(adapt_delta = 0.999)
        )
    )
}

# Sampler settings: the model's defaults, overridden element by element by
# the user's `control`.
.sampler_control <- function(pooling, control = NULL) {
    utils::modifyList(.model_spec(pooling)$control,
                      if (is.null(control)) list() else control)
}

# The priors as text, for settings and reports.
.prior_text <- function(pooling = "none") {
    shared <- c(
        sigma = "normal(0, 1) on each group log sd (standardised scale)",
        nu = "gamma(2, 0.1) on the degrees of freedom"
    )
    if (pooling == "partial") {
        c(mu = "normal(0, 2.5) on the overall mean (standardised scale)",
          tau = paste("half-normal(0, 1) on the between-group sd of the",
                      "means (standardised scale)"),
          shared)
    } else {
        c(mu = "normal(0, 2.5) on each group mean (standardised scale)",
          shared)
    }
}

# The model to fit: "auto" pools the means when there are 3 or more groups.
# With 2 groups the between-group sd rests on a single difference, so its
# prior would set it almost alone.
.resolve_pooling <- function(pooling, k) {
    if (pooling == "auto") {
        return(if (k >= 3L) "partial" else "none")
    }
    if (pooling == "partial" && k < 3L) {
        warning("partial pooling of ", k, " groups: the between-group sd is ",
                "then set almost entirely by its prior; consider ",
                "`pooling = \"none\"`", call. = FALSE)
    }
    pooling
}

# Sampler warnings that .diagnose() reports itself, in one message.
.sampler_warning <- function(msg) {
    grepl(paste(
        "divergent transitions", "maximum treedepth", "Effective Samples Size",
        "R-hat", "Rhat", "pairs\\(\\)", "mc-stan.org/misc/warnings",
        sep = "|"
    ), msg)
}

#' Fit a model, compiling it only once per session
#'
#' Each model (`pooling = "none"` or `"partial"`) is compiled the first time
#' it is used in a session and reused after that.
#'
#' @param data The `data` element of `.prepare_data()`.
#' @param pooling `"none"` or `"partial"`.
#' @param ... Passed to [brms::brm()] or `update()`; overrides the defaults
#'   set here (`refresh = 0`, `silent = 2`). A `control` list is merged into
#'   the model's default one.
#' @return A `brmsfit`.
#' @noRd
.fit_model <- function(data, pooling, chains, iter, cores, seed, ...) {
    spec <- .model_spec(pooling)
    dots <- list(...)
    dots$control <- .sampler_control(pooling, dots[["control"]])
    args <- utils::modifyList(
        list(chains = chains, iter = iter, cores = cores,
             seed = if (is.null(seed)) NA else seed,
             refresh = 0, silent = 2),
        dots
    )
    cache <- .model_cache()
    template <- cache[[pooling]]
    fit <- withCallingHandlers(
        if (is.null(template)) {
            message("compiling the Stan model ",
                    if (pooling == "partial") "with" else "without",
                    " partial pooling (once per R session)")
            fit <- do.call(brms::brm, c(
                list(formula = spec$formula, data = data,
                     family = brms::student(), prior = spec$priors),
                args
            ))
            cache[[pooling]] <- fit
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

#' Forget the compiled models
#'
#' The first call of [bayes_compare()] in an R session compiles the Stan model
#' and keeps it; later calls reuse it. The models with and without partial
#' pooling are compiled separately, each once. This removes the kept models,
#' so the next call compiles again. It is rarely needed, for example to time
#' the compilation.
#'
#' @return `NULL`, invisibly.
#' @export
clear_model_cache <- function() {
    cache <- .model_cache()
    rm(list = ls(cache), envir = cache)
    invisible(NULL)
}
