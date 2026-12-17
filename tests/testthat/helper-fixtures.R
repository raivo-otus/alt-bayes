# Made-up posterior draws and results, so tests of the summaries, methods,
# plots and reports need neither Stan nor random numbers.

# Normal quantiles in a fixed shuffled order. `mult` must be coprime with `n`;
# different values give differently shuffled columns.
fake_draws <- function(mean, sd, mult, n = 4000) {
    x <- stats::qnorm(stats::ppoints(n), mean, sd)
    x[order((seq_len(n) * mult) %% n)]
}

fake_diagnostics <- function(ok = TRUE) {
    data.frame(
        max_rhat = if (ok) 1.001 else 1.05,
        min_ess_bulk = if (ok) 3000 else 150,
        min_ess_tail = if (ok) 2500 else 120,
        divergent = if (ok) 0L else 3L,
        max_treedepth = 0L,
        draws = 4000L,
        ok = ok
    )
}

# A three-group result shaped like the age comparison in the reports.
fake_result <- function(...) {
    groups <- c("Adult", "Elderly", "Middle age")
    mu <- cbind(
        fake_draws(1.46, 0.14, 7919),
        fake_draws(1.31, 0.24, 104729),
        fake_draws(0.89, 0.14, 1299709)
    )
    sigma <- cbind(
        fake_draws(0.64, 0.10, 15485863),
        fake_draws(0.90, 0.12, 32452843),
        fake_draws(0.49, 0.09, 49979687)
    )
    colnames(mu) <- colnames(sigma) <- groups
    n <- c(Adult = 20L, Elderly = 15L, `Middle age` = 23L)
    data <- data.frame(
        shannon = unlist(lapply(seq_along(groups), function(i) {
            stats::qnorm(stats::ppoints(n[i]), mu[1, i], sigma[1, i])
        })),
        Age = factor(rep(groups, n), levels = groups)
    )
    args <- list(
        mu = mu, sigma = sigma, n = n, nu = fake_draws(24, 14, 7),
        outcome = "shannon", group = "Age", data = data,
        diagnostics = fake_diagnostics(),
        sampler = list(
            chains = 4, iter = 2000, warmup = 1000, seed = 1, adapt_delta = 0.8,
            versions = c(altbayes = "0.0.0.9000", brms = "2.23.0",
                         rstan = "2.32.7")
        )
    )
    # `[<-` with a list keeps NULL values, such as rope = NULL
    extra <- list(...)
    args[names(extra)] <- extra
    do.call(new_bayes_compare, args)
}

# The same result from the model with partial pooling: tau draws (kept
# positive) and the sampler setting that model uses.
fake_pooled_result <- function(...) {
    args <- list(
        pooling = "partial",
        tau = exp(fake_draws(log(0.3), 0.5, 86028121)),
        sampler = list(
            chains = 4, iter = 2000, warmup = 1000, seed = 1,
            adapt_delta = 0.999,
            versions = c(altbayes = "0.0.0.9000", brms = "2.23.0",
                         rstan = "2.32.7")
        )
    )
    extra <- list(...)
    args[names(extra)] <- extra
    do.call(fake_result, args)
}
