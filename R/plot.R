# Plots of a bayes_compare result. They use only the result object (draws,
# data, tables), not the model, so they can move to a plotting package such
# as miaViz unchanged.

utils::globalVariables(c("group", "value", "contrast", "ymin", "ymax",
                         "xmin", "xmax"))

# Okabe-Ito colours, reordered so the first few read well on white.
.okabe_ito <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9",
                "#D55E00", "#999999", "#F0E442")

.group_colours <- function(groups) {
    k <- length(groups)
    cols <- if (k <= length(.okabe_ito)) {
        .okabe_ito[seq_len(k)]
    } else {
        grDevices::hcl.colors(k, "Dark 3")
    }
    stats::setNames(cols, groups)
}

#' Plot a group comparison
#'
#' Three standard figures:
#' * `"groups"`: the posterior of each group mean (median, 66% and `ci`
#'   credible intervals) beside the observed samples. With partial pooling, a
#'   diamond marks each group's sample mean, so the shrinkage shows.
#' * `"contrasts"`: the posterior of each difference between groups, with a
#'   line at zero, the region of practical equivalence shaded and the
#'   probabilities in the labels. This takes the place of the significance
#'   brackets of a post-hoc test.
#' * `"ppc"`: posterior predictive check, the density of the observed outcome
#'   in each group over densities of data simulated from the model. The model
#'   fits when they look alike.
#'
#' @param x A `bayes_compare` object from [bayes_compare()].
#' @param type Which figure: `"groups"`, `"contrasts"` or `"ppc"`.
#' @param scale For `type = "contrasts"`: the difference in units of the
#'   outcome (`"difference"`) or Cohen's d (`"d"`).
#' @param show.data For `type = "groups"`: show the samples.
#' @param ndraws For `type = "ppc"`: number of simulated datasets.
#' @param ... Not used.
#' @return A ggplot object.
#' @export
plot.bayes_compare <- function(x, type = c("groups", "contrasts", "ppc"),
                               scale = c("difference", "d"), show.data = TRUE,
                               ndraws = 50, ...) {
    type <- match.arg(type)
    scale <- match.arg(scale)
    switch(type,
        groups = .plot_groups(x, show.data),
        contrasts = .plot_contrasts(x, scale),
        ppc = .plot_ppc(x, ndraws)
    )
}

.plot_groups <- function(x, show.data) {
    s <- x$settings
    mu <- x$draws$mu
    groups <- colnames(mu)
    post <- data.frame(
        group = factor(rep(groups, each = nrow(mu)), levels = groups),
        value = as.vector(mu)
    )
    p <- ggplot2::ggplot(post, ggplot2::aes(x = group, y = value,
                                            fill = group))
    if (show.data && !is.null(x$data)) {
        obs <- data.frame(
            group = factor(x$data[[s$group]], levels = groups),
            value = x$data[[s$outcome]]
        )
        p <- p + ggdist::geom_dots(
            data = obs, ggplot2::aes(colour = group), side = "left",
            alpha = 0.6, scale = 0.45
        )
    }
    p <- p +
        ggdist::stat_halfeye(.width = c(0.66, s$ci),
                             point_interval = "median_qi", alpha = 0.8,
                             scale = 0.6)
    # With partial pooling, the sample means show how far each posterior
    # mean was shrunk toward the others.
    shrink <- .pooled(x) && !is.null(x$data)
    if (shrink) {
        means <- tapply(x$data[[s$outcome]],
                        factor(x$data[[s$group]], levels = groups), mean)
        means <- data.frame(group = factor(groups, levels = groups),
                            value = as.vector(means[groups]))
        p <- p + ggplot2::geom_point(
            data = means, inherit.aes = FALSE,
            ggplot2::aes(x = group, y = value), shape = 23, size = 2.5,
            fill = "white", colour = "grey20",
            position = ggplot2::position_nudge(x = -0.08)
        )
    }
    p +
        ggplot2::scale_fill_manual(values = .group_colours(groups),
                                   guide = "none") +
        ggplot2::scale_colour_manual(values = .group_colours(groups),
                                     guide = "none") +
        ggplot2::labs(
            x = s$group, y = s$outcome,
            title = paste("Group means of", s$outcome),
            subtitle = paste0(
                "Posterior of each ",
                if (.pooled(x)) "partially pooled ", "mean: median, 66% and ",
                format(100 * s$ci), "% CrI",
                if (shrink) "; diamonds: sample means",
                if (show.data && !is.null(x$data)) "; dots: samples"
            )
        ) +
        ggplot2::theme_minimal()
}

# Draws of each contrast on the chosen scale, and the half-width of the ROPE
# on that scale for each contrast.
.contrast_draws <- function(x, scale) {
    mu <- x$draws$mu
    sigma <- x$draws$sigma
    k <- x$contrasts
    s <- x$settings
    rows <- lapply(seq_len(nrow(k)), function(i) {
        a <- k$group1[i]
        b <- k$group2[i]
        pooled <- sqrt((sigma[, a]^2 + sigma[, b]^2) / 2)
        diff <- mu[, a] - mu[, b]
        value <- if (scale == "d") diff / pooled else diff
        # The ROPE is fixed on its own scale; on the other one it is drawn at
        # the posterior median of the pooled sd.
        rope <- if (is.null(s$rope)) {
            NA_real_
        } else if ((s$rope.scale == "d") == (scale == "d")) {
            s$rope
        } else if (s$rope.scale == "d") {
            s$rope * stats::median(pooled)
        } else {
            s$rope / stats::median(pooled)
        }
        list(draws = value, rope = rope)
    })
    list(
        draws = lapply(rows, `[[`, "draws"),
        rope = vapply(rows, `[[`, numeric(1), "rope")
    )
}

.plot_contrasts <- function(x, scale) {
    s <- x$settings
    k <- x$contrasts
    cd <- .contrast_draws(x, scale)
    labels <- paste0(k$contrast, "\nP(>0) = ", .fmt_p(k$p_greater))
    if (!is.null(k$p_in_rope)) {
        labels <- paste0(labels, ", P(ROPE) = ", .fmt_p(k$p_in_rope))
    }
    # first contrast at the top
    lv <- rev(labels)
    post <- data.frame(
        contrast = factor(rep(labels, lengths(cd$draws)), levels = lv),
        value = unlist(cd$draws)
    )
    p <- ggplot2::ggplot(post, ggplot2::aes(x = value, y = contrast)) +
        ggplot2::geom_blank()
    if (!is.null(s$rope)) {
        pos <- match(labels, lv)
        band <- data.frame(xmin = -cd$rope, xmax = cd$rope,
                           ymin = pos - 0.1, ymax = pos + 0.9)
        p <- p + ggplot2::geom_rect(
            data = band, inherit.aes = FALSE, fill = "grey60", alpha = 0.25,
            ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax)
        )
    }
    rope_note <- if (!is.null(s$rope)) {
        paste0(
            "Shaded: region of practical equivalence, ", .rope_label(x),
            if ((s$rope.scale == "d") != (scale == "d"))
                " (drawn at the posterior median of the pooled sd)"
        )
    }
    p +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
        ggdist::stat_halfeye(.width = c(0.66, s$ci),
                             point_interval = "median_qi",
                             fill = .okabe_ito[1], alpha = 0.7) +
        ggplot2::labs(
            x = if (scale == "d") {
                "Cohen's d"
            } else {
                paste("Difference in", s$outcome)
            },
            y = NULL,
            title = paste("Differences in", s$outcome, "between groups"),
            subtitle = paste0("Posterior median, 66% and ",
                              format(100 * s$ci), "% CrI"),
            caption = rope_note
        ) +
        ggplot2::theme_minimal()
}

.plot_ppc <- function(x, ndraws) {
    if (is.null(x$fit)) {
        stop("the posterior predictive check needs the model: run ",
             "bayes_compare() with keep.fit = TRUE", call. = FALSE)
    }
    s <- x$settings
    y <- x$data[[s$outcome]]
    # The model is fitted to the standardised outcome; simulate on that scale
    # and convert back.
    yrep <- brms::posterior_predict(x$fit, ndraws = ndraws)
    yrep <- mean(y) + stats::sd(y) * yrep
    bayesplot::ppc_dens_overlay_grouped(y, yrep, group = x$data[[s$group]]) +
        ggplot2::labs(x = s$outcome,
                      title = "Posterior predictive check",
                      subtitle = "Observed (dark) and simulated (light) data")
}
