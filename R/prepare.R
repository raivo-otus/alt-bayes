# Input checks and data preparation for bayes_compare().

# A single non-missing string, for column-name arguments.
.check_string <- function(x, arg) {
    if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
        stop("`", arg, "` must be a single column name", call. = FALSE)
    }
}

#' Prepare the data for the model
#'
#' Takes the outcome and the grouping column out of `x`, drops samples where
#' either is missing, standardises the outcome and recodes the groups to safe
#' internal names (`g1`, `g2`, ...), so brms never alters a level name.
#'
#' @return A list with `data` (columns `y`, standardised, and `group`, the
#'   internal codes), `y` and `group` (the outcome and the groups as given,
#'   after dropping missing values), `center` and `scale` (to undo the
#'   standardisation), `levels` and `codes` (group names and their internal
#'   codes, in the same order) and `n` (samples per group).
#' @noRd
.prepare_data <- function(x, outcome, group, reference = NULL) {
    if (methods::is(x, "SummarizedExperiment")) {
        x <- as.data.frame(SummarizedExperiment::colData(x))
    }
    if (!is.data.frame(x)) {
        stop("`x` must be a data frame or a SummarizedExperiment", call. = FALSE)
    }
    .check_string(outcome, "outcome")
    .check_string(group, "group")
    absent <- setdiff(c(outcome, group), names(x))
    if (length(absent) > 0L) {
        stop("column(s) not found in the data: ",
             paste0("'", absent, "'", collapse = ", "), call. = FALSE)
    }
    if (identical(outcome, group)) {
        stop("`outcome` and `group` must be different columns", call. = FALSE)
    }

    y <- x[[outcome]]
    g <- x[[group]]
    if (!is.numeric(y)) {
        stop("the outcome column '", outcome, "' must be numeric", call. = FALSE)
    }
    keep <- !is.na(y) & !is.na(g)
    if (any(!keep)) {
        message("dropped ", sum(!keep), " sample(s) with a missing outcome ",
                "or group")
    }
    y <- y[keep]
    g <- droplevels(as.factor(g[keep]))
    if (any(!is.finite(y))) {
        stop("the outcome column '", outcome, "' has infinite values",
             call. = FALSE)
    }

    if (!is.null(reference)) {
        .check_string(reference, "reference")
        if (!reference %in% levels(g)) {
            stop("`reference` '", reference, "' is not a level of '", group,
                 "'; levels are: ", paste(levels(g), collapse = ", "),
                 call. = FALSE)
        }
        g <- stats::relevel(g, ref = reference)
    }
    if (nlevels(g) < 2L) {
        stop("the group column '", group, "' needs at least 2 groups with ",
             "data", call. = FALSE)
    }
    n <- tabulate(g, nbins = nlevels(g))
    if (any(n < 2L)) {
        stop("every group needs at least 2 samples; too few in: ",
             paste(levels(g)[n < 2L], collapse = ", "), call. = FALSE)
    }

    center <- mean(y)
    scale <- stats::sd(y)
    if (!(scale > 0)) {
        stop("the outcome column '", outcome, "' is constant", call. = FALSE)
    }

    codes <- paste0("g", seq_len(nlevels(g)))
    list(
        data = data.frame(
            y = (y - center) / scale,
            group = factor(codes[as.integer(g)], levels = codes)
        ),
        y = y,
        group = g,
        center = center,
        scale = scale,
        levels = levels(g),
        codes = codes,
        n = stats::setNames(n, levels(g))
    )
}
