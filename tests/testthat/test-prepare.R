df <- data.frame(
    shannon = c(1.2, 1.5, 1.1, 2.3, 2.0, 2.6, 0.9, 1.0),
    Age = c("Adult", "Adult", "Adult", "Middle age", "Middle age",
            "Middle age", "Elderly", "Elderly")
)

test_that("the outcome is standardised and can be restored", {
    p <- .prepare_data(df, "shannon", "Age")
    expect_equal(mean(p$data$y), 0)
    expect_equal(sd(p$data$y), 1)
    expect_equal(p$center + p$scale * p$data$y, df$shannon)
})

test_that("groups get safe internal codes in the order of the levels", {
    p <- .prepare_data(df, "shannon", "Age")
    # a character column is sorted alphabetically
    expect_equal(p$levels, c("Adult", "Elderly", "Middle age"))
    expect_equal(p$codes, c("g1", "g2", "g3"))
    expect_equal(levels(p$data$group), p$codes)
    expect_equal(as.integer(p$data$group), as.integer(p$group))
    expect_equal(p$n, c(Adult = 3L, Elderly = 2L, `Middle age` = 3L))
})

test_that("a factor keeps its level order and the reference comes first", {
    f <- df
    f$Age <- factor(f$Age, levels = c("Middle age", "Adult", "Elderly"))
    expect_equal(.prepare_data(f, "shannon", "Age")$levels,
                 c("Middle age", "Adult", "Elderly"))
    expect_equal(.prepare_data(f, "shannon", "Age", reference = "Elderly")$levels,
                 c("Elderly", "Middle age", "Adult"))
})

test_that("missing values are dropped with a message", {
    f <- df
    f$shannon[1] <- NA
    f$Age[4] <- NA
    expect_message(p <- .prepare_data(f, "shannon", "Age"), "dropped 2")
    expect_equal(sum(p$n), 6)
})

test_that("bad input stops with a clear error", {
    expect_error(.prepare_data(as.matrix(df), "shannon", "Age"), "data frame")
    expect_error(.prepare_data(df, "chao1", "Age"), "'chao1'")
    expect_error(.prepare_data(df, c("shannon", "Age"), "Age"),
                 "single column name")
    expect_error(.prepare_data(df, "shannon", "shannon"), "different columns")
    expect_error(.prepare_data(df, "Age", "shannon"), "must be numeric")
    expect_error(.prepare_data(df[1:3, ], "shannon", "Age"), "at least 2 groups")
    expect_error(.prepare_data(df[1:7, ], "shannon", "Age"),
                 "too few in: Elderly")
    expect_error(.prepare_data(df, "shannon", "Age", reference = "Child"),
                 "not a level")
    f <- df
    f$shannon <- 1
    expect_error(.prepare_data(f, "shannon", "Age"), "constant")
    f$shannon[1] <- Inf
    expect_error(.prepare_data(f, "shannon", "Age"), "infinite")
})

test_that("a SummarizedExperiment is read from its colData", {
    skip_if_not_installed("SummarizedExperiment")
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(1, nrow = 2, ncol = nrow(df))),
        colData = df
    )
    expect_equal(.prepare_data(se, "shannon", "Age")$y, df$shannon)
})

test_that("the other arguments are checked", {
    expect_error(.check_args(0.1, 1.5, "cohens_d", 4, 2000, TRUE), "`ci`")
    expect_error(.check_args(-1, 0.95, "cohens_d", 4, 2000, TRUE), "`rope`")
    expect_error(.check_args(0.1, 0.95, "hedges_g", 4, 2000, TRUE),
                 "unknown `effects`")
    expect_error(.check_args(0.1, 0.95, NULL, 2.5, 2000, TRUE), "`chains`")
    expect_error(.check_args(0.1, 0.95, NULL, 4, 2000, "yes"), "`keep.fit`")
    expect_silent(.check_args(NULL, 0.9, NULL, 4, 2000, FALSE))
})
