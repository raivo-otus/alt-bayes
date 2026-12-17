# Partial pooling of the group means, without fitting a model.

test_that("auto pools the means with 3 or more groups", {
    expect_equal(.resolve_pooling("auto", 2L), "none")
    expect_equal(.resolve_pooling("auto", 3L), "partial")
    expect_equal(.resolve_pooling("auto", 10L), "partial")
    expect_equal(.resolve_pooling("none", 5L), "none")
    expect_silent(.resolve_pooling("partial", 3L))
    expect_warning(out <- .resolve_pooling("partial", 2L), "prior")
    expect_equal(out, "partial")
})

test_that("bayes_compare rejects an unknown pooling", {
    df <- data.frame(y = 1:6, g = rep(c("a", "b"), 3))
    expect_error(bayes_compare(df, "y", "g", pooling = "full"), "arg")
})

test_that("the two models differ only in the group means", {
    none <- .model_spec("none")
    partial <- .model_spec("partial")
    expect_equal(as.character(none$formula$formula)[3], "0 + group")
    expect_equal(as.character(partial$formula$formula)[3], "1 + (1 | group)")
    # the sds are modelled the same way in both
    expect_equal(deparse(none$formula$pforms$sigma),
                 deparse(partial$formula$pforms$sigma))
    expect_setequal(partial$priors$class, c("Intercept", "sd", "b", "nu"))
    expect_equal(partial$priors$prior[partial$priors$class == "sd"],
                 "normal(0, 1)")
    expect_error(.model_spec("full"))
})

test_that("the pooled model samples more carefully, unless told otherwise", {
    expect_equal(.sampler_control("none"), list())
    expect_equal(.sampler_control("partial"), list(adapt_delta = 0.999))
    expect_equal(.sampler_control("partial", list(adapt_delta = 0.9)),
                 list(adapt_delta = 0.9))
    # other settings are added, the default adapt_delta kept
    expect_equal(.sampler_control("partial", list(max_treedepth = 12)),
                 list(adapt_delta = 0.999, max_treedepth = 12))
})

test_that("the priors are described for each model", {
    expect_named(.prior_text("none"), c("mu", "sigma", "nu"))
    expect_named(.prior_text("partial"), c("mu", "tau", "sigma", "nu"))
    expect_match(.prior_text("partial")[["tau"]], "half-normal\\(0, 1\\)")
})

test_that("a pooled result keeps tau and says how it was modelled", {
    res <- fake_pooled_result()
    expect_equal(res$settings$pooling, "partial")
    expect_length(res$draws$tau, 4000)
    expect_named(res$settings$priors, c("mu", "tau", "sigma", "nu"))
    expect_null(fake_result()$draws$tau)
    # tau goes with partial pooling and only with it
    expect_error(fake_result(pooling = "partial"))
    expect_error(fake_result(tau = rep(0.3, 4000)))
})

test_that("print and summary show the pooled model and tau", {
    expect_snapshot(print(fake_pooled_result()))
    expect_snapshot(summary(fake_pooled_result()))
})

test_that("report_methods describes partial pooling", {
    expect_snapshot(writeLines(strwrap(report_methods(fake_pooled_result()))))
    txt <- report_methods(fake_result())
    expect_false(grepl("pooled|tau", txt))
})

test_that("the groups plot of a pooled result marks the sample means", {
    res <- fake_pooled_result()
    p <- plot(res)
    expect_no_error(ggplot2::ggplot_build(p))
    pts <- Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers)
    expect_length(pts, 1)
    expect_equal(pts[[1]]$data$value,
                 as.vector(tapply(res$data$shannon, res$data$Age, mean)))
    expect_match(p$labels$subtitle, "diamonds: sample means")
    # not without pooling
    p <- plot(fake_result())
    expect_length(Filter(function(l) inherits(l$geom, "GeomPoint"),
                         p$layers), 0)
})
