# Validation of bayes_compare() by simulation
Rasmus Hindström
2026-12-17

- [0. Summary](#0-summary)
- [1. Design](#1-design)
- [2. False positives](#2-false-positives)
  - [2.1. Many groups](#21-many-groups)
  - [2.2. Partial pooling](#22-partial-pooling)
- [3. Power](#3-power)
- [4. Intervals and estimates](#4-intervals-and-estimates)
- [5. Negligible differences](#5-negligible-differences)
- [6. Conclusions](#6-conclusions)
- [Appendix: all results](#appendix-all-results)
- [Session Info](#session-info)

# 0. Summary

`bayes_compare()` was checked on simulated data, in 19 scenarios of 200
replicates each, without and with partial pooling of the group means,
against four classical methods. In short:

- **Two groups, normal data: as well calibrated as the Welch t-test.**
  False positives at the nominal 5% and 95% intervals that cover the
  truth 95% of the time.
- **Heavy tails, outliers and skew: more precise estimates.** The
  Student-t model gives extreme values less weight, so its estimates are
  closer to the truth than those of the classical methods, and its error
  rates stay at or below 5%.
- **Normal data: slightly less power than Welch’s t-test.** The price of
  robustness.
- **Without pooling, no adjustment for multiple comparisons.** With five
  groups, one replicate in five had at least one false positive, against
  about one in twenty for Tukey, Games-Howell and Dunn.
- **Partial pooling controls false positives across many groups.** With
  no true differences among 3, 5 or 10 groups, at most 3% of the
  replicates had a false positive, fewer than with Tukey’s test, with no
  threshold that depends on the number of comparisons. That is why it is
  the default with 3 or more groups; its price follows.
- **Pooling costs power when one group stands out.** It shrinks that
  group toward the others: with five groups and one shifted by 1 sd, it
  found 18% of the true differences (Tukey 27%), understated them by
  about 40%, and its intervals covered them 88% of the time. With ten
  groups whose means were spread evenly, it found more than Tukey’s test
  (31% against 18%).
- **Too narrow intervals for a very small, very variable group.** Five
  samples with three times the sd of a group of 30 gave more false
  positives than Welch’s test.
- **“No meaningful difference” was never shown.** With up to 30 samples
  per group, no truly null contrast reached P(ROPE) \> 0.95 for the
  default ROPE of \|d\| ≤ 0.1.

The numbers, and what they mean for the next version, follow.

# 1. Design

The pipeline in `_targets.R` simulates data with known group means and
compares the groups with `bayes_compare()`, without and with partial
pooling, and with four classical methods:

| Method | What it is | Adjusted for multiple comparisons |
|----|----|----|
| Bayesian | `bayes_compare(pooling = "none")`: robust Student-t model with group-specific means and sds; a difference is declared when pd \> 0.975 | No |
| Bayesian pooled | `bayes_compare(pooling = "partial")`, the default with 3 or more groups: the same model with partially pooled means (fitted only with 3 or more groups); same decision rule | By shrinkage of the means, not of the p-values |
| Welch | Welch t-test of each pair | No |
| Tukey | ANOVA and Tukey’s honest significant differences (equal variances) | Yes |
| Games-Howell | Games-Howell test (unequal variances) | Yes |
| Dunn | Kruskal-Wallis follow-up: Dunn’s rank test, Benjamini-Hochberg adjustment | Yes |

The classical methods declare a difference when p \< 0.05. For the
Bayesian models, pd \> 0.975 is the same two-sided 5% level, since p ≈
2(1 − pd) without pooling.

Each scenario sets the number of groups, their sizes and sds, the true
difference and the shape of the data. All groups have mean 0 and sd 1,
except that the first group may differ in size and sd and the last group
may have its mean shifted. In two scenarios with many groups the means
are instead spread evenly from 0 to the shift, so that every pair
differs. Errors are normal, heavy-tailed (t with 3 degrees of freedom),
normal with 5% outliers, or right-skewed (lognormal), always scaled to
mean 0 and sd 1, so the true difference in means is known exactly.

``` r
library(ggplot2)
pkgload::load_all(here::here(), quiet = TRUE)

summary_tab <- targets::tar_read(sim_summary)

label <- function(s) {
    paste0(
        s$k, " groups, n = ", ifelse(s$n1 == s$n, s$n, paste0(s$n1, " & ", s$n)),
        ifelse(s$sd1 != 1, paste0(", sd ", s$sd1, ":1"), ""),
        ifelse(s$shift != 0, paste0(", shift ", s$shift), ""),
        ifelse(s$pattern == "spread", " spread", ""),
        ", ", s$dist
    )
}
summary_tab$label <- label(summary_tab)
# scenarios in the order of simulation_scenarios(), first at the top
summary_tab$label <- factor(summary_tab$label,
                            levels = rev(unique(summary_tab$label)))
methods <- c("Bayesian", "Bayesian pooled", "Welch", "Games-Howell", "Tukey",
             "Dunn")
summary_tab$method <- factor(summary_tab$method, levels = methods)
method_colours <- c(Bayesian = "#0072B2", `Bayesian pooled` = "#56B4E9",
                    Welch = "#E69F00",
                    `Games-Howell` = "#009E73", Tukey = "#CC79A7",
                    Dunn = "#999999")
reps <- max(summary_tab$reps)

# One value of the summary, formatted, for the text
val <- function(scenario, method, column) {
    summary_tab[summary_tab$scenario == scenario &
                    summary_tab$method == method, column]
}
pct <- function(scenario, method, column, accuracy = 0.1) {
    scales::percent(val(scenario, method, column), accuracy = accuracy)
}
num <- function(scenario, method, column, digits = 2) {
    sprintf(paste0("%.", digits, "f"), val(scenario, method, column))
}
```

| scenario | description |
|:---|:---|
| null_k2_n10_normal | 2 groups, n = 10, normal |
| null_k2_n30_normal | 2 groups, n = 30, normal |
| null_k2_n10_sd3_normal | 2 groups, n = 10, sd 3:1, normal |
| null_k2_n10_t3 | 2 groups, n = 10, t3 |
| null_k2_n10_skewed | 2 groups, n = 10, skewed |
| null_k2_n5v30_sd3_normal | 2 groups, n = 5 & 30, sd 3:1, normal |
| null_k3_n5_normal | 3 groups, n = 5, normal |
| null_k3_n10_normal | 3 groups, n = 10, normal |
| null_k5_n10_normal | 5 groups, n = 10, normal |
| alt_k2_n10_shift1_normal | 2 groups, n = 10, shift 1, normal |
| alt_k2_n30_shift0.5_normal | 2 groups, n = 30, shift 0.5, normal |
| alt_k2_n10_shift1_outliers | 2 groups, n = 10, shift 1, outliers |
| alt_k2_n10_shift1_skewed | 2 groups, n = 10, shift 1, skewed |
| alt_k3_n10_shift1_normal | 3 groups, n = 10, shift 1, normal |
| alt_k3_n10_sd3_shift1_normal | 3 groups, n = 10, sd 3:1, shift 1, normal |
| null_k10_n10_normal | 10 groups, n = 10, normal |
| alt_k5_n10_shift1_normal | 5 groups, n = 10, shift 1, normal |
| alt_k5_n10_shift1.5_spread_normal | 5 groups, n = 10, shift 1.5 spread, normal |
| alt_k10_n10_shift2_spread_normal | 10 groups, n = 10, shift 2 spread, normal |

Scenarios. ‘n = 5 & 30’: the first group has 5 samples, the others 30.
‘sd 3:1’: the first group’s sd is 3 times the others’. ‘shift’: true
difference of the last group’s mean, in sds; ‘shift spread’: the means
are evenly spaced from 0 to the shift.

Each scenario was replicated 200 times. With 200 replicates the Monte
Carlo standard error of a rate near 5% is about 1.5 percentage points;
error bars below are ±2 standard errors.

# 2. False positives

In scenarios with no true difference, a well-calibrated method declares
a difference in 5% of the contrasts.

![](validation_files/figure-commonmark/fpr-1.png)

With two groups and normal data, the Bayesian model declared a
difference in 5.0% of the null replicates with 10 samples per group and
5.0% with 30, as the Welch t-test did (6.0% and 4.5%). With unequal sds,
heavy tails or skew it stayed at or below 5%; with heavy tails it was
conservative (1.5%), as were the t-tests.

The hard case is a small group with a large sd beside a large group with
a small one (5 and 30 samples, sds 3 and 1). Tukey’s test, which assumes
equal variances, declared a difference in 34.5% of the replicates and
Dunn’s test in 19.5%: Dunn’s test compares distributions, not means, so
it responds to the difference in spread. The Bayesian model declared a
difference in 9.0%, more than Welch’s and Games-Howell’s 7.0%. With 200
replicates the Monte Carlo error is about 2 percentage points, so the
excess over 5% is real but modest. It comes from intervals that are too
narrow (section 4).

## 2.1. Many groups

With more than two groups, the family-wise error rate is the share of
replicates with at least one false positive among the truly null
contrasts.

| Scenario | Method | Per contrast | Family-wise |
|:---|:---|:---|:---|
| 3 groups, n = 5, normal | Bayesian | 2.8% | 7.0% |
| 3 groups, n = 5, normal | Bayesian pooled | 1.0% | 3.0% |
| 3 groups, n = 5, normal | Dunn | 2.5% | 5.5% |
| 3 groups, n = 5, normal | Games-Howell | 2.2% | 5.5% |
| 3 groups, n = 5, normal | Tukey | 2.7% | 5.5% |
| 3 groups, n = 5, normal | Welch | 4.0% | 9.0% |
| 3 groups, n = 10, normal | Bayesian | 4.5% | 10.5% |
| 3 groups, n = 10, normal | Bayesian pooled | 1.0% | 1.5% |
| 3 groups, n = 10, normal | Dunn | 2.8% | 5.5% |
| 3 groups, n = 10, normal | Games-Howell | 2.8% | 6.0% |
| 3 groups, n = 10, normal | Tukey | 2.3% | 5.0% |
| 3 groups, n = 10, normal | Welch | 4.7% | 11.0% |
| 5 groups, n = 10, normal | Bayesian | 3.4% | 20.0% |
| 5 groups, n = 10, normal | Bayesian pooled | 0.4% | 2.0% |
| 5 groups, n = 10, normal | Dunn | 0.8% | 5.0% |
| 5 groups, n = 10, normal | Games-Howell | 0.8% | 6.0% |
| 5 groups, n = 10, normal | Tukey | 0.8% | 5.5% |
| 5 groups, n = 10, normal | Welch | 4.6% | 27.0% |
| 3 groups, n = 10, shift 1, normal | Bayesian | 3.5% | 3.5% |
| 3 groups, n = 10, shift 1, normal | Bayesian pooled | 1.5% | 1.5% |
| 3 groups, n = 10, shift 1, normal | Dunn | 1.0% | 1.0% |
| 3 groups, n = 10, shift 1, normal | Games-Howell | 0.5% | 0.5% |
| 3 groups, n = 10, shift 1, normal | Tukey | 1.0% | 1.0% |
| 3 groups, n = 10, shift 1, normal | Welch | 4.5% | 4.5% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Bayesian | 6.0% | 6.0% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Bayesian pooled | 2.0% | 2.0% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Dunn | 6.5% | 6.5% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Games-Howell | 2.5% | 2.5% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Tukey | 8.5% | 8.5% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Welch | 6.0% | 6.0% |
| 10 groups, n = 10, normal | Bayesian | 3.6% | 54.0% |
| 10 groups, n = 10, normal | Bayesian pooled | 0.2% | 3.0% |
| 10 groups, n = 10, normal | Dunn | 0.1% | 2.5% |
| 10 groups, n = 10, normal | Games-Howell | 0.2% | 7.0% |
| 10 groups, n = 10, normal | Tukey | 0.1% | 4.0% |
| 10 groups, n = 10, normal | Welch | 4.4% | 59.5% |
| 5 groups, n = 10, shift 1, normal | Bayesian | 3.9% | 17.5% |
| 5 groups, n = 10, shift 1, normal | Bayesian pooled | 1.1% | 5.0% |
| 5 groups, n = 10, shift 1, normal | Dunn | 1.2% | 5.5% |
| 5 groups, n = 10, shift 1, normal | Games-Howell | 0.8% | 5.0% |
| 5 groups, n = 10, shift 1, normal | Tukey | 0.8% | 4.0% |
| 5 groups, n = 10, shift 1, normal | Welch | 4.6% | 21.5% |

Per contrast, the Bayesian model without pooling and the unadjusted
Welch tests stay near 5%. The adjusted methods fall below it, because
they spend the 5% on the whole family, and so does the pooled model,
which shrinks the differences. Family-wise, the picture reverses: with
five groups (ten contrasts) at least one false positive appeared in
20.0% of the replicates of the Bayesian model without pooling and 27.0%
of the Welch ones, against 5.5% for Tukey’s test and 2.0% for the pooled
model.

This is what the model without pooling promises: each posterior
probability is correct for its own contrast, and nothing more. It is not
what readers of a post-hoc table expect. Section 2.2 evaluates the
remedy now built into `bayes_compare()`: partial pooling of the group
means.

## 2.2. Partial pooling

With partial pooling (`pooling = "partial"`, the default with 3 or more
groups), the group means are drawn from a common normal distribution
whose sd, tau, is estimated from the data (Gelman, Hill and Yajima
2012). When the groups differ little, tau is small and the means shrink
toward each other, so noisy differences lose their certainty; the
decision rule (pd \> 0.975) stays the same.

![](validation_files/figure-commonmark/fwer-by-k-1.png)

| Scenario | Method | FPR per contrast | Family-wise | Power | Coverage of true differences | Bias toward zero |
|:---|:---|:---|:---|:---|:---|:---|
| 3 groups, n = 5, normal | Bayesian | 2.8% | 7.0% |  |  |  |
| 3 groups, n = 5, normal | Bayesian pooled | 1.0% | 3.0% |  |  |  |
| 3 groups, n = 5, normal | Games-Howell | 2.2% | 5.5% |  |  |  |
| 3 groups, n = 5, normal | Tukey | 2.7% | 5.5% |  |  |  |
| 3 groups, n = 10, normal | Bayesian | 4.5% | 10.5% |  |  |  |
| 3 groups, n = 10, normal | Bayesian pooled | 1.0% | 1.5% |  |  |  |
| 3 groups, n = 10, normal | Games-Howell | 2.8% | 6.0% |  |  |  |
| 3 groups, n = 10, normal | Tukey | 2.3% | 5.0% |  |  |  |
| 5 groups, n = 10, normal | Bayesian | 3.4% | 20.0% |  |  |  |
| 5 groups, n = 10, normal | Bayesian pooled | 0.4% | 2.0% |  |  |  |
| 5 groups, n = 10, normal | Games-Howell | 0.8% | 6.0% |  |  |  |
| 5 groups, n = 10, normal | Tukey | 0.8% | 5.5% |  |  |  |
| 3 groups, n = 10, shift 1, normal | Bayesian | 3.5% | 3.5% | 54.8% | 95.2% | -0.01 |
| 3 groups, n = 10, shift 1, normal | Bayesian pooled | 1.5% | 1.5% | 25.5% | 89.0% | -0.29 |
| 3 groups, n = 10, shift 1, normal | Games-Howell | 0.5% | 0.5% | 40.2% | 98.0% | 0.00 |
| 3 groups, n = 10, shift 1, normal | Tukey | 1.0% | 1.0% | 43.0% | 97.8% | 0.00 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Bayesian | 6.0% | 6.0% | 38.0% | 95.0% | 0.06 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Bayesian pooled | 2.0% | 2.0% | 24.0% | 96.2% | -0.21 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Games-Howell | 2.5% | 2.5% | 31.5% | 97.2% | 0.07 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Tukey | 8.5% | 8.5% | 11.2% | 97.2% | 0.07 |
| 10 groups, n = 10, normal | Bayesian | 3.6% | 54.0% |  |  |  |
| 10 groups, n = 10, normal | Bayesian pooled | 0.2% | 3.0% |  |  |  |
| 10 groups, n = 10, normal | Games-Howell | 0.2% | 7.0% |  |  |  |
| 10 groups, n = 10, normal | Tukey | 0.1% | 4.0% |  |  |  |
| 5 groups, n = 10, shift 1, normal | Bayesian | 3.9% | 17.5% | 52.5% | 95.9% | -0.01 |
| 5 groups, n = 10, shift 1, normal | Bayesian pooled | 1.1% | 5.0% | 17.6% | 87.6% | -0.40 |
| 5 groups, n = 10, shift 1, normal | Games-Howell | 0.8% | 5.0% | 22.8% | 99.2% | -0.00 |
| 5 groups, n = 10, shift 1, normal | Tukey | 0.8% | 4.0% | 27.4% | 99.5% | -0.00 |
| 5 groups, n = 10, shift 1.5 spread, normal | Bayesian |  |  | 33.6% | 96.8% | -0.02 |
| 5 groups, n = 10, shift 1.5 spread, normal | Bayesian pooled |  |  | 16.8% | 93.8% | -0.23 |
| 5 groups, n = 10, shift 1.5 spread, normal | Games-Howell |  |  | 16.0% | 99.4% | -0.01 |
| 5 groups, n = 10, shift 1.5 spread, normal | Tukey |  |  | 18.2% | 99.4% | -0.01 |
| 10 groups, n = 10, shift 2 spread, normal | Bayesian |  |  | 39.0% | 96.0% | -0.00 |
| 10 groups, n = 10, shift 2 spread, normal | Bayesian pooled |  |  | 30.6% | 95.2% | -0.16 |
| 10 groups, n = 10, shift 2 spread, normal | Games-Howell |  |  | 14.9% | 99.8% | 0.01 |
| 10 groups, n = 10, shift 2 spread, normal | Tukey |  |  | 18.3% | 99.7% | 0.01 |

Scenarios with 3 or more groups. Bias toward zero: mean error of the
truly non-null differences in the direction of the true difference;
negative values understate them.

Pooling did what the classical adjustments do, without their machinery.
With no true differences, at least one false positive appeared in 1.5%,
2.0% and 3.0% of the replicates with 3, 5 and 10 groups, against 10.5%,
20.0% and 54.0% without pooling and 5.0%, 5.5% and 4.0% with Tukey’s
test. Unlike a correction, nothing in the method depends on the number
of contrasts: the model learns from all groups together that they differ
little, and tau stays small. Pooling is, if anything, conservative: per
contrast it declared a difference in at most 2.0% of the null contrasts,
and the intervals of truly null contrasts covered zero in at least 98.0%
of them.

The price is power where one group stands out from the rest. With five
groups and the last shifted by 1 sd, the pooled model found 17.6% of the
true differences, against 27.4% for Tukey’s test and 52.5% without
pooling; with three groups, 25.5% against 43.0%. Four groups that agree
pull tau down, and the fifth is shrunk toward them: its differences were
understated by 0.40 sd on average, about 40% of the true 1, and the 95%
intervals contained them in only 87.6% of the contrasts. This is the
known weakness of a normal distribution for the group means: it expects
no outlying group, so it pulls one in.

Where many groups differ, pooling has the advantage. With ten groups
whose means are spread evenly over 2 sd, tau is large, the shrinkage
small, and the pooled model found 30.6% of the true differences against
18.3% for Tukey’s test and 14.9% for Games-Howell’s, whose corrections
grow with the 45 contrasts. With five groups spread over 1.5 sd the
three were close (16.8%, 18.2% and 16.0%).

The pooled model is harder to sample: its group effects form a funnel
when tau is near zero. With `adapt_delta = 0.999`, its default, at most
1.0% of the fits in a scenario had divergent transitions and at least
97.5% passed every convergence check. A pooled fit took about 4 seconds,
against 0.7 seconds without pooling.

# 3. Power

In scenarios with a true difference, power is the share of the truly
different contrasts that a method declares different, in the right
direction.

![](validation_files/figure-commonmark/power-1.png)

With normal data the Bayesian model has slightly less power than the
Welch t-test: 52.5% against 58.0% for a shift of one sd with 10 samples
per group. This is the cost of the Student-t likelihood, which expects
outliers that normal data do not have. With skewed data the robust model
gains power: 76.0% against 66.0%. With outliers the two are close.
Dunn’s rank test had the most power with skew and outliers, but it does
not estimate a difference in means.

With three groups, the Bayesian model without pooling detected 54.8% of
the true differences against 43.0% for Tukey’s test. This is the other
side of the missing multiplicity adjustment: more true differences
found, and more false ones. The pooled model, the default with three
groups, found 25.5%: fewer than Tukey’s test when one group stands out,
as section 2.2 explains.

# 4. Intervals and estimates

A 95% interval should contain the true difference in 95% of the
contrasts. Dunn’s test gives no interval.

![](validation_files/figure-commonmark/coverage-1.png)

| Scenario | Method | Bias | RMSE | Mean interval width |
|:---|:---|---:|---:|---:|
| 2 groups, n = 10, normal | Bayesian | -0.025 | 0.458 | 1.927 |
| 2 groups, n = 10, normal | Welch | -0.023 | 0.464 | 1.873 |
| 2 groups, n = 30, normal | Bayesian | 0.011 | 0.265 | 1.041 |
| 2 groups, n = 30, normal | Welch | 0.013 | 0.267 | 1.029 |
| 2 groups, n = 10, sd 3:1, normal | Bayesian | -0.028 | 0.928 | 4.254 |
| 2 groups, n = 10, sd 3:1, normal | Welch | -0.021 | 0.936 | 4.380 |
| 2 groups, n = 10, t3 | Bayesian | 0.028 | 0.323 | 1.672 |
| 2 groups, n = 10, t3 | Welch | 0.030 | 0.441 | 1.837 |
| 2 groups, n = 10, skewed | Bayesian | -0.068 | 0.355 | 1.552 |
| 2 groups, n = 10, skewed | Welch | -0.077 | 0.459 | 1.840 |
| 2 groups, n = 5 & 30, sd 3:1, normal | Bayesian | -0.102 | 1.227 | 4.992 |
| 2 groups, n = 5 & 30, sd 3:1, normal | Welch | -0.125 | 1.319 | 6.661 |
| 3 groups, n = 5, normal | Bayesian | -0.019 | 0.593 | 2.905 |
| 3 groups, n = 5, normal | Bayesian pooled | -0.003 | 0.285 | 1.917 |
| 3 groups, n = 5, normal | Welch | -0.019 | 0.613 | 2.914 |
| 3 groups, n = 10, normal | Bayesian | 0.013 | 0.450 | 1.890 |
| 3 groups, n = 10, normal | Bayesian pooled | 0.008 | 0.234 | 1.393 |
| 3 groups, n = 10, normal | Welch | 0.013 | 0.451 | 1.847 |
| 5 groups, n = 10, normal | Bayesian | -0.005 | 0.432 | 1.894 |
| 5 groups, n = 10, normal | Bayesian pooled | -0.002 | 0.177 | 1.202 |
| 5 groups, n = 10, normal | Welch | -0.006 | 0.436 | 1.842 |
| 2 groups, n = 10, shift 1, normal | Bayesian | 0.002 | 0.446 | 1.941 |
| 2 groups, n = 10, shift 1, normal | Welch | -0.009 | 0.445 | 1.865 |
| 2 groups, n = 30, shift 0.5, normal | Bayesian | -0.007 | 0.239 | 1.040 |
| 2 groups, n = 30, shift 0.5, normal | Welch | -0.007 | 0.240 | 1.026 |
| 2 groups, n = 10, shift 1, outliers | Bayesian | -0.012 | 0.347 | 1.650 |
| 2 groups, n = 10, shift 1, outliers | Welch | -0.028 | 0.448 | 1.739 |
| 2 groups, n = 10, shift 1, skewed | Bayesian | 0.005 | 0.385 | 1.573 |
| 2 groups, n = 10, shift 1, skewed | Welch | -0.012 | 0.473 | 1.777 |
| 3 groups, n = 10, shift 1, normal | Bayesian | 0.013 | 0.449 | 1.918 |
| 3 groups, n = 10, shift 1, normal | Bayesian pooled | 0.195 | 0.468 | 1.721 |
| 3 groups, n = 10, shift 1, normal | Welch | 0.004 | 0.450 | 1.855 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Bayesian | -0.019 | 0.927 | 3.489 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Bayesian pooled | 0.185 | 0.647 | 2.827 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Welch | -0.030 | 0.942 | 3.548 |
| 10 groups, n = 10, normal | Bayesian | -0.005 | 0.432 | 1.921 |
| 10 groups, n = 10, normal | Bayesian pooled | 0.000 | 0.121 | 1.008 |
| 10 groups, n = 10, normal | Welch | -0.005 | 0.439 | 1.871 |
| 5 groups, n = 10, shift 1, normal | Bayesian | 0.002 | 0.439 | 1.920 |
| 5 groups, n = 10, shift 1, normal | Bayesian pooled | 0.156 | 0.422 | 1.572 |
| 5 groups, n = 10, shift 1, normal | Welch | -0.002 | 0.443 | 1.856 |
| 5 groups, n = 10, shift 1.5 spread, normal | Bayesian | 0.015 | 0.426 | 1.948 |
| 5 groups, n = 10, shift 1.5 spread, normal | Bayesian pooled | 0.227 | 0.442 | 1.724 |
| 5 groups, n = 10, shift 1.5 spread, normal | Welch | 0.006 | 0.430 | 1.874 |
| 10 groups, n = 10, shift 2 spread, normal | Bayesian | 0.000 | 0.451 | 1.956 |
| 10 groups, n = 10, shift 2 spread, normal | Bayesian pooled | 0.162 | 0.431 | 1.762 |
| 10 groups, n = 10, shift 2 spread, normal | Welch | -0.011 | 0.454 | 1.877 |

The Bayesian 95% credible intervals contained the true difference about
95% of the time in most scenarios. They were too narrow in one: with a
group of 5 samples and three times the sd beside a group of 30, they
covered the truth in 91.0% of the replicates, with a mean width of 4.99
against 6.66 for Welch’s intervals. With so few samples the posterior of
the small group’s sd leans on the prior and on the degrees of freedom
shared with the large group. A wider prior on the sds, or degrees of
freedom per group, are the changes to try.

Without pooling, the estimates showed no systematic bias: the largest,
with a small variable group and with skew, are shared by the classical
estimates, so they lie in the simulated data rather than in the model.
With heavy tails their error was clearly smaller than the classical ones
(RMSE 0.32 against 0.44), and so with skew (0.35 against 0.46) and
outliers. One caveat: with skewed data the Student-t location lies
between the mean and the mode. When the groups share their shape, as
here, differences in location equal differences in means; when they do
not, they need not.

With partial pooling, the intervals of truly null contrasts were
conservative: they covered zero in at least 98.0% of them. For true
differences they were too narrow where one group stood out (87.6% with
five groups), because the estimates are shrunk toward zero: the pooled
bias in the table is the shrinkage. Shrinkage trades bias for variance,
so the RMSE of the pooled estimates stayed close to that of the unpooled
ones (0.42 against 0.44 with five groups and one shifted).

# 5. Negligible differences

Only the Bayesian model can support “no meaningful difference”: the
share of truly null contrasts where the posterior probability of a
negligible difference (\|d\| ≤ 0.1) exceeds 0.95.

| Scenario | P(ROPE) \> 0.95 | Converged | Seconds per fit |
|:---|---:|---:|---:|
| 2 groups, n = 10, normal | 0 | 1.000 | 0.430 |
| 2 groups, n = 30, normal | 0 | 1.000 | 0.577 |
| 2 groups, n = 10, sd 3:1, normal | 0 | 1.000 | 0.438 |
| 2 groups, n = 10, t3 | 0 | 0.995 | 0.438 |
| 2 groups, n = 10, skewed | 0 | 0.990 | 0.443 |
| 2 groups, n = 5 & 30, sd 3:1, normal | 0 | 1.000 | 0.500 |
| 3 groups, n = 5, normal | 0 | 1.000 | 0.455 |
| 3 groups, n = 10, normal | 0 | 1.000 | 0.509 |
| 5 groups, n = 10, normal | 0 | 1.000 | 0.688 |
| 3 groups, n = 10, shift 1, normal | 0 | 1.000 | 0.511 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | 0 | 0.995 | 0.516 |
| 10 groups, n = 10, normal | 0 | 1.000 | 1.187 |
| 5 groups, n = 10, shift 1, normal | 0 | 1.000 | 0.699 |

No truly null contrast reached P(ROPE) \> 0.95, in any scenario. With 30
samples per group the 95% credible interval of Cohen’s d is about one
unit wide, five times the width of the ROPE \[−0.1, 0.1\]. Showing that
a difference is below 0.1 sd would take about 800 samples per group,
when the true difference is zero. With the default ROPE, P(ROPE) is
useful as a continuous measure (how much of the posterior lies among
negligible differences), but not as a test of equivalence at the sample
sizes of typical microbiome studies.

Without pooling, fits that failed a convergence check were rare: at most
1.0% of the replicates in a scenario, mostly with heavy-tailed or skewed
data (for the pooled model, see section 2.2). A fit took about 0.5
seconds with the four chains run one after another, against a few
milliseconds for the classical tests.

# 6. Conclusions

For two groups, `bayes_compare()` is a sound replacement for the Welch
t-test: equally well calibrated with normal data, more precise with the
heavy tails, outliers and skew common in microbiome data, at a small
cost in power with normal data. For more groups, partial pooling gives
it the protection against false positives that readers expect from
post-hoc tests. Before it is proposed more widely, four things need
work:

1.  **One group that stands out.** Partial pooling, now the default with
    3 or more groups, keeps the family-wise error rate below Tukey’s
    without a threshold that depends on the number of contrasts (section
    2.2). Its weakness is a single outlying group, which it shrinks too
    far: lower power than Tukey’s test and intervals that miss the true
    difference too often. A heavier-tailed distribution for the group
    means (Student-t instead of normal), which lets one group stand
    apart while the others are pooled, is the change to evaluate next.
2.  **Small, variable groups.** Find why the intervals are too narrow
    with 5 samples and a large sd (prior on the sds, shared degrees of
    freedom), and rerun that scenario.
3.  **The default ROPE.** \|d\| ≤ 0.1 is out of reach at typical sample
    sizes; revisit the default (for example \|d\| ≤ 0.2) or present
    P(ROPE) only as a continuous quantity (see the open questions in
    `analysis/reporting.qmd`).
4.  **More scenarios.** Observed richness (counts), a small group that
    stands out from the others, and more replicates for the borderline
    cases.

# Appendix: all results

| scenario | method | reps | fpr | fwer | power | coverage | coverage_alt | width | bias | bias_alt | rmse | equivalence | converged | divergent | seconds |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| null_k2_n10_normal | Bayesian | 200 | 0.050 | 0.050 | NA | 0.950 | NA | 1.927 | -0.025 | NA | 0.458 | 0 | 1.000 | 0.000 | 0.430 |
| null_k2_n10_normal | Dunn | 200 | 0.070 | 0.070 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n10_normal | Games-Howell | 200 | 0.060 | 0.060 | NA | 0.940 | NA | 1.873 | -0.023 | NA | 0.464 | NA | NA | NA | 0.002 |
| null_k2_n10_normal | Tukey | 200 | 0.060 | 0.060 | NA | 0.940 | NA | 1.859 | -0.023 | NA | 0.464 | NA | NA | NA | 0.002 |
| null_k2_n10_normal | Welch | 200 | 0.060 | 0.060 | NA | 0.940 | NA | 1.873 | -0.023 | NA | 0.464 | NA | NA | NA | 0.002 |
| null_k2_n30_normal | Bayesian | 200 | 0.050 | 0.050 | NA | 0.950 | NA | 1.041 | 0.011 | NA | 0.265 | 0 | 1.000 | 0.000 | 0.577 |
| null_k2_n30_normal | Dunn | 200 | 0.050 | 0.050 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n30_normal | Games-Howell | 200 | 0.045 | 0.045 | NA | 0.955 | NA | 1.029 | 0.013 | NA | 0.267 | NA | NA | NA | 0.002 |
| null_k2_n30_normal | Tukey | 200 | 0.045 | 0.045 | NA | 0.955 | NA | 1.028 | 0.013 | NA | 0.267 | NA | NA | NA | 0.002 |
| null_k2_n30_normal | Welch | 200 | 0.045 | 0.045 | NA | 0.955 | NA | 1.029 | 0.013 | NA | 0.267 | NA | NA | NA | 0.002 |
| null_k2_n10_sd3_normal | Bayesian | 200 | 0.045 | 0.045 | NA | 0.955 | NA | 4.254 | -0.028 | NA | 0.928 | 0 | 1.000 | 0.000 | 0.438 |
| null_k2_n10_sd3_normal | Dunn | 200 | 0.055 | 0.055 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n10_sd3_normal | Games-Howell | 200 | 0.055 | 0.055 | NA | 0.945 | NA | 4.380 | -0.021 | NA | 0.936 | NA | NA | NA | 0.002 |
| null_k2_n10_sd3_normal | Tukey | 200 | 0.060 | 0.060 | NA | 0.940 | NA | 4.179 | -0.021 | NA | 0.936 | NA | NA | NA | 0.002 |
| null_k2_n10_sd3_normal | Welch | 200 | 0.055 | 0.055 | NA | 0.945 | NA | 4.380 | -0.021 | NA | 0.936 | NA | NA | NA | 0.002 |
| null_k2_n10_t3 | Bayesian | 200 | 0.015 | 0.015 | NA | 0.985 | NA | 1.672 | 0.028 | NA | 0.323 | 0 | 0.995 | 0.000 | 0.438 |
| null_k2_n10_t3 | Dunn | 200 | 0.040 | 0.040 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n10_t3 | Games-Howell | 200 | 0.020 | 0.020 | NA | 0.980 | NA | 1.837 | 0.030 | NA | 0.441 | NA | NA | NA | 0.002 |
| null_k2_n10_t3 | Tukey | 200 | 0.020 | 0.020 | NA | 0.980 | NA | 1.798 | 0.030 | NA | 0.441 | NA | NA | NA | 0.002 |
| null_k2_n10_t3 | Welch | 200 | 0.020 | 0.020 | NA | 0.980 | NA | 1.837 | 0.030 | NA | 0.441 | NA | NA | NA | 0.002 |
| null_k2_n10_skewed | Bayesian | 200 | 0.035 | 0.035 | NA | 0.965 | NA | 1.552 | -0.068 | NA | 0.355 | 0 | 0.990 | 0.000 | 0.443 |
| null_k2_n10_skewed | Dunn | 200 | 0.060 | 0.060 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n10_skewed | Games-Howell | 200 | 0.035 | 0.035 | NA | 0.965 | NA | 1.840 | -0.077 | NA | 0.459 | NA | NA | NA | 0.002 |
| null_k2_n10_skewed | Tukey | 200 | 0.045 | 0.045 | NA | 0.955 | NA | 1.797 | -0.077 | NA | 0.459 | NA | NA | NA | 0.002 |
| null_k2_n10_skewed | Welch | 200 | 0.035 | 0.035 | NA | 0.965 | NA | 1.840 | -0.077 | NA | 0.459 | NA | NA | NA | 0.002 |
| null_k2_n5v30_sd3_normal | Bayesian | 200 | 0.090 | 0.090 | NA | 0.910 | NA | 4.992 | -0.102 | NA | 1.227 | 0 | 1.000 | 0.000 | 0.500 |
| null_k2_n5v30_sd3_normal | Dunn | 200 | 0.195 | 0.195 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n5v30_sd3_normal | Games-Howell | 200 | 0.070 | 0.070 | NA | 0.930 | NA | 6.661 | -0.125 | NA | 1.319 | NA | NA | NA | 0.002 |
| null_k2_n5v30_sd3_normal | Tukey | 200 | 0.345 | 0.345 | NA | 0.655 | NA | 2.662 | -0.125 | NA | 1.319 | NA | NA | NA | 0.002 |
| null_k2_n5v30_sd3_normal | Welch | 200 | 0.070 | 0.070 | NA | 0.930 | NA | 6.661 | -0.125 | NA | 1.319 | NA | NA | NA | 0.002 |
| null_k3_n5_normal | Bayesian | 200 | 0.028 | 0.070 | NA | 0.972 | NA | 2.905 | -0.019 | NA | 0.593 | 0 | 1.000 | 0.000 | 0.455 |
| null_k3_n5_normal | Bayesian pooled | 200 | 0.010 | 0.030 | NA | 0.990 | NA | 1.917 | -0.003 | NA | 0.285 | 0 | 0.995 | 0.000 | 2.155 |
| null_k3_n5_normal | Dunn | 200 | 0.025 | 0.055 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.004 |
| null_k3_n5_normal | Games-Howell | 200 | 0.022 | 0.055 | NA | 0.978 | NA | 3.636 | -0.019 | NA | 0.613 | NA | NA | NA | 0.004 |
| null_k3_n5_normal | Tukey | 200 | 0.027 | 0.055 | NA | 0.973 | NA | 3.287 | -0.019 | NA | 0.613 | NA | NA | NA | 0.004 |
| null_k3_n5_normal | Welch | 200 | 0.040 | 0.090 | NA | 0.960 | NA | 2.914 | -0.019 | NA | 0.613 | NA | NA | NA | 0.004 |
| null_k3_n10_normal | Bayesian | 200 | 0.045 | 0.105 | NA | 0.955 | NA | 1.890 | 0.013 | NA | 0.450 | 0 | 1.000 | 0.000 | 0.509 |
| null_k3_n10_normal | Bayesian pooled | 200 | 0.010 | 0.015 | NA | 0.990 | NA | 1.393 | 0.008 | NA | 0.234 | 0 | 0.980 | 0.010 | 2.976 |
| null_k3_n10_normal | Dunn | 200 | 0.028 | 0.055 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.003 |
| null_k3_n10_normal | Games-Howell | 200 | 0.028 | 0.060 | NA | 0.972 | NA | 2.248 | 0.013 | NA | 0.451 | NA | NA | NA | 0.003 |
| null_k3_n10_normal | Tukey | 200 | 0.023 | 0.050 | NA | 0.977 | NA | 2.174 | 0.013 | NA | 0.451 | NA | NA | NA | 0.003 |
| null_k3_n10_normal | Welch | 200 | 0.047 | 0.110 | NA | 0.953 | NA | 1.847 | 0.013 | NA | 0.451 | NA | NA | NA | 0.003 |
| null_k5_n10_normal | Bayesian | 200 | 0.034 | 0.200 | NA | 0.966 | NA | 1.894 | -0.005 | NA | 0.432 | 0 | 1.000 | 0.000 | 0.688 |
| null_k5_n10_normal | Bayesian pooled | 200 | 0.004 | 0.020 | NA | 0.997 | NA | 1.202 | -0.002 | NA | 0.177 | 0 | 0.985 | 0.000 | 3.627 |
| null_k5_n10_normal | Dunn | 200 | 0.007 | 0.050 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.006 |
| null_k5_n10_normal | Games-Howell | 200 | 0.009 | 0.060 | NA | 0.992 | NA | 2.661 | -0.006 | NA | 0.436 | NA | NA | NA | 0.006 |
| null_k5_n10_normal | Tukey | 200 | 0.007 | 0.055 | NA | 0.993 | NA | 2.495 | -0.006 | NA | 0.436 | NA | NA | NA | 0.006 |
| null_k5_n10_normal | Welch | 200 | 0.046 | 0.270 | NA | 0.954 | NA | 1.842 | -0.006 | NA | 0.436 | NA | NA | NA | 0.006 |
| alt_k2_n10_shift1_normal | Bayesian | 200 | NA | NA | 0.525 | 0.950 | 0.950 | 1.941 | 0.002 | -0.002 | 0.446 | NA | 1.000 | 0.000 | 0.428 |
| alt_k2_n10_shift1_normal | Dunn | 200 | NA | NA | 0.565 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_normal | Games-Howell | 200 | NA | NA | 0.580 | 0.930 | 0.930 | 1.865 | -0.009 | 0.009 | 0.445 | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_normal | Tukey | 200 | NA | NA | 0.585 | 0.930 | 0.930 | 1.852 | -0.009 | 0.009 | 0.445 | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_normal | Welch | 200 | NA | NA | 0.580 | 0.930 | 0.930 | 1.865 | -0.009 | 0.009 | 0.445 | NA | NA | NA | 0.002 |
| alt_k2_n30_shift0.5_normal | Bayesian | 200 | NA | NA | 0.490 | 0.970 | 0.970 | 1.040 | -0.007 | 0.007 | 0.239 | NA | 1.000 | 0.000 | 0.577 |
| alt_k2_n30_shift0.5_normal | Dunn | 200 | NA | NA | 0.500 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| alt_k2_n30_shift0.5_normal | Games-Howell | 200 | NA | NA | 0.515 | 0.970 | 0.970 | 1.026 | -0.007 | 0.007 | 0.240 | NA | NA | NA | 0.002 |
| alt_k2_n30_shift0.5_normal | Tukey | 200 | NA | NA | 0.515 | 0.970 | 0.970 | 1.025 | -0.007 | 0.007 | 0.240 | NA | NA | NA | 0.002 |
| alt_k2_n30_shift0.5_normal | Welch | 200 | NA | NA | 0.515 | 0.970 | 0.970 | 1.026 | -0.007 | 0.007 | 0.240 | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_outliers | Bayesian | 200 | NA | NA | 0.690 | 0.980 | 0.980 | 1.650 | -0.012 | 0.012 | 0.347 | NA | 1.000 | 0.000 | 0.428 |
| alt_k2_n10_shift1_outliers | Dunn | 200 | NA | NA | 0.805 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_outliers | Games-Howell | 200 | NA | NA | 0.705 | 0.945 | 0.945 | 1.739 | -0.028 | 0.028 | 0.448 | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_outliers | Tukey | 200 | NA | NA | 0.720 | 0.945 | 0.945 | 1.705 | -0.028 | 0.028 | 0.448 | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_outliers | Welch | 200 | NA | NA | 0.705 | 0.945 | 0.945 | 1.739 | -0.028 | 0.028 | 0.448 | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_skewed | Bayesian | 200 | NA | NA | 0.760 | 0.970 | 0.970 | 1.573 | 0.005 | -0.005 | 0.385 | NA | 0.990 | 0.000 | 0.445 |
| alt_k2_n10_shift1_skewed | Dunn | 200 | NA | NA | 0.850 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_skewed | Games-Howell | 200 | NA | NA | 0.660 | 0.980 | 0.980 | 1.777 | -0.012 | 0.012 | 0.473 | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_skewed | Tukey | 200 | NA | NA | 0.675 | 0.960 | 0.960 | 1.735 | -0.012 | 0.012 | 0.473 | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_skewed | Welch | 200 | NA | NA | 0.660 | 0.980 | 0.980 | 1.777 | -0.012 | 0.012 | 0.473 | NA | NA | NA | 0.002 |
| alt_k3_n10_shift1_normal | Bayesian | 200 | 0.035 | 0.035 | 0.547 | 0.957 | 0.953 | 1.918 | 0.013 | -0.012 | 0.449 | 0 | 1.000 | 0.000 | 0.511 |
| alt_k3_n10_shift1_normal | Bayesian pooled | 200 | 0.015 | 0.015 | 0.255 | 0.922 | 0.890 | 1.721 | 0.195 | -0.292 | 0.468 | 0 | 0.990 | 0.005 | 3.560 |
| alt_k3_n10_shift1_normal | Dunn | 200 | 0.010 | 0.010 | 0.405 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.003 |
| alt_k3_n10_shift1_normal | Games-Howell | 200 | 0.005 | 0.005 | 0.402 | 0.985 | 0.980 | 2.258 | 0.004 | 0.003 | 0.450 | NA | NA | NA | 0.003 |
| alt_k3_n10_shift1_normal | Tukey | 200 | 0.010 | 0.010 | 0.430 | 0.982 | 0.978 | 2.184 | 0.004 | 0.003 | 0.450 | NA | NA | NA | 0.003 |
| alt_k3_n10_shift1_normal | Welch | 200 | 0.045 | 0.045 | 0.580 | 0.943 | 0.938 | 1.855 | 0.004 | 0.003 | 0.450 | NA | NA | NA | 0.003 |
| alt_k3_n10_sd3_shift1_normal | Bayesian | 200 | 0.060 | 0.060 | 0.380 | 0.945 | 0.950 | 3.489 | -0.019 | 0.057 | 0.927 | 0 | 0.995 | 0.000 | 0.516 |
| alt_k3_n10_sd3_shift1_normal | Bayesian pooled | 200 | 0.020 | 0.020 | 0.240 | 0.968 | 0.963 | 2.827 | 0.185 | -0.210 | 0.647 | 0 | 0.975 | 0.005 | 4.564 |
| alt_k3_n10_sd3_shift1_normal | Dunn | 200 | 0.065 | 0.065 | 0.225 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.003 |
| alt_k3_n10_sd3_shift1_normal | Games-Howell | 200 | 0.025 | 0.025 | 0.315 | 0.973 | 0.973 | 4.349 | -0.030 | 0.069 | 0.942 | NA | NA | NA | 0.003 |
| alt_k3_n10_sd3_shift1_normal | Tukey | 200 | 0.085 | 0.085 | 0.112 | 0.953 | 0.973 | 4.243 | -0.030 | 0.069 | 0.942 | NA | NA | NA | 0.003 |
| alt_k3_n10_sd3_shift1_normal | Welch | 200 | 0.060 | 0.060 | 0.422 | 0.938 | 0.938 | 3.548 | -0.030 | 0.069 | 0.942 | NA | NA | NA | 0.003 |
| null_k10_n10_normal | Bayesian | 200 | 0.036 | 0.540 | NA | 0.964 | NA | 1.921 | -0.005 | NA | 0.432 | 0 | 1.000 | 0.000 | 1.187 |
| null_k10_n10_normal | Bayesian pooled | 200 | 0.002 | 0.030 | NA | 0.998 | NA | 1.008 | 0.000 | NA | 0.121 | 0 | 1.000 | 0.000 | 6.313 |
| null_k10_n10_normal | Dunn | 200 | 0.001 | 0.025 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.022 |
| null_k10_n10_normal | Games-Howell | 200 | 0.002 | 0.070 | NA | 0.998 | NA | 3.209 | -0.005 | NA | 0.439 | NA | NA | NA | 0.022 |
| null_k10_n10_normal | Tukey | 200 | 0.001 | 0.040 | NA | 0.999 | NA | 2.899 | -0.005 | NA | 0.439 | NA | NA | NA | 0.022 |
| null_k10_n10_normal | Welch | 200 | 0.044 | 0.595 | NA | 0.956 | NA | 1.871 | -0.005 | NA | 0.439 | NA | NA | NA | 0.022 |
| alt_k5_n10_shift1_normal | Bayesian | 200 | 0.039 | 0.175 | 0.525 | 0.960 | 0.959 | 1.920 | 0.002 | -0.014 | 0.439 | 0 | 1.000 | 0.000 | 0.699 |
| alt_k5_n10_shift1_normal | Bayesian pooled | 200 | 0.011 | 0.050 | 0.176 | 0.944 | 0.876 | 1.572 | 0.156 | -0.396 | 0.422 | 0 | 0.990 | 0.000 | 4.483 |
| alt_k5_n10_shift1_normal | Dunn | 200 | 0.012 | 0.055 | 0.259 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.006 |
| alt_k5_n10_shift1_normal | Games-Howell | 200 | 0.008 | 0.050 | 0.228 | 0.992 | 0.993 | 2.681 | -0.002 | -0.005 | 0.443 | NA | NA | NA | 0.006 |
| alt_k5_n10_shift1_normal | Tukey | 200 | 0.008 | 0.040 | 0.274 | 0.993 | 0.995 | 2.514 | -0.002 | -0.005 | 0.443 | NA | NA | NA | 0.006 |
| alt_k5_n10_shift1_normal | Welch | 200 | 0.046 | 0.215 | 0.576 | 0.953 | 0.951 | 1.856 | -0.002 | -0.005 | 0.443 | NA | NA | NA | 0.006 |
| alt_k5_n10_shift1.5_spread_normal | Bayesian | 200 | NA | NA | 0.336 | 0.968 | 0.968 | 1.948 | 0.015 | -0.015 | 0.426 | NA | 1.000 | 0.000 | 0.697 |
| alt_k5_n10_shift1.5_spread_normal | Bayesian pooled | 200 | NA | NA | 0.168 | 0.939 | 0.939 | 1.724 | 0.227 | -0.227 | 0.442 | NA | 0.985 | 0.000 | 4.731 |
| alt_k5_n10_shift1.5_spread_normal | Dunn | 200 | NA | NA | 0.186 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.006 |
| alt_k5_n10_shift1.5_spread_normal | Games-Howell | 200 | NA | NA | 0.160 | 0.994 | 0.994 | 2.707 | 0.006 | -0.006 | 0.430 | NA | NA | NA | 0.006 |
| alt_k5_n10_shift1.5_spread_normal | Tukey | 200 | NA | NA | 0.182 | 0.995 | 0.995 | 2.537 | 0.006 | -0.006 | 0.430 | NA | NA | NA | 0.006 |
| alt_k5_n10_shift1.5_spread_normal | Welch | 200 | NA | NA | 0.364 | 0.956 | 0.956 | 1.874 | 0.006 | -0.006 | 0.430 | NA | NA | NA | 0.006 |
| alt_k10_n10_shift2_spread_normal | Bayesian | 200 | NA | NA | 0.390 | 0.960 | 0.960 | 1.956 | 0.000 | 0.000 | 0.451 | NA | 1.000 | 0.000 | 1.185 |
| alt_k10_n10_shift2_spread_normal | Bayesian pooled | 200 | NA | NA | 0.306 | 0.952 | 0.952 | 1.762 | 0.162 | -0.162 | 0.431 | NA | 0.990 | 0.000 | 7.755 |
| alt_k10_n10_shift2_spread_normal | Dunn | 200 | NA | NA | 0.225 | NA | NA | NA | NA | NA | NA | NA | NA | NA | 0.022 |
| alt_k10_n10_shift2_spread_normal | Games-Howell | 200 | NA | NA | 0.149 | 0.998 | 0.998 | 3.219 | -0.011 | 0.011 | 0.454 | NA | NA | NA | 0.022 |
| alt_k10_n10_shift2_spread_normal | Tukey | 200 | NA | NA | 0.183 | 0.997 | 0.997 | 2.909 | -0.011 | 0.011 | 0.454 | NA | NA | NA | 0.022 |
| alt_k10_n10_shift2_spread_normal | Welch | 200 | NA | NA | 0.423 | 0.946 | 0.946 | 1.877 | -0.011 | 0.011 | 0.454 | NA | NA | NA | 0.022 |

# Session Info

``` r
sessionInfo()
```

    R version 4.5.3 (2026-03-11)
    Platform: x86_64-pc-linux-gnu
    Running under: NixOS 27.05 (Axolotl)

    Matrix products: default
    BLAS/LAPACK: /nix/store/6byl9qh67fyhmvvikpr829r2vnc7sv4j-blas-3/lib/libblas.so.3;  LAPACK version 3.12.0

    locale:
     [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
     [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
     [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
     [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
     [9] LC_ADDRESS=C               LC_TELEPHONE=C            
    [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       

    time zone: Europe/Helsinki
    tzcode source: system (glibc)

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] altbayes_0.0.0.9000 testthat_3.3.2      ggplot2_4.0.2      

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6          tensorA_0.36.2.1      xfun_0.56            
     [4] QuickJSR_1.9.0        processx_3.8.6        inline_0.3.21        
     [7] lattice_0.22-9        callr_3.7.6           ps_1.9.1             
    [10] vctrs_0.7.1           tools_4.5.3           generics_0.1.4       
    [13] base64url_1.4         stats4_4.5.3          parallel_4.5.3       
    [16] tibble_3.3.1          pkgconfig_2.0.3       brms_2.23.0          
    [19] Matrix_1.7-4          secretbase_1.2.0      data.table_1.18.2.1  
    [22] checkmate_2.3.4       RColorBrewer_1.1-3    S7_0.2.1             
    [25] desc_1.4.3            distributional_0.6.0  RcppParallel_5.1.11-2
    [28] lifecycle_1.0.5       compiler_4.5.3        farver_2.1.2         
    [31] stringr_1.6.0         Brobdingnag_1.2-9     brio_1.1.5           
    [34] codetools_0.2-20      htmltools_0.5.9       bayesplot_1.15.0     
    [37] yaml_2.3.12           pillar_1.11.1         StanHeaders_2.32.10  
    [40] bridgesampling_1.2-1  abind_1.4-8           nlme_3.1-168         
    [43] posterior_1.6.1       rstan_2.32.7          tidyselect_1.2.1     
    [46] digest_0.6.39         mvtnorm_1.3-6         stringi_1.8.7        
    [49] dplyr_1.2.0           labeling_0.4.3        rprojroot_2.1.1      
    [52] fastmap_1.2.0         grid_4.5.3            here_1.0.2           
    [55] cli_3.6.5             magrittr_2.0.4        loo_2.9.0            
    [58] pkgbuild_1.4.8        withr_3.0.2           prettyunits_1.2.0    
    [61] scales_1.4.0          backports_1.5.0       estimability_1.5.1   
    [64] rmarkdown_2.30        matrixStats_1.5.0     emmeans_2.0.2        
    [67] igraph_2.2.2          otel_0.2.0            gridExtra_2.3        
    [70] coda_0.19-4.1         evaluate_1.0.5        knitr_1.51           
    [73] ggdist_3.3.3          rstantools_2.6.0      rlang_1.1.7          
    [76] Rcpp_1.1.1            glue_1.8.0            pkgload_1.5.0        
    [79] jsonlite_2.0.0        R6_2.6.1              targets_1.12.0       
