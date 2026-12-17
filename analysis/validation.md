# Validation of bayes_compare() by simulation
Rasmus Hindström
2026-12-17

- [0. Summary](#0-summary)
- [1. Design](#1-design)
- [2. False positives](#2-false-positives)
  - [2.1. Many groups](#21-many-groups)
- [3. Power](#3-power)
- [4. Intervals and estimates](#4-intervals-and-estimates)
- [5. Negligible differences](#5-negligible-differences)
- [6. Conclusions](#6-conclusions)
- [Appendix: all results](#appendix-all-results)
- [Session Info](#session-info)

# 0. Summary

`bayes_compare()` was checked on simulated data, in 15 scenarios of 200
replicates each, against four classical methods. In short:

- **Two groups, normal data: as well calibrated as the Welch t-test.**
  False positives at the nominal 5% and 95% intervals that cover the
  truth 95% of the time.
- **Heavy tails, outliers and skew: more precise estimates.** The
  Student-t model gives extreme values less weight, so its estimates are
  closer to the truth than those of the classical methods, and its error
  rates stay at or below 5%.
- **Normal data: slightly less power than Welch’s t-test.** The price of
  robustness.
- **No adjustment for multiple comparisons.** With five groups, one
  replicate in five had at least one false positive, against about one
  in twenty for Tukey, Games-Howell and Dunn.
- **Too narrow intervals for a very small, very variable group.** Five
  samples with three times the sd of a group of 30 gave more false
  positives than Welch’s test.
- **“No meaningful difference” was never shown.** With up to 30 samples
  per group, no truly null contrast reached P(ROPE) \> 0.95 for the
  default ROPE of \|d\| ≤ 0.1.

The numbers, and what they mean for the next version, follow.

# 1. Design

The pipeline in `_targets.R` simulates data with known group means and
compares the groups with `bayes_compare()` and with four classical
methods:

| Method | What it is | Adjusted for multiple comparisons |
|----|----|----|
| Bayesian | `bayes_compare()`: robust Student-t model with group-specific sds; a difference is declared when pd \> 0.975 | No |
| Welch | Welch t-test of each pair | No |
| Tukey | ANOVA and Tukey’s honest significant differences (equal variances) | Yes |
| Games-Howell | Games-Howell test (unequal variances) | Yes |
| Dunn | Kruskal-Wallis follow-up: Dunn’s rank test, Benjamini-Hochberg adjustment | Yes |

The classical methods declare a difference when p \< 0.05. For the
Bayesian model, pd \> 0.975 is the same two-sided 5% level, since p ≈
2(1 − pd).

Each scenario sets the number of groups, their sizes and sds, the true
difference and the shape of the data. All groups have mean 0 and sd 1,
except that the first group may differ in size and sd and the last group
may have its mean shifted. Errors are normal, heavy-tailed (t with 3
degrees of freedom), normal with 5% outliers, or right-skewed
(lognormal), always scaled to mean 0 and sd 1, so the true difference in
means is known exactly.

``` r
library(ggplot2)
pkgload::load_all(here::here(), quiet = TRUE)

summary_tab <- targets::tar_read(sim_summary)

label <- function(s) {
    paste0(
        s$k, " groups, n = ", ifelse(s$n1 == s$n, s$n, paste0(s$n1, " & ", s$n)),
        ifelse(s$sd1 != 1, paste0(", sd ", s$sd1, ":1"), ""),
        ifelse(s$shift != 0, paste0(", shift ", s$shift), ""),
        ", ", s$dist
    )
}
summary_tab$label <- label(summary_tab)
# scenarios in the order of simulation_scenarios(), first at the top
summary_tab$label <- factor(summary_tab$label,
                            levels = rev(unique(summary_tab$label)))
methods <- c("Bayesian", "Welch", "Games-Howell", "Tukey", "Dunn")
summary_tab$method <- factor(summary_tab$method, levels = methods)
method_colours <- c(Bayesian = "#0072B2", Welch = "#E69F00",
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

| scenario                     | description                               |
|:-----------------------------|:------------------------------------------|
| null_k2_n10_normal           | 2 groups, n = 10, normal                  |
| null_k2_n30_normal           | 2 groups, n = 30, normal                  |
| null_k2_n10_sd3_normal       | 2 groups, n = 10, sd 3:1, normal          |
| null_k2_n10_t3               | 2 groups, n = 10, t3                      |
| null_k2_n10_skewed           | 2 groups, n = 10, skewed                  |
| null_k2_n5v30_sd3_normal     | 2 groups, n = 5 & 30, sd 3:1, normal      |
| null_k3_n5_normal            | 3 groups, n = 5, normal                   |
| null_k3_n10_normal           | 3 groups, n = 10, normal                  |
| null_k5_n10_normal           | 5 groups, n = 10, normal                  |
| alt_k2_n10_shift1_normal     | 2 groups, n = 10, shift 1, normal         |
| alt_k2_n30_shift0.5_normal   | 2 groups, n = 30, shift 0.5, normal       |
| alt_k2_n10_shift1_outliers   | 2 groups, n = 10, shift 1, outliers       |
| alt_k2_n10_shift1_skewed     | 2 groups, n = 10, shift 1, skewed         |
| alt_k3_n10_shift1_normal     | 3 groups, n = 10, shift 1, normal         |
| alt_k3_n10_sd3_shift1_normal | 3 groups, n = 10, sd 3:1, shift 1, normal |

Scenarios. ‘n = 5 & 30’: the first group has 5 samples, the others 30.
‘sd 3:1’: the first group’s sd is 3 times the others’. ‘shift’: true
difference of the last group’s mean, in sds.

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
| 3 groups, n = 5, normal | Dunn | 2.5% | 5.5% |
| 3 groups, n = 5, normal | Games-Howell | 2.2% | 5.5% |
| 3 groups, n = 5, normal | Tukey | 2.7% | 5.5% |
| 3 groups, n = 5, normal | Welch | 4.0% | 9.0% |
| 3 groups, n = 10, normal | Bayesian | 4.5% | 10.5% |
| 3 groups, n = 10, normal | Dunn | 2.8% | 5.5% |
| 3 groups, n = 10, normal | Games-Howell | 2.8% | 6.0% |
| 3 groups, n = 10, normal | Tukey | 2.3% | 5.0% |
| 3 groups, n = 10, normal | Welch | 4.7% | 11.0% |
| 5 groups, n = 10, normal | Bayesian | 3.4% | 20.0% |
| 5 groups, n = 10, normal | Dunn | 0.8% | 5.0% |
| 5 groups, n = 10, normal | Games-Howell | 0.8% | 6.0% |
| 5 groups, n = 10, normal | Tukey | 0.8% | 5.5% |
| 5 groups, n = 10, normal | Welch | 4.6% | 27.0% |
| 3 groups, n = 10, shift 1, normal | Bayesian | 3.5% | 3.5% |
| 3 groups, n = 10, shift 1, normal | Dunn | 1.0% | 1.0% |
| 3 groups, n = 10, shift 1, normal | Games-Howell | 0.5% | 0.5% |
| 3 groups, n = 10, shift 1, normal | Tukey | 1.0% | 1.0% |
| 3 groups, n = 10, shift 1, normal | Welch | 4.5% | 4.5% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Bayesian | 6.0% | 6.0% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Dunn | 6.5% | 6.5% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Games-Howell | 2.5% | 2.5% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Tukey | 8.5% | 8.5% |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Welch | 6.0% | 6.0% |

Per contrast, the Bayesian model and the unadjusted Welch tests stay
near 5%; the adjusted methods fall below it, because they spend the 5%
on the whole family. Family-wise, the picture reverses: with five groups
(ten contrasts) at least one false positive appeared in 20.0% of the
Bayesian replicates and 27.0% of the Welch ones, against 5.5% for
Tukey’s test.

This is what the model promises: each posterior probability is correct
for its own contrast, and nothing more. It is not what readers of a
post-hoc table expect. Two remedies to evaluate in this pipeline:
partial pooling of the group means, which shrinks noisy differences when
there are many groups (Gelman, Hill and Yajima 2012), and a stricter pd
threshold that grows with the number of contrasts.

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

With three groups, the Bayesian model detected 54.8% of the true
differences against 43.0% for Tukey’s test. This is the other side of
the missing multiplicity adjustment: more true differences found, and
more false ones.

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
| 3 groups, n = 5, normal | Welch | -0.019 | 0.613 | 2.914 |
| 3 groups, n = 10, normal | Bayesian | 0.013 | 0.450 | 1.890 |
| 3 groups, n = 10, normal | Welch | 0.013 | 0.451 | 1.847 |
| 5 groups, n = 10, normal | Bayesian | -0.005 | 0.432 | 1.894 |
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
| 3 groups, n = 10, shift 1, normal | Welch | 0.004 | 0.450 | 1.855 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Bayesian | -0.019 | 0.927 | 3.489 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | Welch | -0.030 | 0.942 | 3.548 |

The Bayesian 95% credible intervals contained the true difference about
95% of the time in most scenarios. They were too narrow in one: with a
group of 5 samples and three times the sd beside a group of 30, they
covered the truth in 91.0% of the replicates, with a mean width of 4.99
against 6.66 for Welch’s intervals. With so few samples the posterior of
the small group’s sd leans on the prior and on the degrees of freedom
shared with the large group. A wider prior on the sds, or degrees of
freedom per group, are the changes to try.

The estimates showed no systematic bias: the largest, in the skewed null
scenario, is shared by the classical estimates, so it lies in the
simulated data rather than in the model. With heavy tails their error
was clearly smaller than the classical ones (RMSE 0.32 against 0.44),
and so with skew (0.35 against 0.46) and outliers. One caveat: with
skewed data the Student-t location lies between the mean and the mode.
When the groups share their shape, as here, differences in location
equal differences in means; when they do not, they need not.

# 5. Negligible differences

Only the Bayesian model can support “no meaningful difference”: the
share of truly null contrasts where the posterior probability of a
negligible difference (\|d\| ≤ 0.1) exceeds 0.95.

| Scenario | P(ROPE) \> 0.95 | Converged | Seconds per fit |
|:---|---:|---:|---:|
| 2 groups, n = 10, normal | 0 | 1.000 | 0.432 |
| 2 groups, n = 30, normal | 0 | 1.000 | 0.564 |
| 2 groups, n = 10, sd 3:1, normal | 0 | 1.000 | 0.415 |
| 2 groups, n = 10, t3 | 0 | 0.995 | 0.573 |
| 2 groups, n = 10, skewed | 0 | 0.990 | 0.450 |
| 2 groups, n = 5 & 30, sd 3:1, normal | 0 | 1.000 | 0.489 |
| 3 groups, n = 5, normal | 0 | 1.000 | 0.442 |
| 3 groups, n = 10, normal | 0 | 1.000 | 0.506 |
| 5 groups, n = 10, normal | 0 | 1.000 | 0.715 |
| 3 groups, n = 10, shift 1, normal | 0 | 1.000 | 0.522 |
| 3 groups, n = 10, sd 3:1, shift 1, normal | 0 | 0.995 | 0.504 |

No truly null contrast reached P(ROPE) \> 0.95, in any scenario. With 30
samples per group the 95% credible interval of Cohen’s d is about one
unit wide, five times the width of the ROPE \[−0.1, 0.1\]. Showing that
a difference is below 0.1 sd would take about 800 samples per group,
when the true difference is zero. With the default ROPE, P(ROPE) is
useful as a continuous measure (how much of the posterior lies among
negligible differences), but not as a test of equivalence at the sample
sizes of typical microbiome studies.

Fits that failed a convergence check were rare: at most 1.0% of the
replicates in a scenario, mostly with heavy-tailed or skewed data. A fit
took about 0.5 seconds with the four chains run one after another,
against a few milliseconds for the classical tests.

# 6. Conclusions

For two groups, `bayes_compare()` is a sound replacement for the Welch
t-test: equally well calibrated with normal data, more precise with the
heavy tails, outliers and skew common in microbiome data, at a small
cost in power with normal data. Before it is proposed more widely, four
things need work:

1.  **Many groups.** Decide how the method should treat multiplicity:
    partial pooling, a threshold that depends on the number of
    contrasts, or a clear statement that probabilities are per contrast.
    Evaluate the options here.
2.  **Small, variable groups.** Find why the intervals are too narrow
    with 5 samples and a large sd (prior on the sds, shared degrees of
    freedom), and rerun that scenario.
3.  **The default ROPE.** \|d\| ≤ 0.1 is out of reach at typical sample
    sizes; revisit the default (for example \|d\| ≤ 0.2) or present
    P(ROPE) only as a continuous quantity (see the open questions in
    `analysis/reporting.qmd`).
4.  **More scenarios.** Observed richness (counts), more groups, and
    more replicates for the borderline cases.

# Appendix: all results

| scenario | method | reps | fpr | fwer | power | coverage | width | bias | rmse | equivalence | converged | seconds |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| null_k2_n10_normal | Bayesian | 200 | 0.050 | 0.050 | NA | 0.950 | 1.927 | -0.025 | 0.458 | 0 | 1.000 | 0.432 |
| null_k2_n10_normal | Dunn | 200 | 0.070 | 0.070 | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n10_normal | Games-Howell | 200 | 0.060 | 0.060 | NA | 0.940 | 1.873 | -0.023 | 0.464 | NA | NA | 0.002 |
| null_k2_n10_normal | Tukey | 200 | 0.060 | 0.060 | NA | 0.940 | 1.859 | -0.023 | 0.464 | NA | NA | 0.002 |
| null_k2_n10_normal | Welch | 200 | 0.060 | 0.060 | NA | 0.940 | 1.873 | -0.023 | 0.464 | NA | NA | 0.002 |
| null_k2_n30_normal | Bayesian | 200 | 0.050 | 0.050 | NA | 0.950 | 1.041 | 0.011 | 0.265 | 0 | 1.000 | 0.564 |
| null_k2_n30_normal | Dunn | 200 | 0.050 | 0.050 | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n30_normal | Games-Howell | 200 | 0.045 | 0.045 | NA | 0.955 | 1.029 | 0.013 | 0.267 | NA | NA | 0.002 |
| null_k2_n30_normal | Tukey | 200 | 0.045 | 0.045 | NA | 0.955 | 1.028 | 0.013 | 0.267 | NA | NA | 0.002 |
| null_k2_n30_normal | Welch | 200 | 0.045 | 0.045 | NA | 0.955 | 1.029 | 0.013 | 0.267 | NA | NA | 0.002 |
| null_k2_n10_sd3_normal | Bayesian | 200 | 0.045 | 0.045 | NA | 0.955 | 4.254 | -0.028 | 0.928 | 0 | 1.000 | 0.415 |
| null_k2_n10_sd3_normal | Dunn | 200 | 0.055 | 0.055 | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n10_sd3_normal | Games-Howell | 200 | 0.055 | 0.055 | NA | 0.945 | 4.380 | -0.021 | 0.936 | NA | NA | 0.002 |
| null_k2_n10_sd3_normal | Tukey | 200 | 0.060 | 0.060 | NA | 0.940 | 4.179 | -0.021 | 0.936 | NA | NA | 0.002 |
| null_k2_n10_sd3_normal | Welch | 200 | 0.055 | 0.055 | NA | 0.945 | 4.380 | -0.021 | 0.936 | NA | NA | 0.002 |
| null_k2_n10_t3 | Bayesian | 200 | 0.015 | 0.015 | NA | 0.985 | 1.672 | 0.028 | 0.323 | 0 | 0.995 | 0.573 |
| null_k2_n10_t3 | Dunn | 200 | 0.040 | 0.040 | NA | NA | NA | NA | NA | NA | NA | 0.003 |
| null_k2_n10_t3 | Games-Howell | 200 | 0.020 | 0.020 | NA | 0.980 | 1.837 | 0.030 | 0.441 | NA | NA | 0.003 |
| null_k2_n10_t3 | Tukey | 200 | 0.020 | 0.020 | NA | 0.980 | 1.798 | 0.030 | 0.441 | NA | NA | 0.003 |
| null_k2_n10_t3 | Welch | 200 | 0.020 | 0.020 | NA | 0.980 | 1.837 | 0.030 | 0.441 | NA | NA | 0.003 |
| null_k2_n10_skewed | Bayesian | 200 | 0.035 | 0.035 | NA | 0.965 | 1.552 | -0.068 | 0.355 | 0 | 0.990 | 0.450 |
| null_k2_n10_skewed | Dunn | 200 | 0.060 | 0.060 | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n10_skewed | Games-Howell | 200 | 0.035 | 0.035 | NA | 0.965 | 1.840 | -0.077 | 0.459 | NA | NA | 0.002 |
| null_k2_n10_skewed | Tukey | 200 | 0.045 | 0.045 | NA | 0.955 | 1.797 | -0.077 | 0.459 | NA | NA | 0.002 |
| null_k2_n10_skewed | Welch | 200 | 0.035 | 0.035 | NA | 0.965 | 1.840 | -0.077 | 0.459 | NA | NA | 0.002 |
| null_k2_n5v30_sd3_normal | Bayesian | 200 | 0.090 | 0.090 | NA | 0.910 | 4.992 | -0.102 | 1.227 | 0 | 1.000 | 0.489 |
| null_k2_n5v30_sd3_normal | Dunn | 200 | 0.195 | 0.195 | NA | NA | NA | NA | NA | NA | NA | 0.002 |
| null_k2_n5v30_sd3_normal | Games-Howell | 200 | 0.070 | 0.070 | NA | 0.930 | 6.661 | -0.125 | 1.319 | NA | NA | 0.002 |
| null_k2_n5v30_sd3_normal | Tukey | 200 | 0.345 | 0.345 | NA | 0.655 | 2.662 | -0.125 | 1.319 | NA | NA | 0.002 |
| null_k2_n5v30_sd3_normal | Welch | 200 | 0.070 | 0.070 | NA | 0.930 | 6.661 | -0.125 | 1.319 | NA | NA | 0.002 |
| null_k3_n5_normal | Bayesian | 200 | 0.028 | 0.070 | NA | 0.972 | 2.905 | -0.019 | 0.593 | 0 | 1.000 | 0.442 |
| null_k3_n5_normal | Dunn | 200 | 0.025 | 0.055 | NA | NA | NA | NA | NA | NA | NA | 0.004 |
| null_k3_n5_normal | Games-Howell | 200 | 0.022 | 0.055 | NA | 0.978 | 3.636 | -0.019 | 0.613 | NA | NA | 0.004 |
| null_k3_n5_normal | Tukey | 200 | 0.027 | 0.055 | NA | 0.973 | 3.287 | -0.019 | 0.613 | NA | NA | 0.004 |
| null_k3_n5_normal | Welch | 200 | 0.040 | 0.090 | NA | 0.960 | 2.914 | -0.019 | 0.613 | NA | NA | 0.004 |
| null_k3_n10_normal | Bayesian | 200 | 0.045 | 0.105 | NA | 0.955 | 1.890 | 0.013 | 0.450 | 0 | 1.000 | 0.506 |
| null_k3_n10_normal | Dunn | 200 | 0.028 | 0.055 | NA | NA | NA | NA | NA | NA | NA | 0.003 |
| null_k3_n10_normal | Games-Howell | 200 | 0.028 | 0.060 | NA | 0.972 | 2.248 | 0.013 | 0.451 | NA | NA | 0.003 |
| null_k3_n10_normal | Tukey | 200 | 0.023 | 0.050 | NA | 0.977 | 2.174 | 0.013 | 0.451 | NA | NA | 0.003 |
| null_k3_n10_normal | Welch | 200 | 0.047 | 0.110 | NA | 0.953 | 1.847 | 0.013 | 0.451 | NA | NA | 0.003 |
| null_k5_n10_normal | Bayesian | 200 | 0.034 | 0.200 | NA | 0.966 | 1.894 | -0.005 | 0.432 | 0 | 1.000 | 0.715 |
| null_k5_n10_normal | Dunn | 200 | 0.007 | 0.050 | NA | NA | NA | NA | NA | NA | NA | 0.007 |
| null_k5_n10_normal | Games-Howell | 200 | 0.009 | 0.060 | NA | 0.992 | 2.661 | -0.006 | 0.436 | NA | NA | 0.007 |
| null_k5_n10_normal | Tukey | 200 | 0.007 | 0.055 | NA | 0.993 | 2.495 | -0.006 | 0.436 | NA | NA | 0.007 |
| null_k5_n10_normal | Welch | 200 | 0.046 | 0.270 | NA | 0.954 | 1.842 | -0.006 | 0.436 | NA | NA | 0.007 |
| alt_k2_n10_shift1_normal | Bayesian | 200 | NA | NA | 0.525 | 0.950 | 1.941 | 0.002 | 0.446 | NA | 1.000 | 0.438 |
| alt_k2_n10_shift1_normal | Dunn | 200 | NA | NA | 0.565 | NA | NA | NA | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_normal | Games-Howell | 200 | NA | NA | 0.580 | 0.930 | 1.865 | -0.009 | 0.445 | NA | NA | 0.002 |
| alt_k2_n10_shift1_normal | Tukey | 200 | NA | NA | 0.585 | 0.930 | 1.852 | -0.009 | 0.445 | NA | NA | 0.002 |
| alt_k2_n10_shift1_normal | Welch | 200 | NA | NA | 0.580 | 0.930 | 1.865 | -0.009 | 0.445 | NA | NA | 0.002 |
| alt_k2_n30_shift0.5_normal | Bayesian | 200 | NA | NA | 0.490 | 0.970 | 1.040 | -0.007 | 0.239 | NA | 1.000 | 0.561 |
| alt_k2_n30_shift0.5_normal | Dunn | 200 | NA | NA | 0.500 | NA | NA | NA | NA | NA | NA | 0.002 |
| alt_k2_n30_shift0.5_normal | Games-Howell | 200 | NA | NA | 0.515 | 0.970 | 1.026 | -0.007 | 0.240 | NA | NA | 0.002 |
| alt_k2_n30_shift0.5_normal | Tukey | 200 | NA | NA | 0.515 | 0.970 | 1.025 | -0.007 | 0.240 | NA | NA | 0.002 |
| alt_k2_n30_shift0.5_normal | Welch | 200 | NA | NA | 0.515 | 0.970 | 1.026 | -0.007 | 0.240 | NA | NA | 0.002 |
| alt_k2_n10_shift1_outliers | Bayesian | 200 | NA | NA | 0.690 | 0.980 | 1.650 | -0.012 | 0.347 | NA | 1.000 | 0.416 |
| alt_k2_n10_shift1_outliers | Dunn | 200 | NA | NA | 0.805 | NA | NA | NA | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_outliers | Games-Howell | 200 | NA | NA | 0.705 | 0.945 | 1.739 | -0.028 | 0.448 | NA | NA | 0.002 |
| alt_k2_n10_shift1_outliers | Tukey | 200 | NA | NA | 0.720 | 0.945 | 1.705 | -0.028 | 0.448 | NA | NA | 0.002 |
| alt_k2_n10_shift1_outliers | Welch | 200 | NA | NA | 0.705 | 0.945 | 1.739 | -0.028 | 0.448 | NA | NA | 0.002 |
| alt_k2_n10_shift1_skewed | Bayesian | 200 | NA | NA | 0.760 | 0.970 | 1.573 | 0.005 | 0.385 | NA | 0.990 | 0.425 |
| alt_k2_n10_shift1_skewed | Dunn | 200 | NA | NA | 0.850 | NA | NA | NA | NA | NA | NA | 0.002 |
| alt_k2_n10_shift1_skewed | Games-Howell | 200 | NA | NA | 0.660 | 0.980 | 1.777 | -0.012 | 0.473 | NA | NA | 0.002 |
| alt_k2_n10_shift1_skewed | Tukey | 200 | NA | NA | 0.675 | 0.960 | 1.735 | -0.012 | 0.473 | NA | NA | 0.002 |
| alt_k2_n10_shift1_skewed | Welch | 200 | NA | NA | 0.660 | 0.980 | 1.777 | -0.012 | 0.473 | NA | NA | 0.002 |
| alt_k3_n10_shift1_normal | Bayesian | 200 | 0.035 | 0.035 | 0.547 | 0.957 | 1.918 | 0.013 | 0.449 | 0 | 1.000 | 0.522 |
| alt_k3_n10_shift1_normal | Dunn | 200 | 0.010 | 0.010 | 0.405 | NA | NA | NA | NA | NA | NA | 0.003 |
| alt_k3_n10_shift1_normal | Games-Howell | 200 | 0.005 | 0.005 | 0.402 | 0.985 | 2.258 | 0.004 | 0.450 | NA | NA | 0.003 |
| alt_k3_n10_shift1_normal | Tukey | 200 | 0.010 | 0.010 | 0.430 | 0.982 | 2.184 | 0.004 | 0.450 | NA | NA | 0.003 |
| alt_k3_n10_shift1_normal | Welch | 200 | 0.045 | 0.045 | 0.580 | 0.943 | 1.855 | 0.004 | 0.450 | NA | NA | 0.003 |
| alt_k3_n10_sd3_shift1_normal | Bayesian | 200 | 0.060 | 0.060 | 0.380 | 0.945 | 3.489 | -0.019 | 0.927 | 0 | 0.995 | 0.504 |
| alt_k3_n10_sd3_shift1_normal | Dunn | 200 | 0.065 | 0.065 | 0.225 | NA | NA | NA | NA | NA | NA | 0.003 |
| alt_k3_n10_sd3_shift1_normal | Games-Howell | 200 | 0.025 | 0.025 | 0.315 | 0.973 | 4.349 | -0.030 | 0.942 | NA | NA | 0.003 |
| alt_k3_n10_sd3_shift1_normal | Tukey | 200 | 0.085 | 0.085 | 0.112 | 0.953 | 4.243 | -0.030 | 0.942 | NA | NA | 0.003 |
| alt_k3_n10_sd3_shift1_normal | Welch | 200 | 0.060 | 0.060 | 0.422 | 0.938 | 3.548 | -0.030 | 0.942 | NA | NA | 0.003 |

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
