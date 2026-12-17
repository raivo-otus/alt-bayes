# Reporting a Bayesian group comparison
Rasmus Hindström
2026-12-17

- [0. Purpose](#0-purpose)
- [1. What to report](#1-what-to-report)
- [2. Defaults, and why](#2-defaults-and-why)
- [3. Reading the numbers](#3-reading-the-numbers)
- [4. Wording](#4-wording)
- [5. Worked example](#5-worked-example)
- [6. Open questions](#6-open-questions)
- [Bibliography](#bibliography)

# 0. Purpose

A fixed format for reporting the results of `bayes_compare()`, so that
every analysis reports the same quantities, in the same words, with the
same figures. It is a draft standard: the open questions at the end are
to be settled with the validation study and with the people who will use
it.

The format follows the Bayesian Analysis Reporting Guidelines (BARG;
Kruschke 2021): state the model and priors, the software and sampler,
the convergence checks, and the posterior summaries with the quantities
used to draw conclusions.

``` r
pkgload::load_all(here::here(), quiet = TRUE)
seed <- 1
set.seed(seed)
options(mc.cores = 4)
df <- readRDS(here::here("data", "dataset.rds"))
```

# 1. What to report

Every comparison reports these five items; each comes from one function
call on the result of `bayes_compare()`.

| Item | Where | Function |
|----|----|----|
| Methods paragraph: model (with or without partial pooling), priors, software, sampler, convergence checks, and the between-group sd when the means are pooled | Methods | `report_methods(res)` |
| Group table: mean and sd of each group, with credible intervals | Results or supplement | `report_table(res, "groups")` |
| Contrast table: differences, Cohen’s d, P(\>0), P(ROPE) | Results | `report_table(res)` |
| Results in words, one sentence per contrast | Results | `report_text(res)` |
| Figures: group means and contrasts; predictive check in the supplement | Results, supplement | `plot(res)`, `plot(res, type = "contrasts")`, `plot(res, type = "ppc")` |

If the diagnostics line of `print(res)` does not say OK, fix the fit
(more iterations, or a higher `adapt_delta` in `control`; the pooled
model already uses 0.999) before reporting anything. `report_methods()`
states failed checks in the text, so they cannot go unreported by
accident.

# 2. Defaults, and why

| Setting | Default | Why |
|----|----|----|
| Point estimate | Posterior median | Robust to skewed posteriors, and consistent under transformation (the median of d is d at the median). |
| Interval | 95% equal-tailed credible interval (`ci = 0.95`) | The width readers know from confidence intervals. Unlike the highest-density interval, it is unchanged by transformation and stable with a few thousand draws. |
| Direction | P(A \> B), and pd = max(P(A \> B), P(A \< B)) | A direct answer to “which group has the higher mean?”. |
| Many groups | Partial pooling of the group means with 3 or more groups (`pooling = "auto"`) | The group means are modelled as draws from a common distribution whose sd (tau) is estimated, so they shrink toward each other when the data tell them apart only weakly. This is the Bayesian counterpart of a correction for multiple comparisons (Gelman, Hill and Yajima 2012): no threshold changes with the number of contrasts, the estimates themselves become more cautious. The sds are not pooled. With 2 groups tau would rest on one difference, so `auto` does not pool. |
| Negligible differences | ROPE: \|d\| ≤ 0.1 (`rope = 0.1`, `rope.scale = "d"`) | Half of what Cohen called a small effect (Kruschke 2018). In units of d it applies to any index; give a ROPE in the units of the index (`rope.scale = "raw"`) when the field agrees on a smallest relevant difference. |
| Effect sizes | Difference in means and Cohen’s d | The difference is in the units of the index; d makes indices comparable. d pools the two group sds as their root mean square, as the groups may differ in spread. The log2 fold change is off by default (`effects = "log2fc"` turns it on): the Shannon index is already a logarithm, so a ratio of its means is hard to interpret. |
| Priors | Weakly informative, on the standardised outcome | Proper priors that need no tuning per index or dataset and keep the compiled model the same for every call. Their influence on the results is checked in the validation study. |

# 3. Reading the numbers

| Classical | Bayesian | Note |
|----|----|----|
| Estimate of the difference | Posterior median of the difference | Close under weak priors. |
| 95% confidence interval | 95% credible interval | The CrI contains the difference with 95% probability, given the model and the data. |
| Two-sided p-value | pd | Without pooling and under weak priors, p ≈ 2(1 − pd) of an unadjusted test (Makowski et al. 2019). |
| “Not significant” | P(ROPE) | A high P(ROPE) supports “no meaningful difference”. A non-significant p-value cannot: it may only mean too few samples. |
| Post-hoc correction for many tests | Partial pooling of the group means | Not a correction of the probabilities but a model that shrinks noisy differences; each probability is then read on its own (see `analysis/validation.qmd` for how it compares with adjusted tests). |

# 4. Wording

Write about the group *means*, with the probability attached:

- Do: “The posterior probability that the mean Shannon index is higher
  in Adult than in Middle_age is 0.985.”
- Do: “The difference in mean Shannon index (Adult − Middle_age) was
  0.45 (95% CrI 0.03 to 0.88).”
- Do not write “the probability of observing a higher Shannon index in
  Adult”. That is a statement about a new sample, not about the mean,
  and the probability is much lower.
- Do not write “significant” or “non-significant”. These words belong to
  p-values and a threshold; report the probabilities.
- Do not write “the CrI includes zero, so the groups do not differ”. Use
  P(ROPE): an interval that includes zero often also includes
  differences that matter.

# 5. Worked example

The age groups of the example data, each compared with `Adult` as the
reference (`contrast = "reference"`).

``` r
res <- bayes_compare(df, outcome = "shannon", group = "Age",
                     contrast = "reference", reference = "Adult",
                     seed = seed)
```

    compiling the Stan model with partial pooling (once per R session)

**Methods.**

Differences in shannon between Age groups were estimated with a Bayesian
model in which shannon followed a Student-t distribution with a separate
standard deviation for each group and a shared degrees-of-freedom
parameter, which makes the estimates robust to outliers (Kruschke 2013).
The group means were partially pooled: they were modelled as draws from
a common normal distribution whose standard deviation (tau, the
between-group standard deviation) was estimated from the data. This
shrinks the group means toward each other, the more so the less the data
tell them apart, and makes comparisons among many groups more cautious
without a separate correction for multiple comparisons (Gelman, Hill and
Yajima 2012). The outcome was standardised before fitting; the priors,
on that scale, were normal(0, 2.5) on the overall mean,
half-normal(0, 1) on tau, normal(0, 1) on the log standard deviations
and gamma(2, 0.1) on the degrees of freedom. The posterior median of tau
was 0.36 (95% CrI 0.07 to 1.10) in units of shannon. The model was
fitted with brms 2.23.0 (Bürkner 2017) and rstan 2.32.7, with 4 chains
of 2000 iterations (1000 warmup) and a target acceptance rate
(adapt_delta) of 0.999, giving 4000 posterior draws. All R-hat values
were below 1.01, bulk and tail effective sample sizes were at least 1064
and there were no divergent transitions. Every group was compared with
Adult. We report posterior medians with 95% equal-tailed credible
intervals and the posterior probability of the direction of each
difference, and the probability that the difference lies within a region
of practical equivalence of \|d\| \<= 0.1 (Makowski et al. 2019).
Cohen’s d was computed for each posterior draw as the difference in
means divided by the root mean square of the two group standard
deviations.

**Results.**

Mean shannon was 0.13 lower in Elderly than in Adult (95% CrI of
Elderly - Adult: -0.59 to 0.31; Cohen’s d = -0.16 \[-0.75, 0.40\]).
P(Adult \> Elderly) = 0.733; P(negligible, \|d\| \<= 0.1) = 0.254. Mean
shannon was 0.45 lower in Middle_age than in Adult (95% CrI of
Middle_age - Adult: -0.88 to -0.03; Cohen’s d = -0.78 \[-1.57, -0.04\]).
P(Adult \> Middle_age) = 0.985; P(negligible, \|d\| \<= 0.1) = 0.036.

| Group      |   n | Mean \[95% CrI\]    | SD \[95% CrI\]      |
|:-----------|----:|:--------------------|:--------------------|
| Adult      |  24 | 1.41 \[1.13, 1.69\] | 0.64 \[0.48, 0.90\] |
| Elderly    |  18 | 1.27 \[0.90, 1.68\] | 0.88 \[0.64, 1.27\] |
| Middle_age |  16 | 0.95 \[0.68, 1.26\] | 0.50 \[0.36, 0.76\] |

Posterior median and 95% credible interval of the mean and sd of the
Shannon index in each age group.

| Contrast | Difference \[95% CrI\] | Cohen’s d | P(\>0) | P(ROPE) |
|:---|:---|:---|:---|:---|
| Elderly - Adult | -0.13 \[-0.59, 0.31\] | -0.16 \[-0.75, 0.40\] | 0.267 | 0.254 |
| Middle_age - Adult | -0.45 \[-0.88, -0.03\] | -0.78 \[-1.57, -0.04\] | 0.015 | 0.036 |

Difference in mean Shannon index of each age group from Adult. P(\>0):
posterior probability that the difference is positive. P(ROPE):
posterior probability that it is negligible, \|d\| ≤ 0.1.

![Posterior of the partially pooled mean Shannon index of each age group
(median, 66% and 95% credible intervals), beside the sample mean
(diamond) and the
samples.](reporting_files/figure-commonmark/figure-groups-1.png)

![Posterior of the difference of each age group from Adult. Dashed: no
difference; shaded: negligible
differences.](reporting_files/figure-commonmark/figure-contrasts-1.png)

# 6. Open questions

To settle before the format is proposed for wider use:

1.  **Size of the ROPE.** In the validation study no truly null contrast
    reached P(ROPE) \> 0.95 with up to 30 samples per group: showing a
    difference below \|d\| = 0.1 takes about 800 samples per group.
    Should the default be wider (for example \|d\| ≤ 0.2), or in the
    units of each index (for example 0.1 for the Shannon index), or
    should P(ROPE) be reported only as a continuous quantity?
2.  **A decision rule.** Should the standard name a “credible
    difference” (for example pd \> 0.975 and P(ROPE) \< 0.05), or only
    report the probabilities? A rule makes results easy to summarise,
    but brings back the dichotomy of significance testing.
3.  **Many groups.** Partly settled: the group means are partially
    pooled by default with 3 or more groups. In the validation study
    this kept the share of replicates with at least one false positive
    (pd \> 0.975) at 3% or less with 3, 5 and 10 groups, against about
    5% for Tukey’s test and up to 54% without pooling. Still open:
    pooling has less power than Tukey’s test when a single group stands
    out, because it shrinks that group toward the others. Should the
    standard then also show the unpooled comparison, or should the model
    use a heavier-tailed distribution for the group means?
4.  **Predictive statements.** Should the standard add the probability
    that a new sample from A has a higher index than one from B, a
    common-language effect size?

# Bibliography

- Gelman, Andrew, Jennifer Hill, and Masanao Yajima. 2012. “Why We
  (Usually) Don’t Have to Worry About Multiple Comparisons.” *Journal of
  Research on Educational Effectiveness* 5 (2): 189–211.
- Kruschke, John K. 2018. “Rejecting or Accepting Parameter Values in
  Bayesian Estimation.” *Advances in Methods and Practices in
  Psychological Science* 1 (2): 270–80.
- Kruschke, John K. 2021. “Bayesian Analysis Reporting Guidelines.”
  *Nature Human Behaviour* 5: 1282–91.
- Makowski, Dominique, Mattan S. Ben-Shachar, S. H. Annabel Chen, and
  Daniel Lüdecke. 2019. “Indices of Effect Existence and Significance in
  the Bayesian Framework.” *Frontiers in Psychology* 10: 2767.
