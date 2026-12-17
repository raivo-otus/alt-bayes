# Probabilistic multi-group comparison of alpha diversity
Rasmus Hindström
2026-12-17

- [0. Summary](#0-summary)
- [1. Data preparation](#1-data-preparation)
- [2. Model fitting](#2-model-fitting)
- [3. Posterior plotting](#3-posterior-plotting)
- [4. Probabilities and effect sizes](#4-probabilities-and-effect-sizes)
  - [4.1. What partial pooling
    changed](#41-what-partial-pooling-changed)
- [5. Classical approaches to multi-group
  testing](#5-classical-approaches-to-multi-group-testing)
  - [5.1. ANOVA](#51-anova)
  - [5.2. Kruskal-Wallis](#52-kruskal-wallis)
  - [5.3. Side by side](#53-side-by-side)
- [6. Benchmarking speed](#6-benchmarking-speed)
- [7. Conclusions](#7-conclusions)
- [Bibliography](#bibliography)
- [Session Info](#session-info)

# 0. Summary

This report demonstrates the use and interpretation of a probabilistic
alternative to multi-group comparisons of alpha diversity. Group means
are estimated with `bayes_compare()` from `R/`, which fits a robust
Bayesian model with the `brms` package, pools the group means partially
in place of a correction for multiple comparisons, and reports every
pairwise difference in a standard format (see `analysis/reporting.qmd`).
The results are compared with ANOVA and Kruskal-Wallis and their
post-hoc tests.

# 1. Data preparation

The data is the `peerj13075` dataset from the `mia` package. The Shannon
index is computed with `mia::addAlpha()` in `data-raw/make_data.R`,
which writes the data frame loaded here.

``` r
library(dunn.test)
library(microbenchmark)

# Functions in R/
pkgload::load_all(here::here(), quiet = TRUE)

# Common seed for the model fits and for random draws in plots
seed <- 1
set.seed(seed)
options(mc.cores = 4)
```

``` r
df <- readRDS(here::here("data", "dataset.rds"))
table(df$Age)
```


         Adult    Elderly Middle_age 
            24         18         16 

# 2. Model fitting

The response variable is the Shannon index, and the grouping variable is
the 3 classes of `Age`: `Adult`, `Middle_age` and `Elderly`.

Groups are allowed unequal standard deviations, and the data are
modelled with a Student-t distribution whose degrees of freedom $\nu$
are estimated from the data, which makes the estimates robust to
outliers:

$$y_{i} \sim \mathcal{T}(\nu, \mu_{g[i]}, \sigma_{g[i]})$$

With three or more groups, `bayes_compare()` pools the group means
partially (its default, `pooling = "auto"`): each mean is an overall
mean $\alpha$ plus a group effect drawn from a normal distribution whose
standard deviation $\tau$, the between-group sd, is estimated from the
data:

$$\mu_g = \alpha + r_g, \quad r_g \sim \mathcal{N}(0, \tau)$$

When the data tell the groups apart only weakly, $\tau$ is small and the
means shrink toward each other; when they differ clearly, they hardly
shrink. This makes the comparison of many groups more cautious by
itself, in place of a correction for multiple comparisons (Gelman, Hill
and Yajima 2012). The standard deviations are not pooled.

`bayes_compare()` standardises the Shannon index before fitting and puts
weakly informative priors on that scale:

$$\alpha \sim \mathcal{N}(0, 2.5), \quad \tau \sim \mathcal{N}^+(0, 1), \quad
\log(\sigma_g) \sim \mathcal{N}(0, 1), \quad \nu \sim \Gamma(2, 0.1)$$

All results are reported back on the scale of the Shannon index.

``` r
res <- bayes_compare(df, outcome = "shannon", group = "Age", seed = seed)
```

    compiling the Stan model with partial pooling (once per R session)

``` r
res
```

    Bayesian group comparison: shannon by Age
    Robust (Student-t) model with partially pooled means and group-specific sds; 4 chains x 1000 draws

    Groups (posterior median [95% CrI])
     group      n  mean              sd               
     Adult      24 1.41 [1.13, 1.69] 0.64 [0.48, 0.90]
     Elderly    18 1.27 [0.90, 1.68] 0.88 [0.64, 1.27]
     Middle_age 16 0.95 [0.68, 1.26] 0.50 [0.36, 0.76]
    Between-group sd of the means (tau): 0.36 [0.07, 1.10]

    Contrasts (posterior median [95% CrI])
     contrast             difference         Cohen's d          P(>0) P(ROPE)
     Adult - Elderly      0.13 [-0.31, 0.59] 0.16 [-0.40, 0.75] 0.733 0.254  
     Adult - Middle_age   0.45 [0.03, 0.88]  0.78 [0.04, 1.57]  0.985 0.036  
     Elderly - Middle_age 0.31 [-0.11, 0.82] 0.43 [-0.15, 1.16] 0.916 0.122  

    P(>0): probability that the first mean of the contrast is greater.
    P(ROPE): probability of a negligible difference, |d| <= 0.1.
    Diagnostics: OK (max R-hat 1.004, min ESS 1064, 0 divergent transitions)

The group table already shows that the `Middle_age` group has a lower
mean Shannon index than the other two. The line below it gives the
between-group sd, tau, which sets how strongly the means are pooled. The
contrast table quantifies each pairwise difference: its estimate and 95%
credible interval (CrI), its size in standard deviations (Cohen’s d),
the probability that the first group of the contrast has the higher mean
(`P(>0)`), and the probability that the difference is negligible,
smaller than 0.1 standard deviations (`P(ROPE)`).

The last line checks convergence: R-hat values below 1.01, effective
sample sizes above 400 and no divergent transitions.

# 3. Posterior plotting

``` r
plot(res)
```

![](multi_group_alt-bayes_files/figure-commonmark/plot-groups-1.png)

Each half-eye shows the posterior of a group mean, with its median and
66% and 95% credible intervals; the dots beside it are the samples, and
the diamond is the sample mean. Each posterior mean lies a little closer
to the others than its sample mean: partial pooling has shrunk them
toward each other. The `Adult` and `Elderly` means overlap a lot, while
the `Middle_age` mean is lower.

``` r
plot(res, type = "contrasts")
```

![](multi_group_alt-bayes_files/figure-commonmark/plot-contrasts-1.png)

This plot takes the place of the significance brackets of a post-hoc
test: each row is the posterior of one difference, with zero dashed and
the region of negligible differences shaded.

``` r
plot(res, type = "ppc")
```

![](multi_group_alt-bayes_files/figure-commonmark/plot-ppc-1.png)

Data simulated from the fitted model resemble the observed data in each
group, although the model does not reproduce the two peaks of the
`Adult` and `Middle_age` groups and gives some probability to negative
values, which the Shannon index cannot take.

# 4. Probabilities and effect sizes

``` r
knitr::kable(report_table(res), format = "pipe")
```

| Contrast | Difference \[95% CrI\] | Cohen’s d | P(\>0) | P(ROPE) |
|:---|:---|:---|:---|:---|
| Adult - Elderly | 0.13 \[-0.31, 0.59\] | 0.16 \[-0.40, 0.75\] | 0.733 | 0.254 |
| Adult - Middle_age | 0.45 \[0.03, 0.88\] | 0.78 \[0.04, 1.57\] | 0.985 | 0.036 |
| Elderly - Middle_age | 0.31 \[-0.11, 0.82\] | 0.43 \[-0.15, 1.16\] | 0.916 | 0.122 |

``` r
k <- res$contrasts
writeLines(report_text(res))
```

    Mean shannon was 0.13 higher in Adult than in Elderly (95% CrI of Adult - Elderly: -0.31 to 0.59; Cohen's d = 0.16 [-0.40, 0.75]). P(Adult > Elderly) = 0.733; P(negligible, |d| <= 0.1) = 0.254.
    Mean shannon was 0.45 higher in Adult than in Middle_age (95% CrI of Adult - Middle_age: 0.03 to 0.88; Cohen's d = 0.78 [0.04, 1.57]). P(Adult > Middle_age) = 0.985; P(negligible, |d| <= 0.1) = 0.036.
    Mean shannon was 0.31 higher in Elderly than in Middle_age (95% CrI of Elderly - Middle_age: -0.11 to 0.82; Cohen's d = 0.43 [-0.15, 1.16]). P(Elderly > Middle_age) = 0.916; P(negligible, |d| <= 0.1) = 0.122.

These are not classical p-values but posterior probabilities of
statements about the group means, computed from the full posterior
distribution.

Combining the probabilities and effect sizes:

- `Adult` vs `Middle_age`: the `Adult` mean is higher with probability
  0.985, and the whole 95% CrI of Cohen’s d is above zero. The
  difference is not negligible (P(ROPE) = 0.036).
- `Elderly` vs `Middle_age`: the `Elderly` mean is higher with
  probability 0.916, but the 95% CrI of the difference still includes
  zero. The evidence for a difference is weaker than for `Adult` vs
  `Middle_age`, because the `Elderly` group is the most variable and its
  mean the least certain.
- `Adult` vs `Elderly`: the probability that the `Adult` mean is higher
  is 0.733, close to a coin flip, and the CrI spans both directions. The
  data can rule out neither a negligible nor a moderate difference.

## 4.1. What partial pooling changed

With three groups, `bayes_compare()` pooled the group means partially.
The same comparison without pooling shows what that changed:

``` r
res_none <- bayes_compare(df, outcome = "shannon", group = "Age",
                          pooling = "none", seed = seed, keep.fit = FALSE)
```

    compiling the Stan model without partial pooling (once per R session)

``` r
k0 <- res_none$contrasts
est_ci <- function(est, lower, upper) {
    sprintf("%.2f [%.2f, %.2f]", est, lower, upper)
}
knitr::kable(data.frame(
    Contrast = k$contrast,
    `Partially pooled [95% CrI]` = est_ci(k$estimate, k$lower, k$upper),
    `P(>0), pooled` = sprintf("%.3f", k$p_greater),
    `Not pooled [95% CrI]` = est_ci(k0$estimate, k0$lower, k0$upper),
    `P(>0), not pooled` = sprintf("%.3f", k0$p_greater),
    check.names = FALSE
), format = "pipe")
```

| Contrast | Partially pooled \[95% CrI\] | P(\>0), pooled | Not pooled \[95% CrI\] | P(\>0), not pooled |
|:---|:---|:---|:---|:---|
| Adult - Elderly | 0.13 \[-0.31, 0.59\] | 0.733 | 0.14 \[-0.39, 0.67\] | 0.703 |
| Adult - Middle_age | 0.45 \[0.03, 0.88\] | 0.985 | 0.56 \[0.17, 0.95\] | 0.998 |
| Elderly - Middle_age | 0.31 \[-0.11, 0.82\] | 0.916 | 0.42 \[-0.10, 0.96\] | 0.945 |

``` r
tau <- quantile(res$draws$tau, c(0.5, 0.025, 0.975))
```

Pooling pulled the two larger differences toward zero and made them less
certain. The largest, `Adult` − `Middle_age`, shrank from 0.56 to 0.45,
and the probability that the `Adult` mean is higher fell from 0.998 to
0.985. The smallest, `Adult` − `Elderly`, hardly moved, and its interval
narrowed: pooling also lends the less certain `Elderly` mean some of the
information in the other groups. The between-group sd was estimated at
0.36 (95% CrI 0.07 to 1.10): with three groups the data say little about
it, so its posterior is wide and the shrinkage is moderate.

This shrinkage is the Bayesian answer to multiple comparisons. Without
pooling, each probability is correct for its own contrast but, read
across many contrasts, confident wrong conclusions add up, as with
unadjusted pairwise tests. Pooling makes the estimates themselves more
cautious instead of raising the bar for each test. The validation study
(`analysis/validation.qmd`, section 2.2) measures how well this controls
false positives and what it costs in power.

# 5. Classical approaches to multi-group testing

## 5.1. ANOVA

ANOVA would be the closest classical alternative. Assumptions in ANOVA
are normality and equal variance.

``` r
res_anova <- aov(shannon ~ Age, data = df)

summary(res_anova)
```

                Df Sum Sq Mean Sq F value Pr(>F)  
    Age          2  3.188  1.5942   3.194 0.0487 *
    Residuals   55 27.448  0.4991                 
    ---
    Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Our result indicates that Age is a significant predictor of differences
in the Shannon index. After a significant result it is typical to
further inspect the data with a pairwise t-test, or with Tukey’s Honest
Significant Difference (HSD). Both of these require adjusting p-values
because they are post-hoc tests.

``` r
# Pairwise t-test
pairwise.t.test(df$shannon, df$Age, p.adjust = "fdr")
```


        Pairwise comparisons using t tests with pooled SD 

    data:  df$shannon and df$Age 

               Adult Elderly
    Elderly    0.505 -      
    Middle_age 0.047 0.132  

    P value adjustment method: fdr 

``` r
# HSD
res_hsd <- TukeyHSD(res_anova)
res_hsd
```

      Tukey multiple comparisons of means
        95% family-wise confidence level

    Fit: aov(formula = shannon ~ Age, data = df)

    $Age
                             diff        lwr         upr     p adj
    Elderly-Adult      -0.1477303 -0.6783059  0.38284533 0.7814198
    Middle_age-Adult   -0.5690925 -1.1182905 -0.01989461 0.0406666
    Middle_age-Elderly -0.4213623 -1.0060281  0.16330359 0.2011258

Both post-hoc tests point to the significant difference between the
groups `Adult` and `Middle_age`. In the pairwise t-test the difference
between groups `Middle_age` and `Elderly` approaches the significance
boundary (p \< 0.05).

## 5.2. Kruskal-Wallis

Another option to ANOVA is the Kruskal-Wallis test, which relaxes the
assumption of normality. It also needs to be paired with a post-hoc test
to infer pairwise differences after global significance has been tested.
Kruskal-Wallis is typically paired with Dunn’s post-hoc test.

``` r
kruskal.test(shannon ~ Age, df)
```


        Kruskal-Wallis rank sum test

    data:  shannon by Age
    Kruskal-Wallis chi-squared = 7.7239, df = 2, p-value = 0.02103

We get a p-value \< 0.05, so there are ‘significant’ differences between
the groups.

``` r
dunn.test(df$shannon, df$Age, method = "bh", kw = FALSE)
```


                       Dunn's Pairwise Comparison of x by group                   
                                 (Benjamini-Hochberg)                             
    Col Mean-│
    Row Mean │      Adult    Elderly
    ─────────┼──────────────────────
     Elderly │   0.672628
             │     0.2506 
             │
    Middle_a │   2.733071   1.956873
             │     0.0094*    0.0378 

    FDR = 0.05
    Reject Ho if p ≤ FDR/2 with stopping rule, where p = Pr(Z ≥ |z|)

Significant p-values, after adjustment, are reported for the comparison
between groups `Adult` and `Middle_age`.

## 5.3. Side by side

``` r
hsd <- res_hsd$Age
side <- do.call(rbind, lapply(seq_len(nrow(k)), function(i) {
    # Tukey reports later level minus earlier level; flip it to match
    h <- hsd[paste0(k$group2[i], "-", k$group1[i]), ]
    data.frame(
        Contrast = k$contrast[i],
        `Tukey HSD [95% CI]` = est_ci(-h[["diff"]], -h[["upr"]], -h[["lwr"]]),
        `Adjusted p` = sprintf("%.3f", h[["p adj"]]),
        `Bayesian [95% CrI]` = est_ci(k$estimate[i], k$lower[i], k$upper[i]),
        `P(>0)` = sprintf("%.3f", k$p_greater[i]),
        `P(ROPE)` = sprintf("%.3f", k$p_in_rope[i]),
        check.names = FALSE
    )
}))
knitr::kable(side, format = "pipe")
```

| Contrast | Tukey HSD \[95% CI\] | Adjusted p | Bayesian \[95% CrI\] | P(\>0) | P(ROPE) |
|:---|:---|:---|:---|:---|:---|
| Adult - Elderly | 0.15 \[-0.38, 0.68\] | 0.781 | 0.13 \[-0.31, 0.59\] | 0.733 | 0.254 |
| Adult - Middle_age | 0.57 \[0.02, 1.12\] | 0.041 | 0.45 \[0.03, 0.88\] | 0.985 | 0.036 |
| Elderly - Middle_age | 0.42 \[-0.16, 1.01\] | 0.201 | 0.31 \[-0.11, 0.82\] | 0.916 | 0.122 |

Both methods find the clearest difference between `Adult` and
`Middle_age`. The Bayesian estimates are smaller than Tukey’s, because
partial pooling shrinks them toward each other. Both temper the three
comparisons, in different ways: Tukey’s test widens the intervals and
raises the p-values; partial pooling shrinks the estimates. Tukey’s test
also assumes equal variances, while the Bayesian model allows each group
its own.

# 6. Benchmarking speed

Fitting a Bayesian model requires compiling the model to C++ and running
the MCMC sampler. `bayes_compare()` compiles each model (with and
without pooling) only once per R session and reuses it for every later
comparison, of any dataset and any number of groups.

<details class="code-fold">
<summary>Comparison of run times</summary>

``` r
# The first call of a session compiles the model
clear_model_cache()
first_call <- system.time(
    bayes_compare(df, outcome = "shannon", group = "Age", seed = seed)
)[["elapsed"]]

runTimes <- microbenchmark(
    "Bayesian estimation, model compiled" =
        bayes_compare(df, outcome = "shannon", group = "Age", seed = seed),
    "ANOVA + HSD" = TukeyHSD(aov(shannon ~ Age, data = df)),
    times = 5
)
times <- summary(runTimes, unit = "s")[, c("expr", "min", "median", "max")]
times <- rbind(
    data.frame(expr = "Bayesian estimation, first call (compiles)",
               min = first_call, median = first_call, max = first_call),
    times
)

knitr::kable(
    times,
    col.names = c("method", "min (s)", "median (s)", "max (s)"),
    digits = 3, caption = "", format = "pipe"
)
```

</details>

| method                                     | min (s) | median (s) | max (s) |
|:-------------------------------------------|--------:|-----------:|--------:|
| Bayesian estimation, first call (compiles) |  58.910 |     58.910 |  58.910 |
| Bayesian estimation, model compiled        |   1.807 |      1.906 |   2.231 |
| ANOVA + HSD                                |   0.002 |      0.003 |   0.005 |

Once the model is compiled, a comparison with partial pooling takes
about two seconds here, with the four chains run in parallel (without
pooling, about one): slower than ANOVA, but fast enough for routine use.

# 7. Conclusions

The methods agree that the outlier is the `Middle_age` group. The
classical methods give a binary (yes/no) answer for each comparison,
after choosing a test, a post-hoc test and a correction. The
probabilistic method gives, from one model, the size of each difference
with its uncertainty, the probability of its direction, and the
probability that it is negligible.

A methods paragraph for this analysis, generated from the result:

``` r
writeLines(strwrap(report_methods(res)))
```

    Differences in shannon between Age groups were estimated with a
    Bayesian model in which shannon followed a Student-t distribution with
    a separate standard deviation for each group and a shared
    degrees-of-freedom parameter, which makes the estimates robust to
    outliers (Kruschke 2013). The group means were partially pooled: they
    were modelled as draws from a common normal distribution whose standard
    deviation (tau, the between-group standard deviation) was estimated
    from the data. This shrinks the group means toward each other, the more
    so the less the data tell them apart, and makes comparisons among many
    groups more cautious without a separate correction for multiple
    comparisons (Gelman, Hill and Yajima 2012). The outcome was
    standardised before fitting; the priors, on that scale, were normal(0,
    2.5) on the overall mean, half-normal(0, 1) on tau, normal(0, 1) on the
    log standard deviations and gamma(2, 0.1) on the degrees of freedom.
    The posterior median of tau was 0.36 (95% CrI 0.07 to 1.10) in units of
    shannon. The model was fitted with brms 2.23.0 (Bürkner 2017) and rstan
    2.32.7, with 4 chains of 2000 iterations (1000 warmup) and a target
    acceptance rate (adapt_delta) of 0.999, giving 4000 posterior draws.
    All R-hat values were below 1.01, bulk and tail effective sample sizes
    were at least 1064 and there were no divergent transitions. Every pair
    of groups was compared. We report posterior medians with 95%
    equal-tailed credible intervals and the posterior probability of the
    direction of each difference, and the probability that the difference
    lies within a region of practical equivalence of |d| <= 0.1 (Makowski
    et al. 2019). Cohen's d was computed for each posterior draw as the
    difference in means divided by the root mean square of the two group
    standard deviations.

# Bibliography

- Gelman, Andrew, Jennifer Hill, and Masanao Yajima. 2012. “Why We
  (Usually) Don’t Have to Worry About Multiple Comparisons.” *Journal of
  Research on Educational Effectiveness* 5 (2): 189–211.
- Kruschke, John K. 2013. “Bayesian Estimation Supersedes the t Test.”
  *Journal of Experimental Psychology: General* 142 (2): 573–603.
- Makowski, Dominique, Mattan S. Ben-Shachar, S. H. Annabel Chen, and
  Daniel Lüdecke. 2019. “Indices of Effect Existence and Significance in
  the Bayesian Framework.” *Frontiers in Psychology* 10: 2767.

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
    [1] altbayes_0.0.0.9000  testthat_3.3.2       microbenchmark_1.5.0
    [4] dunn.test_1.3.7     

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6          tensorA_0.36.2.1      xfun_0.56            
     [4] ggplot2_4.0.2         QuickJSR_1.9.0        processx_3.8.6       
     [7] inline_0.3.21         lattice_0.22-9        callr_3.7.6          
    [10] quadprog_1.5-8        ps_1.9.1              vctrs_0.7.1          
    [13] tools_4.5.3           generics_0.1.4        stats4_4.5.3         
    [16] parallel_4.5.3        tibble_3.3.1          pkgconfig_2.0.3      
    [19] brms_2.23.0           Matrix_1.7-4          checkmate_2.3.4      
    [22] RColorBrewer_1.1-3    S7_0.2.1              desc_1.4.3           
    [25] distributional_0.6.0  RcppParallel_5.1.11-2 lifecycle_1.0.5      
    [28] compiler_4.5.3        farver_2.1.2          stringr_1.6.0        
    [31] brio_1.1.5            Brobdingnag_1.2-9     codetools_0.2-20     
    [34] htmltools_0.5.9       bayesplot_1.15.0      yaml_2.3.12          
    [37] pillar_1.11.1         StanHeaders_2.32.10   bridgesampling_1.2-1 
    [40] abind_1.4-8           nlme_3.1-168          posterior_1.6.1      
    [43] rstan_2.32.7          tidyselect_1.2.1      digest_0.6.39        
    [46] mvtnorm_1.3-6         stringi_1.8.7         reshape2_1.4.5       
    [49] dplyr_1.2.0           labeling_0.4.3        rprojroot_2.1.1      
    [52] fastmap_1.2.0         grid_4.5.3            here_1.0.2           
    [55] cli_3.6.5             magrittr_2.0.4        loo_2.9.0            
    [58] pkgbuild_1.4.8        withr_3.0.2           scales_1.4.0         
    [61] backports_1.5.0       estimability_1.5.1    rmarkdown_2.30       
    [64] matrixStats_1.5.0     emmeans_2.0.2         otel_0.2.0           
    [67] gridExtra_2.3         coda_0.19-4.1         evaluate_1.0.5       
    [70] knitr_1.51            ggdist_3.3.3          rstantools_2.6.0     
    [73] rlang_1.1.7           Rcpp_1.1.1            glue_1.8.0           
    [76] pkgload_1.5.0         jsonlite_2.0.0        plyr_1.8.9           
    [79] R6_2.6.1             
