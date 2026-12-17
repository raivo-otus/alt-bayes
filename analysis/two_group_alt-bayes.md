# Probabilistic alternative to 2 group t-test
Rasmus Hindström
2026-12-17

- [0. Summary](#0-summary)
- [1. Data preparation](#1-data-preparation)
- [2. Bayesian estimation](#2-bayesian-estimation)
  - [2.1. Model diagnostics](#21-model-diagnostics)
  - [2.2. Inference](#22-inference)
- [3. Welch t-test](#3-welch-t-test)
- [4. Side by side](#4-side-by-side)
- [5. Conclusions](#5-conclusions)
- [Bibliography](#bibliography)
- [Session Info](#session-info)

# 0. Summary

This report demonstrates the use and interpretation of a probabilistic
alternative to the two sample t-test. For a more expansive deep dive
into the topic refer to Matti Vuorre’s blog post [How to Compare Two
Groups with Robust Bayesian Estimation in
R](https://vuorre.com/posts/2017-01-02-how-to-compare-two-groups-with-robust-bayesian-estimation-using-r-stan-and-brms/),
much of which is adapted here to the context of microbiome research.

A common task in microbiome research is to compare alpha diversity
between two or more groups. This is often done with the t-test and
concluded as a binary “significant or non-significant” result. The
probabilistic comparison gives a richer inference, as this report shows.
Alpha diversity is a measure of the within sample diversity, and it is
often computed as the number of observed species (richness), the Shannon
index, or the Simpson index. Here we demonstrate comparisons of the
Shannon index, which takes abundance information into account and is
typically close to normally distributed.

The comparison is done with `bayes_compare()` from `R/`, which fits the
model, summarises the posterior and reports the results in a standard
format (see `analysis/reporting.qmd`).

# 1. Data preparation

Here a dataset from the `mia` package is used to demonstrate the
comparison and interpretation differences between the two sample t-test
(Welch t-test) and an alternative probabilistic approach with Bayesian
estimation using the `brms` package. The Shannon index is computed with
`mia::addAlpha()` in `data-raw/make_data.R`, which writes the data frame
loaded here.

``` r
library(rstatix)

# Functions in R/
pkgload::load_all(here::here(), quiet = TRUE)

# Common seed for the model fit and for random draws in plots
seed <- 1
set.seed(seed)
options(mc.cores = 4)
```

``` r
df <- readRDS(here::here("data", "dataset.rds"))
table(df$Diet)
```


    Mixed   Veg 
       28    30 

# 2. Bayesian estimation

As Matti Vuorre (2017) points out, the t-test is only a linear model
under the hood. Extending this idea, we can formulate a probabilistic
model and estimate the parameters of interest: the group means and
standard deviations. Using a Student’s t-distribution and estimating its
degrees of freedom $\nu$ makes the model robust: it is less sensitive to
outliers.

$$y_{i} \sim \mathcal{T}(\nu, \mu_{g[i]}, \sigma_{g[i]})$$

`bayes_compare()` standardises the Shannon index before fitting and puts
weakly informative priors on that scale:

$$\mu_g \sim \mathcal{N}(0, 2.5), \quad \log(\sigma_g) \sim \mathcal{N}(0, 1), \quad \nu \sim \Gamma(2, 0.1)$$

All results are reported back on the scale of the Shannon index.

``` r
res <- bayes_compare(df, outcome = "shannon", group = "Diet", seed = seed)
```

    compiling the Stan model without partial pooling (once per R session)

``` r
res
```

    Bayesian group comparison: shannon by Diet
    Robust (Student-t) model with group-specific means and sds; 4 chains x 1000 draws

    Groups (posterior median [95% CrI])
     group n  mean              sd               
     Mixed 28 1.26 [0.94, 1.57] 0.80 [0.60, 1.08]
     Veg   30 1.24 [1.00, 1.48] 0.63 [0.48, 0.85]

    Contrasts (posterior median [95% CrI])
     contrast    difference         Cohen's d          P(>0) P(ROPE)
     Mixed - Veg 0.01 [-0.39, 0.42] 0.02 [-0.53, 0.58] 0.530 0.277  

    P(>0): probability that the first mean of the contrast is greater.
    P(ROPE): probability of a negligible difference, |d| <= 0.1.
    Diagnostics: OK (max R-hat 1.001, min ESS 2513, 0 divergent transitions)

The group table shows the posterior median of each group’s mean and
standard deviation, with 95% credible intervals (CrI). The contrast
table shows the difference `Mixed - Veg`, its standardised size (Cohen’s
d), the probability that the Mixed diet group has the higher mean
(`P(>0)`), and the probability that the difference is negligible
(`P(ROPE)`): smaller than 0.1 standard deviations, which is half of what
Cohen called a small effect.

## 2.1. Model diagnostics

The last line of the printout checks convergence: all R-hat values are
below 1.01, effective sample sizes are above 400 and there were no
divergent transitions. The posterior predictive check compares the
observed distribution of the Shannon index in each group with data
simulated from the fitted model.

``` r
plot(res, type = "ppc")
```

![](two_group_alt-bayes_files/figure-commonmark/model-diagnostics-1.png)

The model captures the location and spread of each group well enough. It
does not capture the two-peaked shape of the data, which a single
Student-t distribution per group cannot. It also gives some probability
to negative values, which the Shannon index cannot take. Neither matters
much for comparing means, but a family bounded at zero would describe
the data better.

## 2.2. Inference

Inference is made directly from the posterior.

``` r
plot(res)
```

![](two_group_alt-bayes_files/figure-commonmark/plot-groups-1.png)

``` r
plot(res, type = "contrasts")
```

![](two_group_alt-bayes_files/figure-commonmark/plot-contrast-1.png)

``` r
writeLines(report_text(res))
```

    Mean shannon was 0.01 higher in Mixed than in Veg (95% CrI of Mixed - Veg: -0.39 to 0.42; Cohen's d = 0.02 [-0.53, 0.58]). P(Mixed > Veg) = 0.530; P(negligible, |d| <= 0.1) = 0.277.

The probability that the mixed diet group has the higher mean Shannon
diversity is close to 50%, and the 95% credible interval of the
difference spans values on both sides of zero. The data do not tell
which group has the higher mean.

Note what the posterior does *not* say either: the probability that the
difference is negligible is low, because the credible interval also
includes differences that would matter. “No evidence of a difference” is
not evidence of no difference; with this sample size the data cannot
rule out a moderate effect in either direction.

# 3. Welch t-test

Welch t-test frees the assumption of equal variances between the two
groups. It retains the assumption of normality.

In essence the t-test compares the means of two groups, and returns a
p-value: the probability of a t-statistic at least as extreme as the one
computed from the data, if the null hypothesis of no difference between
the groups were true.

``` r
tt_res <- t.test(formula = shannon ~ Diet, data = df, var.equal = FALSE)
tt_res
```


        Welch Two Sample t-test

    data:  shannon by Diet
    t = 0.17328, df = 51.239, p-value = 0.8631
    alternative hypothesis: true difference in means between group Mixed and group Veg is not equal to 0
    95 percent confidence interval:
     -0.3593384  0.4272388
    sample estimates:
    mean in group Mixed   mean in group Veg 
               1.270704            1.236754 

The p-value suggests that there is no significant difference between the
two groups. Also the 95% confidence interval covers zero. We fail to
reject the null hypothesis, but cannot make probabilistic statements.

``` r
d <- cohens_d(
    data = df,
    formula = shannon ~ Diet
)

cat("Cohen's d: ", d$effsize, "\n")
```

    Cohen's d:  0.04571875 

The effect size is negligible.

# 4. Side by side

``` r
k <- res$contrasts
est_ci <- function(est, lower, upper) sprintf("%.2f [%.2f, %.2f]", est, lower, upper)
side <- data.frame(
    Method = c("Welch t-test", "Bayesian estimation"),
    `Mixed - Veg` = c(
        est_ci(unname(diff(rev(tt_res$estimate))), tt_res$conf.int[1],
               tt_res$conf.int[2]),
        est_ci(k$estimate, k$lower, k$upper)
    ),
    Interval = c("95% confidence interval", "95% credible interval"),
    Evidence = c(
        sprintf("p = %.3f", tt_res$p.value),
        sprintf("P(Mixed > Veg) = %.3f; P(negligible) = %.3f",
                k$p_greater, k$p_in_rope)
    ),
    check.names = FALSE
)
knitr::kable(side, format = "pipe")
```

| Method | Mixed - Veg | Interval | Evidence |
|:---|:---|:---|:---|
| Welch t-test | 0.03 \[-0.36, 0.43\] | 95% confidence interval | p = 0.863 |
| Bayesian estimation | 0.01 \[-0.39, 0.42\] | 95% credible interval | P(Mixed \> Veg) = 0.530; P(negligible) = 0.277 |

Both methods estimate a difference close to zero with wide intervals.
Under weak priors the two-sided p-value is close to $2(1 - pd)$, where
$pd$ is the probability of direction: here $2(1 - 0.530) = 0.94$,
against $p = 0.86$.

# 5. Conclusions

Using a probabilistic framework comparing means gives comparable results
to the classical Welch t-test. However, the inference is arguably more
straightforward and easier to grasp: the results are probabilities of
statements about the groups, and the posterior also shows how large a
difference the data still allow.

The benefit of the probabilistic approach to group comparisons becomes
clearer when we move to multi-group comparisons. The same framework is
expandable and inference is similar. With classical tests, the choice of
test, the post-hoc corrections, their assumptions and their
interpretation all need careful consideration.

A methods paragraph for this analysis, generated from the result:

``` r
writeLines(strwrap(report_methods(res)))
```

    Differences in shannon between Diet groups were estimated with a
    Bayesian model in which shannon followed a Student-t distribution with
    a separate mean and standard deviation for each group and a shared
    degrees-of-freedom parameter, which makes the estimates robust to
    outliers (Kruschke 2013). The outcome was standardised before fitting;
    the priors, on that scale, were normal(0, 2.5) on the group means,
    normal(0, 1) on the log standard deviations and gamma(2, 0.1) on the
    degrees of freedom. The model was fitted with brms 2.23.0 (Bürkner
    2017) and rstan 2.32.7, with 4 chains of 2000 iterations (1000 warmup)
    and a target acceptance rate (adapt_delta) of 0.8, giving 4000
    posterior draws. All R-hat values were below 1.01, bulk and tail
    effective sample sizes were at least 2513 and there were no divergent
    transitions. Every pair of groups was compared. We report posterior
    medians with 95% equal-tailed credible intervals and the posterior
    probability of the direction of each difference, and the probability
    that the difference lies within a region of practical equivalence of
    |d| <= 0.1 (Makowski et al. 2019). Cohen's d was computed for each
    posterior draw as the difference in means divided by the root mean
    square of the two group standard deviations.

# Bibliography

- Kruschke, John K. 2013. “Bayesian Estimation Supersedes the t Test.”
  *Journal of Experimental Psychology: General* 142 (2): 573–603.
- Makowski, Dominique, Mattan S. Ben-Shachar, S. H. Annabel Chen, and
  Daniel Lüdecke. 2019. “Indices of Effect Existence and Significance in
  the Bayesian Framework.” *Frontiers in Psychology* 10: 2767.
- Vuorre, Matti. 2017. “How to Compare Two Groups with Robust Bayesian
  Estimation in R.” January 2, 2017.
  <https://vuorre.com/posts/2017-01-02-how-to-compare-two-groups-with-robust-bayesian-estimation-using-r-stan-and-brms/>.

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
    [1] altbayes_0.0.0.9000 testthat_3.3.2      rstatix_0.7.3      

    loaded via a namespace (and not attached):
     [1] tidyselect_1.2.1      dplyr_1.2.0           farver_2.1.2         
     [4] loo_2.9.0             S7_0.2.1              fastmap_1.2.0        
     [7] tensorA_0.36.2.1      digest_0.6.39         estimability_1.5.1   
    [10] lifecycle_1.0.5       StanHeaders_2.32.10   processx_3.8.6       
    [13] magrittr_2.0.4        posterior_1.6.1       compiler_4.5.3       
    [16] rlang_1.1.7           tools_4.5.3           yaml_2.3.12          
    [19] knitr_1.51            labeling_0.4.3        bridgesampling_1.2-1 
    [22] pkgbuild_1.4.8        here_1.0.2            plyr_1.8.9           
    [25] RColorBrewer_1.1-3    pkgload_1.5.0         abind_1.4-8          
    [28] withr_3.0.2           purrr_1.2.1           desc_1.4.3           
    [31] grid_4.5.3            stats4_4.5.3          inline_0.3.21        
    [34] ggplot2_4.0.2         emmeans_2.0.2         scales_1.4.0         
    [37] cli_3.6.5             mvtnorm_1.3-6         rmarkdown_2.30       
    [40] generics_0.1.4        otel_0.2.0            RcppParallel_5.1.11-2
    [43] reshape2_1.4.5        rstan_2.32.7          stringr_1.6.0        
    [46] bayesplot_1.15.0      parallel_4.5.3        matrixStats_1.5.0    
    [49] brms_2.23.0           vctrs_0.7.1           Matrix_1.7-4         
    [52] jsonlite_2.0.0        carData_3.0-6         car_3.1-5            
    [55] callr_3.7.6           Formula_1.2-5         ggdist_3.3.3         
    [58] tidyr_1.3.2           glue_1.8.0            codetools_0.2-20     
    [61] ps_1.9.1              distributional_0.6.0  stringi_1.8.7        
    [64] gtable_0.3.6          QuickJSR_1.9.0        quadprog_1.5-8       
    [67] tibble_3.3.1          pillar_1.11.1         htmltools_0.5.9      
    [70] Brobdingnag_1.2-9     brio_1.1.5            R6_2.6.1             
    [73] rprojroot_2.1.1       evaluate_1.0.5        lattice_0.22-9       
    [76] backports_1.5.0       broom_1.0.12          rstantools_2.6.0     
    [79] Rcpp_1.1.1            coda_0.19-4.1         gridExtra_2.3        
    [82] nlme_3.1-168          checkmate_2.3.4       xfun_0.56            
    [85] pkgconfig_2.0.3      
