# Probabilistic alternative to 2 group t-test
Rasmus Hindström
2026-12-13

- [0. Summary](#0-summary)
- [1. Data preparation](#1-data-preparation)
- [2. Bayesian estimation](#2-bayesian-estimation)
  - [2.1. Model diagnostics](#21-model-diagnostics)
  - [2.2. Inference](#22-inference)
- [3. Welch t-test](#3-welch-t-test)
- [4. Conclusions](#4-conclusions)
- [Bibliography](#bibliography)
- [Session Info](#session-info)

# 0. Summary

This report demonstrates the use and interpretation of a probabilistic
alternative to the two sample t-test. For a more expansive deep dive
into the topic refer to Matti Vuorre’s blog post [How to Compare Two
Groups with Robust Bayesian Estimation in
R](https://vuorre.com/posts/2017-01-02-how-to-compare-two-groups-with-robust-bayesian-estimation-using-r-stan-and-brms/).
Much of which is adapted here to the context of microbiome research.

A common task in microbiome research is to compare alpha diversity
between two or more groups. Often done with the t-test and concluded as
a binary “significant or non-significant” result, the more rich
inference provided by the probabilistic comparison will become apparent.
Alpha diversity is a measure of the within sample diversity, and it is
often computed as the number of observed species (richness), the Shannon
index, or the Simpson index. Here we demostrate comparisons of the
Shannon index which takes into account abundance information, and is
typically close to normally distributed.

# 1. Data preparation

Here a dataset from the `mia` package is used to demonstrate the
comparison and interpretation differences between the two sample t-test
(Welch t-test) and an alternative probabilistic approach with Bayesian
estimation using the `brms` package. The Shannon index is computed with
`mia::addAlpha()` in `data-raw/make_data.R`, which writes the data frame
loaded here.

``` r
library(dplyr)
library(brms)
library(bayesplot)
library(rstatix)

# Common seed for the model fits and for random draws in plots
seed <- 1
set.seed(seed)
```

``` r
df <- readRDS(here::here("data", "dataset.rds"))
```

# 2. Bayesian estimation

As Matti Vuorre (2017) points out, the t-test is only a linear model
under the hood. Extending this idea, we can formulate a probabilistic
model and use `brms` to estimate the parameters of interest. In this
case the group means and variances. Using a Student’s t-distribution and
estimating $\nu$ allows for a more robust model that is less sensitive
to outliers.

$$y_{ik} \sim \mathcal{T}(\nu, \mu_k, \sigma_k)$$

$$ \mu_k = \beta_0 + \beta_k$$

$$ \log(\sigma_k) = \gamma_0 + \gamma_k$$

`brms` models $\sigma$ on the log scale, so the `sigma` coefficients in
the model summary need to be exponentiated to be read on the scale of
the Shannon index.

``` r
# Fit Bayesian model (default priors)
fit <- brm(
    formula = bf(
        shannon ~ Diet,
        sigma ~ Diet
    ),
    data = df,
    family = student,
    iter = 4000,
    chains = 4,
    cores = 4,
    seed = seed
)
```

    Compiling Stan program...

    Start sampling

``` r
summary(fit)
```

     Family: student 
      Links: mu = identity; sigma = log 
    Formula: shannon ~ Diet 
             sigma ~ Diet
       Data: df (Number of observations: 58) 
      Draws: 4 chains, each with iter = 4000; warmup = 2000; thin = 1;
             total post-warmup draws = 8000

    Regression Coefficients:
                    Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    Intercept           1.26      0.16     0.94     1.60 1.00     8668     5636
    sigma_Intercept    -0.21      0.15    -0.50     0.10 1.00     9434     5610
    DietVeg            -0.02      0.20    -0.42     0.38 1.00     9271     6188
    sigma_DietVeg      -0.25      0.21    -0.66     0.15 1.00     9499     5641

    Further Distributional Parameters:
       Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    nu    24.12     14.91     5.58    62.45 1.00     8429     4867

    Draws were sampled using sampling(NUTS). For each parameter, Bulk_ESS
    and Tail_ESS are effective sample size measures, and Rhat is the potential
    scale reduction factor on split chains (at convergence, Rhat = 1).

A straight forward interpretation of the model can be made from the 95%
credible intervals (CIs). Here our baseline group is the Mixed diet. The
intercept for DietVeg shows the difference in the Shannon index compared
to the Mixed diet.

The CI for the intercept of DietVeg indicates that the difference
between the two groups is likely to not be meaningful, as the CI
includes 0.

## 2.1. Model diagnostics

``` r
plot(fit)
```

![](two_group_alt-bayes_files/figure-commonmark/model-diagnostics-1.png)

``` r
pp_check(fit, ndraws = 50)
```

![](two_group_alt-bayes_files/figure-commonmark/model-diagnostics-2.png)

The model summary shows non-pathogenic Rhat values, indicating that the
chains have converged. Effective sample sizes are sufficiently high (\>
1000) for each parameter. Chains are well mixed in the traceplots. The
posterior predictive plot shows that the model is able to capture the
observed data well enough. However, the two peaked nature of the data is
not captured.

## 2.2. Inference

Inference can directly be made from the posterior draws.

``` r
draws <- as_draws_df(fit)
post_mixed <- draws$b_Intercept
post_veg <- draws$b_Intercept + draws$b_DietVeg

# Probability of mixed > veg?
p_mixed <- mean(post_mixed > post_veg)

# Log2fc effect size?
log2fc <- log2(post_mixed / post_veg)
mean_log2fc <- mean(log2fc)
ci_log2fc <- quantile(log2fc, probs = c(0.025, 0.975))

cat("Prob(mixed > veg) = ", p_mixed)
```

    Prob(mixed > veg) =  0.537625

``` r
cat("\nMean fc: ", mean_log2fc)
```


    Mean fc:  0.01638681

``` r
cat("\nCI: ", ci_log2fc[1], " - ", ci_log2fc[2])
```


    CI:  -0.466777  -  0.4734011

Here we see a close to 50% probability that the mixed diet group has a
higher mean shannon diversity then the vegetarian diet group. Also the
95% credible interval covers zero. Across diet, Shannon index does not
seem to differ in this data.

# 3. Welch t-test

Welch t-test frees the assumption of equal variances between the two
groups. It retains the assumption of normality.

In essence the t-test compares the means of two groups, and returns a
p-value indicating the probability of observing the data if the null
hypothesis is true. The p-value is computed as the probability of
observing a t-statistic as extreme as the one computed from the data,
under the null hypothesis. The null hypothesis states that there is no
difference between the two groups.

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

cat("Cohen's D: ", d$effsize, "\n")
```

    Cohen's D:  0.04571875 

In addition, the effect size is negligible.

# 4. Conclusions

Using a probabilisitic framework comparing means give comperable results
to the classical Welch t-test. However the inference is arguably more
straight forward, and easier to grasp. Probabilistic statements are
possible, and working with posterior draws is intuitive.

The benefit of the probabilistic approach to group comparisons will
become more clear, as we move to multi-group comparisons. The same
framework is expandable and inference is similar. Unlike with classical
tests, where careful consideration has to be made choice of test,
post-hoc corrections, and their assumptions and interpretation.

# Bibliography

- Vuorre, Matti. 2017. “How to Compare Two Groups with Robust Bayesian
  Estimation in R.” January 2, 2017.
  <https://vuorre.com/posts/2017-01-02-how-to-compare-two-groups-with-robust-bayesian-estimation-using-r-stan-and-brms/>.

# Session Info

``` r
sessionInfo()
```

    R version 4.5.3 (2026-03-11)
    Platform: aarch64-apple-darwin25.6.0
    Running under: macOS Tahoe 26.6.2

    Matrix products: default
    BLAS:   /nix/store/z3l90sgnhvcasmk6c7mwykjc4c3jarhs-blas-3/lib/libblas.dylib 
    LAPACK: /nix/store/9bfnrycd89i3hcwy3a0bh5d8jhqq899j-openblas-0.3.33/lib/libopenblas.0.3.dylib;  LAPACK version 3.12.0

    locale:
    [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

    time zone: Europe/Helsinki
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] rstatix_0.7.3    bayesplot_1.15.0 brms_2.23.0      Rcpp_1.1.1      
    [5] dplyr_1.2.0     

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6          tensorA_0.36.2.1      xfun_0.56            
     [4] ggplot2_4.0.2         QuickJSR_1.9.0        processx_3.8.6       
     [7] inline_0.3.21         lattice_0.22-9        callr_3.7.6          
    [10] vctrs_0.7.1           tools_4.5.3           ps_1.9.1             
    [13] generics_0.1.4        stats4_4.5.3          parallel_4.5.3       
    [16] tibble_3.3.1          pkgconfig_2.0.3       Matrix_1.7-4         
    [19] checkmate_2.3.4       RColorBrewer_1.1-3    S7_0.2.1             
    [22] distributional_0.6.0  RcppParallel_5.1.11-2 lifecycle_1.0.5      
    [25] compiler_4.5.3        farver_2.1.2          stringr_1.6.0        
    [28] Brobdingnag_1.2-9     codetools_0.2-20      carData_3.0-6        
    [31] htmltools_0.5.9       yaml_2.3.12           Formula_1.2-5        
    [34] pillar_1.11.1         car_3.1-5             tidyr_1.3.2          
    [37] StanHeaders_2.32.10   bridgesampling_1.2-1  abind_1.4-8          
    [40] nlme_3.1-168          posterior_1.6.1       rstan_2.32.7         
    [43] tidyselect_1.2.1      digest_0.6.39         mvtnorm_1.3-6        
    [46] stringi_1.8.7         reshape2_1.4.5        purrr_1.2.1          
    [49] labeling_0.4.3        rprojroot_2.1.1       fastmap_1.2.0        
    [52] grid_4.5.3            here_1.0.2            cli_3.6.5            
    [55] magrittr_2.0.4        loo_2.9.0             pkgbuild_1.4.8       
    [58] broom_1.0.12          withr_3.0.2           scales_1.4.0         
    [61] backports_1.5.0       estimability_1.5.1    rmarkdown_2.30       
    [64] emmeans_2.0.2         matrixStats_1.5.0     gridExtra_2.3        
    [67] coda_0.19-4.1         evaluate_1.0.5        knitr_1.51           
    [70] rstantools_2.6.0      rlang_1.1.7           glue_1.8.0           
    [73] jsonlite_2.0.0        plyr_1.8.9            R6_2.6.1             
