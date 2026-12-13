# Probabilistic alternative to 2 group t-test
Rasmus Hindström
2026-12-13

- [0. Summary](#0-summary)
- [1. Data preparation](#1-data-preparation)
- [2. Bayesian estimation](#2-bayesian-estimation)
  - [2.1. Model diagnostics](#21-model-diagnostics)
- [3. Welch t-test](#3-welch-t-test)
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
t.test(shannon ~ Diet, data = df, var.equal = FALSE)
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
two groups. We fail to reject the null hypothesis.

# Bibliography

- Kruschke, J. K. (2013). Bayesian estimation supersedes the t test.
  Journal of Experimental Psychology: General, 142(2), 573–603.
  https://doi.org/10.1037/a0029146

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
    [1] bayesplot_1.15.0 brms_2.23.0      Rcpp_1.1.1       dplyr_1.2.0     

    loaded via a namespace (and not attached):
     [1] bridgesampling_1.2-1  tensorA_0.36.2.1      generics_0.1.4       
     [4] stringi_1.8.7         lattice_0.22-9        digest_0.6.39        
     [7] magrittr_2.0.4        evaluate_1.0.5        grid_4.5.3           
    [10] estimability_1.5.1    RColorBrewer_1.1-3    mvtnorm_1.3-6        
    [13] fastmap_1.2.0         plyr_1.8.9            rprojroot_2.1.1      
    [16] jsonlite_2.0.0        Matrix_1.7-4          processx_3.8.6       
    [19] pkgbuild_1.4.8        backports_1.5.0       ps_1.9.1             
    [22] gridExtra_2.3         Brobdingnag_1.2-9     QuickJSR_1.9.0       
    [25] scales_1.4.0          codetools_0.2-20      abind_1.4-8          
    [28] cli_3.6.5             rlang_1.1.7           withr_3.0.2          
    [31] yaml_2.3.12           StanHeaders_2.32.10   inline_0.3.21        
    [34] rstan_2.32.7          tools_4.5.3           parallel_4.5.3       
    [37] reshape2_1.4.5        rstantools_2.6.0      checkmate_2.3.4      
    [40] coda_0.19-4.1         ggplot2_4.0.2         here_1.0.2           
    [43] vctrs_0.7.1           posterior_1.6.1       R6_2.6.1             
    [46] stats4_4.5.3          matrixStats_1.5.0     lifecycle_1.0.5      
    [49] emmeans_2.0.2         stringr_1.6.0         callr_3.7.6          
    [52] pkgconfig_2.0.3       RcppParallel_5.1.11-2 pillar_1.11.1        
    [55] gtable_0.3.6          loo_2.9.0             glue_1.8.0           
    [58] xfun_0.56             tibble_3.3.1          tidyselect_1.2.1     
    [61] knitr_1.51            farver_2.1.2          htmltools_0.5.9      
    [64] nlme_3.1-168          labeling_0.4.3        rmarkdown_2.30       
    [67] compiler_4.5.3        S7_0.2.1              distributional_0.6.0 
