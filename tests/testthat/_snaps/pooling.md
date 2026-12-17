# print and summary show the pooled model and tau

    Code
      print(fake_pooled_result())
    Output
      Bayesian group comparison: shannon by Age
      Robust (Student-t) model with partially pooled means and group-specific sds; 4 chains x 1000 draws
      
      Groups (posterior median [95% CrI])
       group      n  mean              sd               
       Adult      20 1.46 [1.19, 1.73] 0.64 [0.44, 0.84]
       Elderly    15 1.31 [0.84, 1.78] 0.90 [0.67, 1.13]
       Middle age 23 0.89 [0.62, 1.16] 0.49 [0.31, 0.67]
      Between-group sd of the means (tau): 0.30 [0.11, 0.80]
      
      Contrasts (posterior median [95% CrI])
       contrast             difference         Cohen's d          P(>0) P(ROPE)
       Adult - Elderly      0.15 [-0.44, 0.74] 0.19 [-0.57, 0.97] 0.705 0.192  
       Adult - Middle age   0.57 [0.18, 0.96]  0.99 [0.31, 1.80]  0.998 0.004  
       Elderly - Middle age 0.42 [-0.12, 0.96] 0.58 [-0.17, 1.38] 0.934 0.069  
      
      P(>0): probability that the first mean of the contrast is greater.
      P(ROPE): probability of a negligible difference, |d| <= 0.1.
      Diagnostics: OK (max R-hat 1.001, min ESS 2500, 0 divergent transitions)

---

    Code
      summary(fake_pooled_result())
    Output
      Bayesian group comparison: shannon by Age
      Robust (Student-t) model with partially pooled means and group-specific sds; 4 chains x 1000 draws
      
      Groups (posterior median [95% CrI])
       group      n  mean              sd               
       Adult      20 1.46 [1.19, 1.73] 0.64 [0.44, 0.84]
       Elderly    15 1.31 [0.84, 1.78] 0.90 [0.67, 1.13]
       Middle age 23 0.89 [0.62, 1.16] 0.49 [0.31, 0.67]
      Between-group sd of the means (tau): 0.30 [0.11, 0.80]
      
      Contrasts (posterior median [95% CrI])
       contrast             difference         Cohen's d          P(>0) P(ROPE)
       Adult - Elderly      0.15 [-0.44, 0.74] 0.19 [-0.57, 0.97] 0.705 0.192  
       Adult - Middle age   0.57 [0.18, 0.96]  0.99 [0.31, 1.80]  0.998 0.004  
       Elderly - Middle age 0.42 [-0.12, 0.96] 0.58 [-0.17, 1.38] 0.934 0.069  
      
      P(>0): probability that the first mean of the contrast is greater.
      P(ROPE): probability of a negligible difference, |d| <= 0.1.
      Diagnostics: OK (max R-hat 1.001, min ESS 2500, 0 divergent transitions)
      
      Direction and size (ROPE |d| <= 0.1)
       contrast             P(below ROPE) P(in ROPE) P(above ROPE) pd   
       Adult - Elderly      0.206         0.192      0.602         0.705
       Adult - Middle age   <0.001        0.004      0.995         0.998
       Elderly - Middle age 0.038         0.069      0.893         0.934
      
      Priors
        normal(0, 2.5) on the overall mean (standardised scale)
        half-normal(0, 1) on the between-group sd of the means (standardised scale)
        normal(0, 1) on each group log sd (standardised scale)
        gamma(2, 0.1) on the degrees of freedom
      
      Sampler: 4 chains, 2000 iterations (1000 warmup), adapt_delta 0.999, seed 1
      Versions: altbayes 0.0.0.9000, brms 2.23.0, rstan 2.32.7

# report_methods describes partial pooling

    Code
      writeLines(strwrap(report_methods(fake_pooled_result())))
    Output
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
      The posterior median of tau was 0.30 (95% CrI 0.11 to 0.80) in units of
      shannon. The model was fitted with brms 2.23.0 (Bürkner 2017) and rstan
      2.32.7, with 4 chains of 2000 iterations (1000 warmup) and a target
      acceptance rate (adapt_delta) of 0.999, giving 4000 posterior draws.
      All R-hat values were below 1.01, bulk and tail effective sample sizes
      were at least 2500 and there were no divergent transitions. Every pair
      of groups was compared. We report posterior medians with 95%
      equal-tailed credible intervals and the posterior probability of the
      direction of each difference, and the probability that the difference
      lies within a region of practical equivalence of |d| <= 0.1 (Makowski
      et al. 2019). Cohen's d was computed for each posterior draw as the
      difference in means divided by the root mean square of the two group
      standard deviations.

