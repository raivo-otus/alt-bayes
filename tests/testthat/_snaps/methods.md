# print shows the groups, contrasts and diagnostics

    Code
      print(fake_result())
    Output
      Bayesian group comparison: shannon by Age
      Robust (Student-t) model with group-specific means and sds; 4 chains x 1000 draws
      
      Groups (posterior median [95% CrI])
       group      n  mean              sd               
       Adult      20 1.46 [1.19, 1.73] 0.64 [0.44, 0.84]
       Elderly    15 1.31 [0.84, 1.78] 0.90 [0.67, 1.13]
       Middle age 23 0.89 [0.62, 1.16] 0.49 [0.31, 0.67]
      
      Contrasts (posterior median [95% CrI])
       contrast             difference         Cohen's d          P(>0) P(ROPE)
       Adult - Elderly      0.15 [-0.44, 0.74] 0.19 [-0.57, 0.97] 0.705 0.192  
       Adult - Middle age   0.57 [0.18, 0.96]  0.99 [0.31, 1.80]  0.998 0.004  
       Elderly - Middle age 0.42 [-0.12, 0.96] 0.58 [-0.17, 1.38] 0.934 0.069  
      
      P(>0): probability that the first mean of the contrast is greater.
      P(ROPE): probability of a negligible difference, |d| <= 0.1.
      Diagnostics: OK (max R-hat 1.001, min ESS 2500, 0 divergent transitions)

# summary adds the ROPE split, priors and sampler

    Code
      summary(fake_result())
    Output
      Bayesian group comparison: shannon by Age
      Robust (Student-t) model with group-specific means and sds; 4 chains x 1000 draws
      
      Groups (posterior median [95% CrI])
       group      n  mean              sd               
       Adult      20 1.46 [1.19, 1.73] 0.64 [0.44, 0.84]
       Elderly    15 1.31 [0.84, 1.78] 0.90 [0.67, 1.13]
       Middle age 23 0.89 [0.62, 1.16] 0.49 [0.31, 0.67]
      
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
        normal(0, 2.5) on each group mean (standardised scale)
        normal(0, 1) on each group log sd (standardised scale)
        gamma(2, 0.1) on the degrees of freedom
      
      Sampler: 4 chains, 2000 iterations (1000 warmup), adapt_delta 0.8, seed 1
      Versions: altbayes 0.0.0.9000, brms 2.23.0, rstan 2.32.7

