# report_text gives one standard sentence per contrast

    Code
      writeLines(report_text(fake_result()))
    Output
      Mean shannon was 0.15 higher in Adult than in Elderly (95% CrI of Adult - Elderly: -0.44 to 0.74; Cohen's d = 0.19 [-0.57, 0.97]). P(Adult > Elderly) = 0.705; P(negligible, |d| <= 0.1) = 0.192.
      Mean shannon was 0.57 higher in Adult than in Middle age (95% CrI of Adult - Middle age: 0.18 to 0.96; Cohen's d = 0.99 [0.31, 1.80]). P(Adult > Middle age) = 0.998; P(negligible, |d| <= 0.1) = 0.004.
      Mean shannon was 0.42 higher in Elderly than in Middle age (95% CrI of Elderly - Middle age: -0.12 to 0.96; Cohen's d = 0.58 [-0.17, 1.38]). P(Elderly > Middle age) = 0.934; P(negligible, |d| <= 0.1) = 0.069.

# report_methods describes model, sampler and checks

    Code
      writeLines(strwrap(report_methods(fake_result())))
    Output
      Differences in shannon between Age groups were estimated with a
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
      effective sample sizes were at least 2500 and there were no divergent
      transitions. Every pair of groups was compared. We report posterior
      medians with 95% equal-tailed credible intervals and the posterior
      probability of the direction of each difference, and the probability
      that the difference lies within a region of practical equivalence of
      |d| <= 0.1 (Makowski et al. 2019). Cohen's d was computed for each
      posterior draw as the difference in means divided by the root mean
      square of the two group standard deviations.

