# A Monte Carlo Study of Wilks' Theorem for the Generalized Extreme Value Distribution

## Research Objective

How accurate is Wilks' chi-square approximation when the support of the generalized extreme value (GEV) distribution depends on the parameters? This study follows the maximum likelihood estimator (MLE) from its sampling distribution through the local asymptotic normality (LAN) expansion to likelihood ratio tests and profile likelihood confidence sets.

## Simulation Design

| Setting | Values |
| --- | --- |
| Sample size $n$ | 100, 1,000, 10,000 |
| Independent replications | 5,000 per setting, 120,000 samples in total |
| True shape $\gamma_0$ (01–04) | −0.40, −0.25, 0, 0.25, 0.50, 0.75, 1.00 |
| Additional shape (03–04 only) | −0.60 (nonregular) |
| True location $\mu_0$ | 0 |
| True scale $\sigma_0$ | 1 |
| Confidence level | 95.00% |

We use the convention $F_\theta(x)=\exp\\{-(1+\gamma y)^{-1/\gamma}\\}$ for $y=(x-\mu)/\sigma$ and $1+\gamma y>0$, with the Gumbel limit at zero shape.

All four analyses share 105,000 samples and full fits in $(\gamma,\mu,\sigma)$ order for the seven shapes above $-1/2$. The MLE Q–Q plots focus on the Gumbel case ($\gamma_0=0$).

**Crossing the regularity boundary.** Experiments 03 and 04 share another 15,000 samples at $\gamma_0=-0.60$. Here the model fails differentiability in quadratic mean and the Fisher information is not finite (Bücher and Segers, 2017, Proposition 3.2). We can still compute likelihood ratios. The usual chi-square cutoffs serve as benchmarks without assuming Wilks' theorem applies.

## Overview of Experiments

| Experiment | Research question | Reference target |
| --- | --- | --- |
| [01 · MLE Normality](01_mle_normality/README.md) | Does the scaled estimation error approach the predicted joint normal law? | Trivariate normality |
| [02 · LAN Remainder](02_lan_remainder/README.md) | Does the quadratic approximation error at the fitted point vanish in probability? | $R_n \xrightarrow{P} 0$ |
| [03 · LRT](03_lrt_chi_square/README.md) | How well does the chi-square law describe the likelihood ratio under a point null? | $\chi^2_3$ |
| [04 · Profile Likelihood](04_profile_likelihood/README.md) | How often does each scalar confidence set contain its true value? | 95.00% coverage |

**MLE behavior → LAN at the MLE → Wilks' theorem → likelihood-based inference.** This sequence organizes the numerical evidence. Each theoretical step requires its own justification.

## Main Findings

- **MLE.** At shape −0.40, the squared Mahalanobis distance exceeded the 95th percentile of $\chi^2_3$ in 20.72%, 10.34% and 7.72% of samples as $n$ increased.
- **LAN.** Remainders concentrated toward zero most slowly at shape −0.40. At $n=10{,}000$, 47.04% still had $|R_n|>0.1$, compared with 8.70%–21.72% for the other shapes.
- **LRT.** Rejection rates ranged from 4.50% to 5.88% across all eight shapes. At shape −0.60 the rates were 5.76%, 5.16% and 5.66% in increasing order of sample size.
- **Profiles.** At shape −0.60, coverage of the 0.99 quantile was 93.06%, 94.12% and 94.14%. The return period at threshold 3 is infinite at shapes −0.60 and −0.40.

All 120,000 full fits and 570,000 applicable constrained fits passed the numerical checks. The [fitting rule](01_mle_normality/README.md#numerical-notes) selects a local maximum. The simulations cannot establish global optimality or prove the limiting results.

## Reproduction

From the repository root, run `Rscript --vanilla R/reproduce.R` to rebuild all figures and tables from the bundled data without refitting. Run `Rscript --vanilla R/verify.R` to check the results. [Reproduction details](R/README.md) include the seeds, numerical checks and optional simulation commands.

## References

- Bücher, A., and Segers, J. (2017). [On the maximum likelihood estimator for the Generalized Extreme-Value distribution](https://doi.org/10.1007/s10687-017-0292-6). *Extremes*, 20, 839–872. Propositions 3.2 and 3.3.
- van der Vaart, A. W. (1998). [*Asymptotic Statistics*](https://doi.org/10.1017/CBO9780511802256). Cambridge University Press. Chapters 7 and 16.
