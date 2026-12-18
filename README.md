# A Monte Carlo Study of Wilks' Theorem for the Generalized Extreme Value Distribution

## Research Objective

How accurate is Wilks' chi-square approximation when the support of the generalized extreme value (GEV) distribution depends on the parameters? This study follows the maximum likelihood estimator (MLE) from its sampling distribution through the local asymptotic normality (LAN) expansion to likelihood ratio tests and profile likelihood confidence sets.

## Simulation Design

| Setting | Values |
| --- | --- |
| Sample size $n$ | 100, 1,000, 10,000 |
| Independent replications | 5,000 per setting, 90,000 samples in total |
| True shape $\gamma_0$ | −0.25, 0, 0.25, 0.50, 0.75, 1.00 |
| True location $\mu_0$ | 0 |
| True scale $\sigma_0$ | 1 |
| Confidence level | 95.00% |

We use the convention $F_\theta(x)=\exp\\{-(1+\gamma y)^{-1/\gamma}\\}$ for $y=(x-\mu)/\sigma$ and $1+\gamma y>0$, with the Gumbel limit at zero shape.

All four analyses use the same samples and full fits in $(\gamma,\mu,\sigma)$ order. Only the MLE Q–Q plots focus on the Gumbel case ($\gamma_0=0$). The MLE tables and the LAN figure cover all six shapes.

## Overview of Experiments

| Experiment | Research question | Theoretical target |
| --- | --- | --- |
| [01 · MLE Normality](01_mle_normality/README.md) | Does the scaled estimation error approach the predicted joint normal law? | Trivariate normality |
| [02 · LAN Remainder](02_lan_remainder/README.md) | Does the quadratic approximation error at the fitted point vanish in probability? | $R_n \xrightarrow{P} 0$ |
| [03 · LRT](03_lrt_chi_square/README.md) | How well does the chi-square law describe the likelihood ratio under a point null? | $\chi^2_3$ |
| [04 · Profile Likelihood](04_profile_likelihood/README.md) | How often does each scalar confidence set contain its true value? | 95.00% coverage |

**MLE behavior → LAN at the MLE → Wilks' theorem → likelihood-based inference.** This sequence organizes the numerical evidence. Each theoretical step requires its own justification.

## Main Findings

- **MLE.** At shape −0.25, the squared Mahalanobis distance exceeded the 95th percentile of $\chi^2_3$ in 10.74% of samples at $n=100$ and 5.48% at $n=10{,}000$.
- **LAN.** For every shape, the fraction with $|R_n|>\epsilon$ fell as sample size increased for each of $\epsilon=0.1,0.5,1.0$. At $n=10{,}000$, the fraction with $|R_n|>0.1$ ranged from 8.70% to 21.72%.
- **LRT.** At a nominal level of 5.00%, the test rejected in 4.50%–5.72% of samples. The highest rate occurred at shape −0.25 and $n=100$.
- **Profiles.** Across five targets and 18 settings, coverage ranged from 94.10% to 95.72%. The lowest coverage occurred for location at shape −0.25 and $n=100$.

All 90,000 full fits and 450,000 constrained fits passed the numerical checks. The [fitting rule](01_mle_normality/README.md#numerical-notes) selects a local maximum. The simulations cannot establish global optimality or prove the limiting results.

## Reproduction

From the repository root, run `Rscript --vanilla R/reproduce.R` to rebuild all figures and tables from the bundled data without refitting. Run `Rscript --vanilla R/verify.R` to check the results. [Reproduction details](R/README.md) include the seeds, numerical checks and optional simulation commands.

## References

- Bücher, A., and Segers, J. (2017). [On the maximum likelihood estimator for the Generalized Extreme-Value distribution](https://doi.org/10.1007/s10687-017-0292-6). *Extremes*, 20, 839–872. Proposition 3.3.
- van der Vaart, A. W. (1998). [*Asymptotic Statistics*](https://doi.org/10.1017/CBO9780511802256). Cambridge University Press. Chapters 7 and 16.
