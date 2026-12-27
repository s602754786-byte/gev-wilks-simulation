# Extended Simulation Study of Wilks' Theorem for the Generalized Extreme Value Distribution

## Research Objective

This extended study examines the sensitivity of likelihood-based inference to the shape parameter of the generalized extreme value (GEV) distribution near and beyond the regularity boundary at $\gamma_0=-1/2$. It supplements the [original six-shape simulation study on the main branch](https://github.com/s602754786-byte/gev-wilks-simulation/tree/main).

- **Near the boundary ($\gamma_0=-0.40$).** This value lies in the difficult range $-1/2<\gamma_0\leq-1/3$ discussed by Bücher and Segers (2017). We repeat all four experiments to examine the expected slow convergence.
- **Beyond the boundary ($\gamma_0=-0.60$).** Differentiability in quadratic mean (DQM) fails for the full three-parameter model, and the score-based Fisher information is no longer a finite matrix. We examine the finite-sample behavior of the likelihood ratio and profile likelihood using the usual chi-square cutoffs as reference benchmarks.

The baseline settings and methods are retained, and the additional results are presented alongside them so that the effect of the shape parameter can be assessed directly.

## Simulation Design

| Setting | Values |
| --- | --- |
| Sample size $n$ | 100, 1,000, 10,000 |
| Independent replications | 5,000 per shape and sample size |
| Baseline shapes | −0.25, 0, 0.25, 0.50, 0.75, 1.00 |
| Additional shapes | −0.40 and −0.60 |
| True location $\mu_0$ | 0 |
| True scale $\sigma_0$ | 1 |
| Confidence level | 95.00% |

For $y=(x-\mu)/\sigma$ and $1+\gamma y>0$, the GEV distribution function is $F_\theta(x)=\exp\left[-(1+\gamma y)^{-1/\gamma}\right]$, with the Gumbel limit at zero shape.

### Scope of the extension

| Experiment | Baseline six shapes | −0.40 | −0.60 | Full comparison |
| --- | --- | --- | --- | --- |
| [01 · MLE Normality](01_mle_normality/README.md) | Included | Included | — | Seven shapes |
| [02 · LAN Remainder](02_lan_remainder/README.md) | Included | Included | — | Seven shapes |
| [03 · LRT](03_lrt_chi_square/README.md) | Included | Included | Included | Eight shapes |
| [04 · Profile Likelihood](04_profile_likelihood/README.md) | Included | Included | Included | Eight shapes |

Each additional shape contributes 15,000 independent samples to the baseline of 90,000. Experiments 01 and 02 use the 105,000 samples at the seven shapes above $-1/2$. Experiments 03 and 04 use all 120,000 samples. The same full fit in $(\gamma,\mu,\sigma)$ order is shared by the applicable analyses.

Experiments 01 and 02 retain their original definitions, which require finite theoretical Fisher information at the truth. Consequently, they omit −0.60. The likelihood-based statistics in experiments 03 and 04 remain computable there, although their usual chi-square calibration has no justification from the regular-case theorem. At both additional shapes, the return period at threshold 3 is infinite, so its profile coverage is reported as N/A.

## Comparison of Results

Each experiment page contains the complete figures, tables and interpretation across all applicable shapes. The table below highlights selected diagnostics at the two additional shapes.

| Diagnostic | Shape | $n=100$ | $n=1{,}000$ | $n=10{,}000$ |
| --- | ---: | ---: | ---: | ---: |
| MLE squared-distance exceedance (reference 5.00%) | −0.40 | 20.72% | 10.34% | 7.72% |
| LAN remainder, $\lvert R_n\rvert>0.1$ | −0.40 | 78.66% | 61.92% | 47.04% |
| LRT rejection (nominal 5.00%) | −0.40 | 5.88% | 4.50% | 5.30% |
| LRT rejection (nominal 5.00%) | −0.60 | 5.76% | 5.16% | 5.66% |
| Return-level coverage (nominal 95.00%) | −0.40 | 94.32% | 95.08% | 95.02% |
| Return-level coverage (nominal 95.00%) | −0.60 | 93.06% | 94.12% | 94.14% |

**Near the boundary.** At −0.40, the MLE and LAN diagnostics approach their theoretical targets more slowly than at the baseline shapes. Even at $n=10{,}000$, the squared-distance exceedance rate is 7.72%, and 47.04% of LAN remainders exceed 0.1 in absolute value, compared with 8.70%–21.72% at the six baseline shapes. The nominal LRT and profile coverage nevertheless remain broadly close to their reference levels.

**Beyond the boundary.** At −0.60, the LRT rejection rates remain close to 5.00% over the sample sizes studied. Profile coverage for the 0.99 quantile is below 95.00% at all three sample sizes. The results describe finite-sample performance and do not determine the nonregular limiting distributions.

All 120,000 full fits and 570,000 applicable constrained fits passed the numerical checks. The [fitting rule](01_mle_normality/README.md#numerical-notes) selects a numerically checked local maximum. The simulations cannot establish global optimality or prove the limiting results.

## Reproduction

From the repository root, run `Rscript --vanilla R/reproduce.R` to rebuild all figures and tables from the bundled data without refitting. Run `Rscript --vanilla R/verify.R` to check the results. [Reproduction details](R/README.md) include the seeds, numerical checks and optional simulation commands.

## References

- Bücher, A., and Segers, J. (2017). [On the maximum likelihood estimator for the Generalized Extreme-Value distribution](https://doi.org/10.1007/s10687-017-0292-6). *Extremes*, 20, 839–872. Propositions 3.2 and 3.3.
- van der Vaart, A. W. (1998). [*Asymptotic Statistics*](https://doi.org/10.1017/CBO9780511802256). Cambridge University Press. Chapters 7 and 16.
