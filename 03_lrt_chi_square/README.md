[← LAN remainder](../02_lan_remainder/README.md) · [Extended study overview](../README.md) · [Next · Profile likelihood →](../04_profile_likelihood/README.md)

# 03 · Asymptotic Chi-square Distribution of the LRT

## Objective

We extend the likelihood ratio test (LRT) experiment for a fully specified GEV distribution to $\gamma_0=-0.40$ and $\gamma_0=-0.60$. Comparison with the six baseline shapes assesses the chi-square approximation both near the regularity boundary and beyond it.

## Method

The null hypothesis is $H_0:\theta=\theta_0$ against $H_1:\theta\ne\theta_0$, where $\theta_0=(\gamma_0,0,1)^\top$. Each of the 24 settings has 5,000 independent samples generated under the null. The full model estimates shape, location and scale freely. Fixing all three under the null gives three restrictions. Under the usual regularity conditions, the target is

$$
LR_n=2\big[\ell_n(\hat\theta_n)-\ell_n(\theta_0)\big]\xrightarrow{d}\chi^2_3.
$$

**Near and beyond the boundary.** At $\gamma_0=-0.40$, the regularity condition on the true shape holds, and slow convergence is expected. At $\gamma_0=-0.60$, the full GEV family fails differentiability in quadratic mean. We use $\chi^2_3$ as a common reference for the empirical distributions at all eight shapes. No Fisher information matrix enters the statistic, so the comparison remains possible in the nonregular case.

Both log likelihoods are totals for the same sample. We reject when $LR_n$ exceeds the 95th percentile of $\chi^2_3$ (approximately 7.814728). The rejection proportion estimates the Type I error rate at nominal level 5.00%.

## Results

The figures and tables compare all eight shapes. The horizontal axis gives theoretical chi-square quantiles and the vertical axis gives ordered likelihood ratios. The red line is $y=x$. The tables use the full-precision cutoff and 5,000 valid statistics per entry. At a true rejection rate of 5.00%, the approximate pointwise 95.00% Monte Carlo range is 4.40%–5.60%.

### n = 100 · [CSV](Table_1_LRT_n100.csv)

![Chi-square Q–Q plots for the eight shapes at sample size 100](Figure_1_LRT_n100.png)

| Shape parameter γ₀ | LR > 7.8147 |
| --- | ---: |
| -0.60 | 5.76% |
| -0.40 | 5.88% |
| -0.25 | 5.72% |
| 0.00 | 5.10% |
| 0.25 | 5.36% |
| 0.50 | 5.24% |
| 0.75 | 5.08% |
| 1.00 | 5.10% |
| Nominal | 5.00% |

### n = 1,000 · [CSV](Table_2_LRT_n1000.csv)

![Chi-square Q–Q plots for the eight shapes at sample size 1,000](Figure_2_LRT_n1000.png)

| Shape parameter γ₀ | LR > 7.8147 |
| --- | ---: |
| -0.60 | 5.16% |
| -0.40 | 4.50% |
| -0.25 | 5.22% |
| 0.00 | 4.92% |
| 0.25 | 4.78% |
| 0.50 | 5.28% |
| 0.75 | 4.66% |
| 1.00 | 4.50% |
| Nominal | 5.00% |

### n = 10,000 · [CSV](Table_3_LRT_n10000.csv)

![Chi-square Q–Q plots for the eight shapes at sample size 10,000](Figure_3_LRT_n10000.png)

| Shape parameter γ₀ | LR > 7.8147 |
| --- | ---: |
| -0.60 | 5.66% |
| -0.40 | 5.30% |
| -0.25 | 5.24% |
| 0.00 | 4.84% |
| 0.25 | 5.44% |
| 0.50 | 5.10% |
| 0.75 | 4.78% |
| 1.00 | 4.78% |
| Nominal | 5.00% |

## Main Findings

- **Near-boundary comparison.** At −0.40, the rejection rates were 5.88%, 4.50% and 5.30% as sample size increased. Across the seven shapes above −1/2, 19 of 21 rates fell within 4.40%–5.60%. The two higher rates occurred at $n=100$ for shapes −0.40 (5.88%) and −0.25 (5.72%). At shape −0.40 the [squared-distance diagnostic](../01_mle_normality/README.md) exceeded the same cutoff in 20.72% of samples.
- **Beyond the boundary (−0.60).** The test rejected 288, 258 and 283 times in 5,000 samples at the three increasing sample sizes. The corresponding rates were 5.76%, 5.16% and 5.66%. The first and last are slightly above the pointwise Monte Carlo range.
- **Interpretation.** Most quantiles track the reference line even at −0.60, with more scatter in the upper tail. The three rates show no monotone trend. These finite samples cannot establish whether the limiting distribution at −0.60 is chi-square.

## Numerical Notes

All 120,000 statistics used the same [local fitting rule](../01_mle_normality/README.md#numerical-notes). All full fits passed the numerical checks. Of the 15,000 fits at shape −0.60, 15 required a second start and none reached a search boundary. All final statistics were nonnegative. The Monte Carlo range applies to a single setting. It does not provide simultaneous coverage across the 24 comparisons.
