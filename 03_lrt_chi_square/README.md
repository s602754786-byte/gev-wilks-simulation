[← LAN remainder](../02_lan_remainder/README.md) · [Study overview](../README.md) · [Next · Profile likelihood →](../04_profile_likelihood/README.md)

# 03 · Asymptotic Chi-square Distribution of the LRT

## Objective

How well does Wilks' chi-square approximation describe a likelihood ratio test (LRT) of a fully specified GEV distribution?

## Method

The null hypothesis is $H_0:\theta=\theta_0$ against $H_1:\theta\ne\theta_0$, where $\theta_0=(\gamma_0,0,1)^\top$. Each of the 21 settings has 5,000 independent samples generated under the null. The full model estimates shape, location and scale freely. Fixing all three under the null gives three restrictions and the reference limit

$$
LR_n=2\big[\ell_n(\hat\theta_n)-\ell_n(\theta_0)\big]\xrightarrow{d}\chi^2_3.
$$

Both log likelihoods are totals for the same sample. We reject when $LR_n$ exceeds the 95th percentile of $\chi^2_3$ (approximately 7.814728). The rejection proportion estimates the Type I error rate at nominal level 5.00%.

## Results

The horizontal axis gives theoretical chi-square quantiles and the vertical axis gives ordered likelihood ratios. The red line is $y=x$. The tables use the full-precision cutoff and 5,000 valid statistics per entry. At a true rejection rate of 5.00%, the approximate pointwise 95.00% Monte Carlo range is 4.40%–5.60%.

### n = 100 · [CSV](Table_1_LRT_n100.csv)

![Chi-square Q–Q plots for the seven shapes at sample size 100](Figure_1_LRT_n100.png)

| Shape parameter γ₀ | LR > 7.8147 |
| --- | ---: |
| -0.40 | 5.88% |
| -0.25 | 5.72% |
| 0.00 | 5.10% |
| 0.25 | 5.36% |
| 0.50 | 5.24% |
| 0.75 | 5.08% |
| 1.00 | 5.10% |
| Theoretical | 5.00% |

### n = 1,000 · [CSV](Table_2_LRT_n1000.csv)

![Chi-square Q–Q plots for the seven shapes at sample size 1,000](Figure_2_LRT_n1000.png)

| Shape parameter γ₀ | LR > 7.8147 |
| --- | ---: |
| -0.40 | 4.50% |
| -0.25 | 5.22% |
| 0.00 | 4.92% |
| 0.25 | 4.78% |
| 0.50 | 5.28% |
| 0.75 | 4.66% |
| 1.00 | 4.50% |
| Theoretical | 5.00% |

### n = 10,000 · [CSV](Table_3_LRT_n10000.csv)

![Chi-square Q–Q plots for the seven shapes at sample size 10,000](Figure_3_LRT_n10000.png)

| Shape parameter γ₀ | LR > 7.8147 |
| --- | ---: |
| -0.40 | 5.30% |
| -0.25 | 5.24% |
| 0.00 | 4.84% |
| 0.25 | 5.44% |
| 0.50 | 5.10% |
| 0.75 | 4.78% |
| 1.00 | 4.78% |
| Theoretical | 5.00% |

## Main Findings

- Most quantiles track the identity line for all seven shapes. The extreme upper tail shows more scatter. The largest statistic was 27.854 at $\gamma_0=1$ and $n=100$, where the rejection rate was 5.10%.
- Nineteen of 21 rates fell within 4.40%–5.60%. The two higher rates occurred at $n=100$ for shapes −0.40 (5.88%) and −0.25 (5.72%). At shape −0.40, the [squared-distance diagnostic](../01_mle_normality/README.md) exceeded the same cutoff in 20.72% of samples.
- At $n=10{,}000$, rates ranged from 4.78% to 5.44%. The results support the chi-square calibration at the tested level. Individual rates did not approach 5.00% monotonically.

## Numerical Notes

All 105,000 statistics used the same [local fitting rule](../01_mle_normality/README.md#numerical-notes). None were negative or required correction. The Monte Carlo range applies to a single setting. It does not provide simultaneous coverage across the 21 comparisons.
