[← LRT](../03_lrt_chi_square/README.md) · [Study overview](../README.md)

# 04 · Coverage of Profile Likelihood Confidence Sets

## Objective

How often does a nominal 95.00% profile likelihood confidence set contain the true value of a scalar GEV target? We study shape, location, scale and two quantities used in extreme-value analysis.

## Method

For each of 5,000 samples per setting, we fix one target $\psi$ at its true value $\psi_0$ and maximize the full sample log likelihood over the two remaining nuisance parameters $\eta$. With $\theta_0=(\gamma_0,0,1)^\top$, define

$$
\ell_p(\psi_0)=\max_{\eta}\ell_n(\psi_0,\eta),
\qquad LR_p(\psi_0)=2\big[\ell_n(\hat\theta_n)-\ell_p(\psi_0)\big].
$$

One scalar restriction gives a $\chi^2_1$ reference law. The set covers $\psi_0$ exactly when $LR_p(\psi_0)$ is at most the 95th percentile of $\chi^2_1$ (approximately 3.841459). Checking membership at the truth avoids computing interval endpoints. Each target has a separate confidence set. We did not examine Wald intervals or simultaneous coverage.

- **Shape, location or scale.** Fix only that coordinate and optimize the other two.
- **Return level.** Fix the 0.99 quantile at $q_0=F_{\theta_0}^{-1}(0.99)$, corresponding to 100 observation periods.
- **Return period.** Fix $T_0=1/[1-F_{\theta_0}(3)]$ at the common threshold 3. The [true values](True_values.csv) vary with shape.

For a finite return period, both return constraints specify a quantile $F_\theta(q)=u$. Set $(q,u)=(q_0,0.99)$ for the level and $(q,u)=(3,1-1/T_0)$ for the period. With $y=-\log(-\log u)$, substitute $\mu=q-\sigma(\exp(\gamma y)-1)/\gamma$ and optimize over shape and scale. At zero shape use $\mu=q-\sigma y$.

## Results

**N/A at shape −0.40.** The upper endpoint is $\mu_0-\sigma_0/\gamma_0=2.5$. Since $F_{\theta_0}(3)=1$, the return period is infinite. This holds throughout a neighborhood of the truth, so fixing an infinite period imposes no local equality restriction. The usual $\chi^2_1$ calibration does not apply. We retain the common threshold and omit these 15,000 inapplicable fits from the counts.

Each percentage uses 5,000 valid fits. At true coverage 95.00%, the approximate pointwise 95.00% Monte Carlo range is 94.40%–95.60%.

### n = 100 · [CSV](Table_1_coverage_n100.csv)

| Shape γ₀ | Shape | Location | Scale | Return Level | Return Period |
| --- | ---: | ---: | ---: | ---: | ---: |
| -0.40 | 94.36% | 94.36% | 95.26% | 94.32% | N/A |
| -0.25 | 94.40% | 94.10% | 94.90% | 94.42% | 94.34% |
| 0.00 | 94.88% | 94.38% | 94.82% | 94.60% | 94.58% |
| 0.25 | 94.36% | 94.66% | 94.86% | 94.46% | 94.70% |
| 0.50 | 94.74% | 94.54% | 95.22% | 95.16% | 95.16% |
| 0.75 | 94.74% | 94.96% | 94.88% | 94.60% | 94.96% |
| 1.00 | 94.88% | 94.46% | 95.18% | 95.16% | 95.46% |
| Theoretical | 95.00% | 95.00% | 95.00% | 95.00% | 95.00% |

### n = 1,000 · [CSV](Table_2_coverage_n1000.csv)

| Shape γ₀ | Shape | Location | Scale | Return Level | Return Period |
| --- | ---: | ---: | ---: | ---: | ---: |
| -0.40 | 95.32% | 95.42% | 94.82% | 95.08% | N/A |
| -0.25 | 95.16% | 95.20% | 94.56% | 95.28% | 95.16% |
| 0.00 | 95.12% | 94.96% | 95.02% | 94.84% | 94.56% |
| 0.25 | 95.44% | 94.34% | 94.68% | 95.20% | 95.54% |
| 0.50 | 94.82% | 95.30% | 94.46% | 95.00% | 94.92% |
| 0.75 | 95.10% | 95.36% | 95.10% | 94.88% | 95.24% |
| 1.00 | 95.04% | 94.92% | 94.66% | 94.86% | 94.74% |
| Theoretical | 95.00% | 95.00% | 95.00% | 95.00% | 95.00% |

### n = 10,000 · [CSV](Table_3_coverage_n10000.csv)

| Shape γ₀ | Shape | Location | Scale | Return Level | Return Period |
| --- | ---: | ---: | ---: | ---: | ---: |
| -0.40 | 94.70% | 95.16% | 94.38% | 95.02% | N/A |
| -0.25 | 94.82% | 95.32% | 95.16% | 94.94% | 94.92% |
| 0.00 | 95.26% | 95.02% | 95.12% | 94.94% | 95.18% |
| 0.25 | 94.70% | 94.78% | 94.38% | 94.58% | 94.90% |
| 0.50 | 95.30% | 94.68% | 95.56% | 95.58% | 95.40% |
| 0.75 | 94.70% | 94.96% | 95.28% | 94.58% | 94.78% |
| 1.00 | 94.88% | 95.38% | 95.72% | 94.84% | 95.60% |
| Theoretical | 95.00% | 95.00% | 95.00% | 95.00% | 95.00% |

## Main Findings

- At $n=100$, all seven shape and all seven location coverage estimates were below 95.00%. The lowest was 94.10% for location at $\gamma_0=-0.25$. At $n=1{,}000$ the range across all targets was 94.34%–95.54%.
- At $n=10{,}000$, coverage ranged from 94.38% to 95.72%. For scale, shapes −0.40 and 0.25 shared the minimum and shape 1.00 attained the maximum.
- Across all settings, return level coverage ranged from 94.32% to 95.58% and return period coverage from 94.34% to 95.60%. Coverage was generally close to nominal, with no uniform improvement across targets as sample size increased.

## Numerical Notes

The constrained fits use damped Newton steps within the [same parameter bounds](../01_mle_normality/README.md#numerical-notes) as the full fits. A projected full-fit start is followed, if needed, by the true parameter and then a simplex proposal. We check support, gradient, curvature, constraint accuracy and likelihood ordering. All 510,000 applicable fits passed, with 12,523 using additional starts or rechecks. One initial return-level likelihood ratio was slightly negative at shape −0.40 and $n=10{,}000$. Refining the full fit and rechecking all four constraints on that sample gave a positive statistic and unchanged coverage decisions. All analyses use the refined fit. Rates for different targets share samples and can be dependent.
