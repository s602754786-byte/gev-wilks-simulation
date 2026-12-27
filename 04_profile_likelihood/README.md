[← LRT](../03_lrt_chi_square/README.md) · [Extended study overview](../README.md)

# 04 · Coverage of Profile Likelihood Confidence Sets

## Objective

We extend the profile likelihood coverage experiment to $\gamma_0=-0.40$ and $\gamma_0=-0.60$ to assess the sensitivity of nominal 95.00% confidence sets near and beyond the regularity boundary. The five targets remain the shape, location, scale, return level and return period from the baseline study.

## Method

For each of 5,000 samples per setting, we fix one target $\psi$ at its true value $\psi_0$ and maximize the full sample log likelihood over the two remaining nuisance parameters $\eta$. With $\theta_0=(\gamma_0,0,1)^\top$, define

$$
\ell_p(\psi_0)=\max_{\eta}\ell_n(\psi_0,\eta),
\qquad LR_p(\psi_0)=2\big[\ell_n(\hat\theta_n)-\ell_p(\psi_0)\big].
$$

Under regularity conditions, one scalar restriction gives a $\chi^2_1$ reference law. The set covers $\psi_0$ exactly when $LR_p(\psi_0)$ is at most the 95th percentile of $\chi^2_1$ (approximately 3.841459). Checking membership at the truth avoids computing interval endpoints. Each target has a separate confidence set. We did not examine Wald intervals or simultaneous coverage.

At $\gamma_0=-0.40$ the condition on the true shape holds. At $\gamma_0=-0.60$ the full GEV model fails the usual DQM condition. We use the same cutoff to measure the finite-sample coverage of the nominal procedure for each applicable target across all eight shapes. The calculation uses likelihoods alone.

- **Shape, location or scale.** Fix only that coordinate and optimize the other two.
- **Return level.** Fix the 0.99 quantile at $q_0=F_{\theta_0}^{-1}(0.99)$, corresponding to 100 observation periods.
- **Return period.** Fix $T_0=1/[1-F_{\theta_0}(3)]$ at the common threshold 3. The [true values](True_values.csv) vary with shape.

For a finite return period, both return constraints specify a quantile $F_\theta(q)=u$. Set $(q,u)=(q_0,0.99)$ for the level and $(q,u)=(3,1-1/T_0)$ for the period. With $y=-\log(-\log u)$, substitute $\mu=q-\sigma(\exp(\gamma y)-1)/\gamma$ and optimize over shape and scale. At zero shape use $\mu=q-\sigma y$.

## Results

**Return period at shapes −0.60 and −0.40.** The upper endpoints $\mu_0-\sigma_0/\gamma_0$ are $5/3$ and $2.5$, respectively. Both are below the threshold 3. Since $F_{\theta_0}(3)=1$, the return period is infinite. This holds throughout a neighborhood of the truth, so fixing an infinite period imposes no local equality restriction. The usual $\chi^2_1$ calibration does not apply. We keep the common threshold, report N/A and exclude these 30,000 inapplicable cases from the fit counts.

Each percentage uses 5,000 valid fits. At true coverage 95.00%, the approximate pointwise 95.00% Monte Carlo range is 94.40%–95.60%.

### n = 100 · [CSV](Table_1_coverage_n100.csv)

| Shape γ₀ | Shape | Location | Scale | Return Level | Return Period |
| --- | ---: | ---: | ---: | ---: | ---: |
| -0.60 | 92.82% | 94.80% | 95.64% | 93.06% | N/A |
| -0.40 | 94.36% | 94.36% | 95.26% | 94.32% | N/A |
| -0.25 | 94.40% | 94.10% | 94.90% | 94.42% | 94.34% |
| 0.00 | 94.88% | 94.38% | 94.82% | 94.60% | 94.58% |
| 0.25 | 94.36% | 94.66% | 94.86% | 94.46% | 94.70% |
| 0.50 | 94.74% | 94.54% | 95.22% | 95.16% | 95.16% |
| 0.75 | 94.74% | 94.96% | 94.88% | 94.60% | 94.96% |
| 1.00 | 94.88% | 94.46% | 95.18% | 95.16% | 95.46% |
| Nominal | 95.00% | 95.00% | 95.00% | 95.00% | 95.00% |

### n = 1,000 · [CSV](Table_2_coverage_n1000.csv)

| Shape γ₀ | Shape | Location | Scale | Return Level | Return Period |
| --- | ---: | ---: | ---: | ---: | ---: |
| -0.60 | 94.38% | 94.78% | 95.24% | 94.12% | N/A |
| -0.40 | 95.32% | 95.42% | 94.82% | 95.08% | N/A |
| -0.25 | 95.16% | 95.20% | 94.56% | 95.28% | 95.16% |
| 0.00 | 95.12% | 94.96% | 95.02% | 94.84% | 94.56% |
| 0.25 | 95.44% | 94.34% | 94.68% | 95.20% | 95.54% |
| 0.50 | 94.82% | 95.30% | 94.46% | 95.00% | 94.92% |
| 0.75 | 95.10% | 95.36% | 95.10% | 94.88% | 95.24% |
| 1.00 | 95.04% | 94.92% | 94.66% | 94.86% | 94.74% |
| Nominal | 95.00% | 95.00% | 95.00% | 95.00% | 95.00% |

### n = 10,000 · [CSV](Table_3_coverage_n10000.csv)

| Shape γ₀ | Shape | Location | Scale | Return Level | Return Period |
| --- | ---: | ---: | ---: | ---: | ---: |
| -0.60 | 94.58% | 94.74% | 94.56% | 94.14% | N/A |
| -0.40 | 94.70% | 95.16% | 94.38% | 95.02% | N/A |
| -0.25 | 94.82% | 95.32% | 95.16% | 94.94% | 94.92% |
| 0.00 | 95.26% | 95.02% | 95.12% | 94.94% | 95.18% |
| 0.25 | 94.70% | 94.78% | 94.38% | 94.58% | 94.90% |
| 0.50 | 95.30% | 94.68% | 95.56% | 95.58% | 95.40% |
| 0.75 | 94.70% | 94.96% | 95.28% | 94.58% | 94.78% |
| 1.00 | 94.88% | 95.38% | 95.72% | 94.84% | 95.60% |
| Nominal | 95.00% | 95.00% | 95.00% | 95.00% | 95.00% |

## Main Findings

- **Near-boundary comparison.** At −0.40, coverage for the four applicable targets ranged from 94.32% to 95.42%. Across the seven shapes above $-1/2$, coverage ranged from 94.10% to 95.72%. The minimum occurred for location at shape −0.25 and $n=100$.
- **Beyond the boundary (−0.60).** At $n=100$, the shape and return level had the lowest coverage (92.82% and 93.06%). At $n=10{,}000$, coverage for shape, location and scale lay between 94.56% and 94.74%.
- **Return level.** At −0.60, coverage of the 0.99 quantile increased from 93.06% to 94.12% to 94.14%. All three estimates fell below the lower pointwise benchmark of 94.40%. The observed shortfall does not determine the limiting coverage.

## Numerical Notes

The constrained fits use damped Newton steps within the [same parameter bounds](../01_mle_normality/README.md#numerical-notes) as the full fits. A projected full-fit start is followed, if needed, by the true parameter and then a simplex proposal. We check support, gradient, curvature, constraint accuracy and likelihood ordering. All 570,000 applicable fits passed. At shape −0.60, 17,309 of 60,000 constrained fits required additional starts or a recheck.

Two initial profile statistics were slightly negative, one for the return level at shape −0.40 ($n=10{,}000$) and one for scale at shape −0.60 ($n=1{,}000$). We refined the full fits and checked all four applicable profiles again on each sample. Both statistics became positive without changing any coverage decision. All analyses use the refined fits. Rates for different targets share samples and can be dependent.
