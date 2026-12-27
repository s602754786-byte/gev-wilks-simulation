[Extended study overview](../README.md) · [Next · LAN remainder →](../02_lan_remainder/README.md)

# 01 · Asymptotic Normality of the MLE

## Objective

The extension adds $\gamma_0=-0.40$ to the six baseline shapes to assess how rapidly the joint sampling distribution of the GEV estimator approaches the normal law predicted by Bücher and Segers (2017, Proposition 3.3) near the regularity boundary. For shape, location and scale in that order, the target is

$$
T_n=\sqrt n(\hat\theta_n-\theta_0)\xrightarrow{d}N_3(0,\Sigma_0),
\qquad \Sigma_0=I(\theta_0)^{-1}.
$$

The comparison covers seven shapes. At $\gamma_0=-0.60$, the theoretical Fisher information is not finite and the original standardization cannot be used. This case is therefore outside the scope of experiments 01 and 02.

## Method

For each of seven shapes and three sample sizes, we fit all three parameters to 5,000 independent samples from $\theta_0=(\gamma_0,0,1)^\top$. Every standardization uses the theoretical Fisher information **per observation** at the truth, computed by integrating the score outer product. The empirical covariance and fitted Hessian play no role in this scaling.

- **Margins.** Compare $Z_j=T_{n,j}/\sqrt{\Sigma_{0,jj}}$ with a standard normal distribution.
- **Joint distance.** Compare $D^2=T_n^\top I(\theta_0)T_n$ with $\chi^2_3$.
- **Projections.** The Cramér–Wold characterization reduces joint convergence to convergence of all linear projections. Compare $a^\top T_n/\sqrt{a^\top\Sigma_0a}$ with a standard normal. We normalized 100 independent Gaussian vectors and selected directions 1–6 before examining the results.

## Results

Both figures retain the Gumbel case ($\gamma_0=0$) from the baseline study. The tables compare all seven shapes, including the additional shape −0.40. Each row corresponds to a sample size. The red line is the identity line throughout.

### Margins and squared distance

![Three rows of normal Q–Q plots for shape, location and scale, followed by the chi-square Q–Q plot for squared distance](Figure_1_marginal_distance.png)

### Six prespecified directions

![Normal Q–Q plots using the same six unit directions at each sample size](Figure_2_projections.png)

### Exceedance percentages across all shapes

The first column of rates uses the upper 5.00% tail of $\chi^2_3$. The other three use both tails outside the central 95.00% of a standard normal. Only the displayed cutoffs are rounded. Each entry uses 5,000 valid fits. At a true rate of 5.00%, the approximate pointwise 95.00% Monte Carlo range is 4.40%–5.60%.

#### n = 100 · [CSV](Table_1_n100.csv)

| Shape γ₀ | D² > 7.8147 | abs(Zγ) > 1.96 | abs(Zμ) > 1.96 | abs(Zσ) > 1.96 |
| --- | ---: | ---: | ---: | ---: |
| -0.40 | 20.72% | 17.14% | 6.16% | 5.76% |
| -0.25 | 10.74% | 11.92% | 5.86% | 5.86% |
| 0.00 | 7.40% | 8.04% | 5.86% | 5.56% |
| 0.25 | 6.68% | 7.10% | 5.50% | 5.18% |
| 0.50 | 7.36% | 7.32% | 5.60% | 5.04% |
| 0.75 | 8.30% | 6.74% | 4.90% | 5.04% |
| 1.00 | 10.16% | 7.04% | 5.70% | 4.84% |
| Theoretical | 5.00% | 5.00% | 5.00% | 5.00% |

#### n = 1,000 · [CSV](Table_2_n1000.csv)

| Shape γ₀ | D² > 7.8147 | abs(Zγ) > 1.96 | abs(Zμ) > 1.96 | abs(Zσ) > 1.96 |
| --- | ---: | ---: | ---: | ---: |
| -0.40 | 10.34% | 9.60% | 4.76% | 5.50% |
| -0.25 | 6.50% | 6.96% | 4.96% | 5.72% |
| 0.00 | 5.18% | 5.36% | 5.02% | 5.22% |
| 0.25 | 4.88% | 4.82% | 5.58% | 5.34% |
| 0.50 | 5.36% | 5.52% | 4.76% | 5.36% |
| 0.75 | 5.18% | 5.16% | 4.62% | 4.76% |
| 1.00 | 5.38% | 5.24% | 5.30% | 5.26% |
| Theoretical | 5.00% | 5.00% | 5.00% | 5.00% |

#### n = 10,000 · [CSV](Table_3_n10000.csv)

| Shape γ₀ | D² > 7.8147 | abs(Zγ) > 1.96 | abs(Zμ) > 1.96 | abs(Zσ) > 1.96 |
| --- | ---: | ---: | ---: | ---: |
| -0.40 | 7.72% | 7.94% | 5.04% | 5.70% |
| -0.25 | 5.48% | 5.52% | 4.80% | 4.88% |
| 0.00 | 4.88% | 4.78% | 4.92% | 4.92% |
| 0.25 | 5.56% | 5.34% | 5.20% | 5.62% |
| 0.50 | 5.30% | 4.60% | 5.40% | 4.46% |
| 0.75 | 4.74% | 5.28% | 5.06% | 4.78% |
| 1.00 | 4.76% | 4.98% | 4.58% | 4.18% |
| Theoretical | 5.00% | 5.00% | 5.00% | 5.00% |

## Main Findings

- **Near-boundary comparison.** At $\gamma_0=-0.40$, squared-distance exceedances decreased from 20.72% to 10.34% to 7.72%. At $n=10{,}000$ the six baseline rates ranged from 4.74% to 5.56%. The shape margin at −0.40 also remained high at 7.94%.
- **Marginal behavior.** At $n=100$, the standardized shape estimate had the most frequent marginal exceedances for every shape. At $\gamma_0=-0.40$, its rate was 17.14%, compared with 6.16% for location and 5.76% for scale.
- In the Gumbel plots, the lower shape tail and the upper distance tail deviate visibly at $n=100$. The six projections generally follow the line more closely at larger sizes. A finite set of directions and a distance distribution can support joint normality but cannot establish it.

## Numerical Notes

The GEV likelihood can be unbounded over the full parameter space. We used **nlminb** with an analytic gradient over $[-0.99,3]\times[-20,20]\times[-5,5]$ in $(\gamma,\mu,\log\sigma)$ coordinates. We started from sample quantiles, with a median-based Gumbel start and then a simplex proposal available as fallbacks. We accepted the first converged fit with valid support, a finite objective, maximum absolute projected gradient at most $10^{-5}$ for the average negative log likelihood, and positive definite numerical curvature.

Six fits required a second start. None failed or reached a box boundary. We retained all 503 estimates with $\hat\gamma\leq-0.5$. All occurred at $n=100$, with 499 at shape −0.40 (9.98%) and four at shape −0.25. This search extends beyond the compact parameter sets in Proposition 3.3, which require $\gamma>-0.5$ throughout. A checked local solution does not guarantee a global maximum or establish that the theorem applies to this algorithm.
