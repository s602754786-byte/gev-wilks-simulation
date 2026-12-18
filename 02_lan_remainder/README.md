[← MLE normality](../01_mle_normality/README.md) · [Study overview](../README.md) · [Next · LRT →](../03_lrt_chi_square/README.md)

# 02 · LAN Remainder at the MLE

## Objective

Does the error in the local asymptotic normality (LAN) expansion concentrate near zero when evaluated at the **random MLE**? The target is $R_n\xrightarrow{P}0$.

## Method

For each true GEV parameter $\theta_0=(\gamma_0,0,1)^\top$, let $s_{\theta_0}(x)$ denote the score in shape, location and scale order. On the same sample used to fit the MLE, define

$$
\hat h_n=\sqrt n(\hat\theta_n-\theta_0),
\qquad S_n=\frac{1}{\sqrt n}\sum_{i=1}^{n}s_{\theta_0}(X_i).
$$

Subtract the local quadratic approximation from the full sample log likelihood difference to obtain the signed remainder

$$
R_n=\ell_n(\hat\theta_n)-\ell_n(\theta_0)
-\hat h_n^\top S_n+\tfrac12\hat h_n^\top I(\theta_0)\hat h_n.
$$

The score and theoretical information per observation are evaluated at the truth. A positive remainder means that the approximation understates the actual log likelihood gain. We retain the original likelihood scale, without the factor of two used in the LRT.

## Results

![Six GEV shapes with signed LAN remainders at sample sizes 100, 1000 and 10000 and a dashed line at zero](LAN_Remainder_all_shapes.png)

Each group contains 5,000 valid observations. All panels use the same vertical transformation $\operatorname{asinh}(R_n/0.1)$ with labels in original units. It keeps both the center and the extreme values visible. Jitter affects only horizontal positions.

## Main Findings

- **Concentration.** For every shape, the fraction with $|R_n|>\epsilon$ decreased at both increases in sample size for each fixed $\epsilon$ in $\{0.1,0.5,1.0\}$. The median and 95th percentile of $|R_n|$ also decreased in every group.
- **Shape dependence.** At $\gamma_0=-0.25$, the 95th percentile of $|R_n|$ fell from 2.699 to 0.888 to 0.369. The proportion above 0.1 in absolute value fell from 69.82% to 44.26% to 21.72%. At $n=10{,}000$, the same proportion was 13.64% for shape 1.00 and 8.70% for shape 0.25. Shape −0.25 showed the slowest concentration over this grid.
- **Asymmetry and extremes.** Signed medians ranged from 0.045 to 0.124 at $n=100$ and were all below 0.005 at $n=10{,}000$. At the largest sample size, one remainder at shape −0.25 was −12.044 even though the median absolute remainder was only 0.028.

Convergence in probability requires the exceedance probability to vanish for **every** fixed positive threshold. These finite samples provide evidence only. Theorem 7.2 of van der Vaart (1998) considers deterministic convergent local sequences. Evaluation at the random MLE needs additional justification, for example tightness of $\hat h_n$ and uniform control of the remainder on bounded sets.

## Numerical Notes

We retained all 15,000 Gumbel remainders and recovered the other 75,000 scores by replaying the original random streams. Both likelihood totals matched on every replay. The [fitting rule](../01_mle_normality/README.md#numerical-notes) was unchanged. All 90,000 remainders were finite, and independent checks confirmed the two signed extremes in each setting.
