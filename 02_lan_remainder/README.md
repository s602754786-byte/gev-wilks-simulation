[← MLE normality](../01_mle_normality/README.md) · [Extended study overview](../README.md) · [Next · LRT →](../03_lrt_chi_square/README.md)

# 02 · LAN Remainder at the MLE

## Objective

The extension adds $\gamma_0=-0.40$ to the six baseline shapes to examine how quickly the local asymptotic normality (LAN) remainder at the **random MLE** concentrates near zero. The target is $R_n\xrightarrow{P}0$.

The original remainder uses the theoretical Fisher information at the truth. The comparison therefore covers seven shapes above $-1/2$ and excludes $\gamma_0=-0.60$, where that information is not finite.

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

![Seven GEV shapes with signed LAN remainders at sample sizes 100, 1000 and 10000 and a dashed line at zero](LAN_Remainder_all_shapes.png)

The figure compares the six baseline shapes and the additional shape −0.40 at all three sample sizes. Each group contains 5,000 valid observations. All panels use the same vertical transformation $\mathrm{asinh}(R_n/0.1)$ with labels in original units. It keeps both the center and the extreme values visible. Jitter affects only horizontal positions.

## Main Findings

- **Concentration.** For every shape, the fraction with $|R_n|>\epsilon$ decreased at both increases in sample size for each fixed $\epsilon$ in $\\{0.1,0.5,1.0\\}$. The median and 95th percentile of $|R_n|$ also decreased for each shape.
- **Near-boundary comparison.** Shape −0.40 showed the slowest concentration across the seven shapes. The 95th percentile of $|R_n|$ fell from 6.979 to 2.456 to 1.251. The proportion above 0.1 in absolute value fell from 78.66% to 61.92% to 47.04%. At $n=10{,}000$, the corresponding proportion for shape −0.25 was 21.72%, the highest among the six baseline shapes.
- **Asymmetry and extremes.** At shape −0.40, signed medians fell from 0.372 to 0.117 to 0.055. At $n=100$, remainders ranged from −40.086 to 33.779. Even at $n=10{,}000$, 6.72% exceeded one in absolute value despite a median absolute remainder of 0.085.

Convergence in probability requires the exceedance probability to vanish for **every** fixed positive threshold. These finite samples provide evidence only. Theorem 7.2 of van der Vaart (1998) considers deterministic convergent local sequences. Evaluation at the random MLE needs additional justification, for example tightness of $\hat h_n$ and uniform control of the remainder on bounded sets.

## Numerical Notes

We retained the original 90,000 remainders. For the 15,000 additional samples at shape −0.40, we independently reproduced both log likelihoods and the scores from the stored random streams. All 105,000 remainders were finite. The [fitting rule](../01_mle_normality/README.md#numerical-notes) was the same across shapes.
