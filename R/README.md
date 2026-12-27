[Study overview](../README.md)

# Reproducing the study

Use the repository root as the working directory. We tested R 4.5.1 on macOS with the standard R packages and a Cairo PNG device. No additional R packages are required.

## Rebuild and verify

~~~sh
Rscript --vanilla R/reproduce.R
Rscript --vanilla R/verify.R
~~~

The first command reads the three compressed files in [data](../data/) and writes PNG and vector PDF figures, CSV tables and diagnostics under `runs/rebuilt/`. It leaves the reported files unchanged. Append `01`, `02`, `03` or `04` to rebuild only one analysis. The second command checks the archived results, including the 207 empirical percentages, three N/A entries, seven information matrices, projection scaling and 105,000 signed remainders.

- **study.rds** contains the estimates, fit status, both log likelihood totals, information and covariance matrices, and projection directions.
- **lan.rds** contains the three normalized score components and signed remainder for each sample.
- **profiles.rds** contains the applicable constrained log likelihoods per sample, optimization status and constraint diagnostics. The return-period column is structurally missing for shape −0.40 because the threshold exceeds the upper endpoint. The study retained the maximum constraint errors by setting and target, without storing every constrained parameter vector.

All three files share the same simulation IDs. Cells 1–18 keep the original six shapes in ascending order within each sample size. Cells 19–21 add shape −0.40 at increasing sample sizes (IDs 90,001–105,000), preserving the original streams. Each cell has its own L'Ecuyer-CMRG stream, with one substream per replicate. The production seed is 637201. Projection directions use seed 764301 and horizontal jitter uses seed 781903.

## Optional simulation from scratch

~~~sh
Rscript --vanilla R/simulate.R --pilot
Rscript --vanilla R/simulate.R
~~~

The pilot uses 48 samples per setting and seed 481706. The full command fits 105,000 samples and solves 510,000 applicable constrained problems. The commands write to `runs/pilot/` and `runs/full/` respectively. Append one analysis number to limit the output. The shared fit stage computes scores and full likelihoods once per sample. Only analysis 04 requires a C compiler compatible with `R CMD SHLIB` for the [profile derivatives](derivatives.c).

The default is four workers on Unix-like systems and one on Windows. Set `GEV_WORKERS` to adjust the Unix worker count. Repeating a command resumes saved work in batches of 500 samples. Use a fresh `GEV_RUN_DIR` after changing the simulation code. An invalid fit or sample replay mismatch stops the batch for review. If a profile exceeds the full maximum, the driver checks the likelihood sums and refines the full fit as needed. A revised fit triggers a check of every applicable profile and an update to the shared fit and LAN remainder. This occurred once, at ID 102419. Run all four analyses together to include this cross-check.

## Reading the results

Every reported proportion has denominator 5,000. The pointwise Monte Carlo ranges use the normal approximation $p\pm 1.96\sqrt{p(1-p)/5000}$ at the nominal probability. They describe sampling variability for one proportion. Results from the same simulated sample can be dependent.

The [full fitting rule](../01_mle_normality/README.md#numerical-notes) and [constrained fitting rule](../04_profile_likelihood/README.md#numerical-notes) select numerically verified local solutions. The likelihood uses a log scale internally. Reported estimates, scores and information use the original scale. The bundled results come from the completed studies. The integrated driver was tested on all 21 pilot settings. Floating-point details and device fonts may differ across platforms.
