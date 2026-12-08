<img src="./inst/figures/Fig_MR2plus.png" alt="MR2plus" width="100%">

# MR2plus: Multi-response Mendelian randomisation with linkage disequilibrium and sample-overlap correction

This R-package (version **0.1.0**) extends multi-response Mendelian randomisation ([Zuber et al., 2023](https://doi.org/10.1016/j.ajhg.2023.06.005), [**MR<sup>2</sup>**](https://github.com/lb664/MR2)), a two-sample summary-level MR methodology designed for multiple outcomes. **MR2plus** keeps the sparse Bayesian Gaussian copula regression framework of **MR<sup>2</sup>** to detect the direct effects of the exposures while estimating the residual correlation between the outcomes, *i.e.*, the correlation that is not explained by the exposures, and vice versa, and adds two optional corrections that are not available in **MR<sup>2</sup>**:

<ul>
    <li> <b>Linkage disequilibrium (LD) between the instrumental variables (IVs)</b>, through an LD correlation matrix supplied by the user (<code>LD_matrix</code>) or, alternatively, through the rsIDs of the IVs (<code>snp_ids</code>) and a 1000 Genomes super-population (<code>LD_pop</code>), in which case the LD matrix is downloaded automatically from 1000 Genomes.</li>
    <li> <b>Sample overlap between the genome-wide association studies of all traits</b>, i.e., the exposure-exposure (X-X), exposure-outcome (X-Y) and outcome-outcome (Y-Y) overlap (<a href="https://doi.org/10.1002/gepi.21998">Burgess et al., 2016</a>), through the covariances of the estimation errors of all traits (<code>gencov</code>).</li>
</ul>

Without these arguments the analysis is the same as in **MR<sup>2</sup>**. An intercept can also be added to capture directional pleiotropy.

Two posterior quantities are used throughout. The **marginal posterior inclusion probability (mPIP)** of an exposure-response pair is the posterior probability that the exposure has a direct effect on the response, and the **posterior edge inclusion probability (PEIP)** of a pair of responses is the posterior probability that they are conditionally dependent.

## Relationship with MR<sup>2</sup>

**MR2plus** is a separate package, developed as an extension of [**MR<sup>2</sup>**](https://github.com/lb664/MR2), with the same function names (`MR2()`, `PostProc()`, `BMM_EM()` and `FDR_BMM()`). If both packages are installed, load only one of them in a session or use the package prefix, *e.g.*, `MR2plus::MR2()`.

## Installation

1.  Install the [**pak**](https://pak.r-lib.org/) package from **CRAN**. Invoke R and then type

    ```r
    install.packages("pak")
    ```

2.  Install the **MR2plus** package from GitHub by typing

    ```r
    pak::pak("lb664/MR2plus")
    ```

3.  Finally, load the **MR2plus** package

    ```r
    library("MR2plus")
    ```

## Installation notes

A C++ compiler is needed to install **MR2plus** from GitHub: [Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows, the Xcode command line tools on macOS (`xcode-select --install`) and `g++` on Linux. Without a compiler, `MR2()` falls back to the pure-R sampler, with the same target distribution but slower.

## LD, sample overlap and intercept

**LD (`LD_matrix`, `snp_ids`, `LD_pop`).** Supply the nIV x nIV LD correlation matrix of the IVs, preferably computed in a reference panel that matches the ancestry of the GWAS, or the rsIDs of the IVs (`snp_ids`) and the 1000 Genomes super-population (`LD_pop`, `"EUR"` by default) to download it. The summary statistics are then pre-whitened before the analysis. If the IVs were clumped or pruned, the LD matrix is close to the identity and the correction has practically no effect.

```r
MR2_output <- MR2(betaHat_Y, betaHat_X, EVgamma = c(2, 2), niter = 7500, burnin = 2500, thin = 5, monitor = 500,
                  LD_matrix = LD_matrix)
```

**Sample overlap (`gencov`).** Supply `gencov` whenever the summary statistics of any two traits, exposures or outcomes, come from GWAS that share participants. It is an nIV-long list of (p + q) x (p + q) matrices, or the equivalent (p + q) x (p + q) x nIV array, with the traits in the order `c(colnames(betaHat_X), colnames(betaHat_Y))`, *i.e.*, exposures first. Element (a, b) of the matrix of IV i is the covariance between the estimation errors of the effects of IV i on traits a and b. A common way to build it is to use the cross-trait intercept of LD Score Regression, `I[a, b]`, and the standard errors `se[i, a]` of the estimates, on the same scale as the summary statistics:

```r
gencov <- array(0, dim = c(p + q, p + q, nIV))
for (a in 1:(p + q)) for (b in 1:(p + q)) if (a != b) gencov[a, b, ] <- I[a, b] * se[, a] * se[, b]
MR2_output <- MR2(betaHat_Y, betaHat_X, EVgamma = c(2, 2), niter = 7500, burnin = 2500, thin = 5, monitor = 500,
                  gencov = gencov)
```

The two corrections are used together by supplying both arguments. The algorithm banner reports which corrections are applied, and `MR2_output$opt$correctionPar` records them.

**Intercept (directional pleiotropy).** Add a column of ones to `betaHat_X`. The intercept is treated as one more exposure, and its mPIP is the posterior probability of directional pleiotropy for each response:

```r
betaHat_X_int <- cbind(betaHat_X, Intercept = 1)
MR2_output <- MR2(betaHat_Y, betaHat_X_int, EVgamma = c(2, 2), niter = 7500, burnin = 2500, thin = 5, monitor = 500)
PostProc(MR2_output, betaHat_Y, betaHat_X_int)$gammaPost["Intercept", ]   # mPIP of the intercept, one per response
```

The intercept depends on the coding of the alleles, so orient the IVs before the analysis. When `gencov` is supplied, add a row and a column of zeros for the intercept in every matrix, at its position in the trait order, since the column of ones has no estimation error.

## Examples

The examples below use four small simulated data sets included in the package, with 100 IVs, 10 exposures (X1 to X10) and 3 responses (Y1 to Y3) in z-score units. The only true direct effect is X1 on Y1, and a pleiotropic effect shared by the three responses makes them correlated.

- `example_LD`: LD between the IVs (four blocks of 10, 40, 20 and 30 IVs, correlation 0.8 between consecutive IVs).
- `example_overlap`: sample overlap (correlation 0.8 between the exposures, 0.4 between the responses and 0.1 between an exposure and a response).
- `example_LD_overlap`: LD (correlation 0.5 between consecutive IVs) and the same sample overlap.
- `example_LD_overlap_intercept`: as `example_LD_overlap`, plus an intercept (average pleiotropic effect 0.6 on Y1).

Each data set is a list with `betaHat_Y`, `betaHat_X`, the `LD_matrix` and/or `gencov` that correct it, and the true effects `theta` (see `?example_data` and `data-raw/simulate_examples.R`). Each run below has 50,000 iterations and takes about one minute.

```r
fit  <- function(d, ...) MR2(d$betaHat_Y, d$betaHat_X, EVgamma = c(1, 1), niter = 50000, burnin = 15000, thin = 5, monitor = 5000, ...)
post <- function(out, d) round(PostProc(out, d$betaHat_Y, d$betaHat_X)$gammaPost, 2)   # mPIP of each exposure-response pair
```

**Example 1: Linkage disequilibrium (LD).**

```r
data(example_LD)
post(fit(example_LD), example_LD)                                    # without the correction
post(fit(example_LD, LD_matrix = example_LD$LD_matrix), example_LD)  # with LD_matrix
```

- **Without the correction:** X1 on Y1 is detected (mPIP 1.00), but X3 is also falsely detected for the three responses (mPIP 0.96, 0.88 and 0.77 for Y1, Y2 and Y3).
- **With `LD_matrix`:** only X1 on Y1 is detected (mPIP 0.88), all the other pairs have an mPIP below 0.05.

**Example 2: Sample overlap.**

```r
data(example_overlap)
post(fit(example_overlap), example_overlap)                                   # without the correction
post(fit(example_overlap, gencov = example_overlap$gencov), example_overlap)  # with gencov
```

- **Without the correction:** X1 on Y1 is detected (mPIP 1.00), but X6 on Y1 is also falsely detected (mPIP 0.76).
- **With `gencov`:** only X1 on Y1 is detected (mPIP 1.00), all the other pairs have an mPIP below 0.05.

**Example 3: LD and sample overlap.**

```r
data(example_LD_overlap)
d <- example_LD_overlap
post(fit(d), d)                                               # without the corrections
post(fit(d, LD_matrix = d$LD_matrix, gencov = d$gencov), d)   # with both
```

- **Without the corrections:** X1 on Y1 is detected (mPIP 1.00), but X3 on Y1 is also falsely detected (mPIP 0.94).
- **With both:** only X1 on Y1 is detected (mPIP 1.00), all the other pairs have an mPIP below 0.05.

**Example 4: LD, sample overlap and intercept.** The intercept is the column `Intercept` of `betaHat_X`.

```r
data(example_LD_overlap_intercept)
d <- example_LD_overlap_intercept
post(fit(d), d)                                               # without the corrections
post(fit(d, LD_matrix = d$LD_matrix, gencov = d$gencov), d)   # with all three
```

- **Without the corrections:** X1 on Y1 and the intercept of Y1 are detected (mPIP 1.00), but X3 on Y1 is also falsely detected (mPIP 0.84).
- **With all three:** only X1 on Y1 and the intercept of Y1 are detected (mPIP 1.00), all the other pairs have an mPIP below 0.05.

## References

- Zuber V, Lewin A, Levin MG, Haglund A, Ben-Aicha S, Emanueli C, Damrauer S,
  Burgess S, Gill D, Bottolo L. Multi-response Mendelian randomization:
  Identification of shared and distinct exposures for multimorbidity and
  multiple related disease outcomes. *Am J Hum Genet*. 2023; 110(7):1177–1199.
  <https://doi.org/10.1016/j.ajhg.2023.06.005>
- Burgess S, Davies NM, Thompson SG. Bias due to participant overlap in
  two-sample Mendelian randomization. *Genet Epidemiol*. 2016; 40(7):597–608.
  <https://doi.org/10.1002/gepi.21998>

## Issues

To report an issue, please use the **MR2plus** issue tracker at [BugReports](https://github.com/lb664/MR2plus/issues)

## License and authors

This software uses the GPL v2 license, see [License](https://github.com/lb664/MR2plus/blob/main/LICENSE). Authors and copyright are provided in [Description](https://github.com/lb664/MR2plus/blob/main/DESCRIPTION)
