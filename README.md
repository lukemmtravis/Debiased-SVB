# Debiased spike-and-slab variational Bayes

Code and data for our paper on inference for low-dimensional parameters in high-dimensional linear regression with variational Bayes. It contains our method I-SVB, the methods we compare it with, and scripts that produce the simulation tables and figures.

## Installation

The code was last run with R 4.3.3. It needs these packages from CRAN:

```r
install.packages(c('ggplot2', 'glmnet', 'latex2exp', 'tidyverse', 'VGAM', 'mvtnorm', 'truncnorm',
                   'Matrix', 'hdi', 'kableExtra', 'selectiveInference', 'Rcpp', 'RcppArmadillo', 'RcppEnsmallen'))
```

It also needs version 0.1.0 of `sparsevb`, which is in this repository:

```r
install.packages('external_packages/sparsevb_0.1.0.tar.gz', repos = NULL, type = 'source')
```

With recent versions of `RcppEnsmallen` this may fail because the package asks for C++11. In that case unpack the archive, delete the line `CXX_STD = CXX11` from `src/Makevars` (and `src/Makevars.win` on Windows) and the line `SystemRequirements: C++11` from `DESCRIPTION`, and install the unpacked folder. Please do not use a later version of `sparsevb`, because its algorithm differs.

## Quick start

Run everything from the root of the repository. `example.R` simulates data and fits two of the methods.

```r
source('SVB.R')
dat = make_data(n = 100, p = 200, s0 = 10, beta_0_1 = log(100), signal_size = log(100))
isvb.fit(dat$X, dat$Y)          # estimate and 95% credible interval for the first coefficient
isvb.fit(dat$X, dat$Y, k = 2)   # estimate and covariance matrix for the first two coefficients
```

The methods assume that the data are scaled to have noise variance 1. If the noise level is unknown, divide `X` and `Y` by `estimate.sigma(X, Y)` first, as the simulations do. The methods of Zhang and Zhang estimate it themselves.

## Reproducing the results

The experiment scripts can be run in any order. Each one sets its random seeds, saves the metrics of every simulated dataset in `results/raw`, and writes a LaTeX table to `results`. Results do not depend on the number of cores, apart from computing times. A scenario with a file in `results/raw` is loaded instead of rerun, so delete the file to run it again.

| Order | Script | Produces | Time on 4 cores |
|---|---|---|---|
| 1 | `experiment.R` | Table 1, one-dimensional simulations | 2 hours |
| 1 | `experiment_k.R` | Table 2, multi-dimensional simulations with autoregressive correlation | 1.3 hours |
| 1 | `experiment_supplement.R` | supplement, scenarios (vii) to (xvi) | 2.3 hours |
| 1 | `experiment_priors.R` | supplement, comparison of the priors on the coefficient of interest | 1.2 hours |
| 1 | `mean_v_sample.R` | supplement, table and figure on replacing the nuisance samples by their mean | 3 minutes |
| 1 | `riboflavin_experiment.R` | supplement, simulated responses with the riboflavin covariates | 16 hours |
| 2 | `paper_tables.R` | `results/paper_*.tex`, the tables above in the layout of the paper | seconds |
| any | `set_plots.R` | the figure with credible regions in the paper and the three related figures in the supplement | 1 minute |

For example, `CORES=4 Rscript experiment.R`. These environment variables change the settings:

* `CORES`: number of cores, 1 by default.
* `N_REPLICATES`: number of simulated datasets per scenario. The defaults are those of the paper: 500, or 1000 for `mean_v_sample.R`. For `riboflavin_experiment.R` the default is 100 per column. Use a small number for a quick test.
* `N_COLUMNS`: for `riboflavin_experiment.R`, the number of columns that take turns as the column of interest, 100 by default.

## Files

* `SVB.R`: all functions, to simulate data, fit the methods, evaluate them and run experiments. Each function is documented where it is defined.
  * `isvb.fit`: our method. `gsvb.fit` and `lsvb.fit` are the versions with a Gaussian and a Laplace prior.
  * `mf.fit`: standard mean-field variational Bayes.
  * `zz.hdi.fit`, `zz.ldpe.fit`, `zz.rldpe.fit`: the debiased lasso of Zhang and Zhang (2014), with the `hdi` package, and with the LDPE and the restricted LDPE of the authors.
  * `jm.fit`: the debiased lasso of Javanmard and Montanari (2014).
  * `oracle.fit`: least squares on the true support, as a benchmark.
  * `sample_fits`, `estimate_stats`: apply a list of methods to one simulated dataset, and average over many.
* `external_packages/`
  * `lasso_inference.r`: code of Javanmard and Montanari, adapted to one or a few coefficients and with an accurate solver for the square-root lasso.
  * `sparsevb_0.1.0.tar.gz`: variational Bayes for sparse regression, used by I-SVB and mean-field variational Bayes.
  * `sparsevb2_0.1.0.tar.gz`: a variant of `sparsevb` with a slab only on the first coefficient. The scripts do not use it.
* `data/`
  * `DATA_DICTIONARY.md`: the meaning and format of every variable in the two data files.
  * `riboflavin.csv`: the riboflavin data of Bühlmann, Kalisch and Meier (2014), with one column for each of the 71 observations. The first row is the log riboflavin production rate and the others are the log expression levels of 4088 genes.
  * `riboflavin_normalized.csv`: the expression levels, one row per observation, with every gene centred and scaled to variance 1. The experiment uses this file.
* `results/`: tables and figures written by the scripts, and in `results/raw` the metrics of every simulated dataset.
* `LT_ISNPS_2024.pdf`: presentation about the method.
* `LICENSE`: the text of the GNU General Public License, version 3.

## Licence

Our code is released under the GNU General Public License, version 3 (see `LICENSE`). The two `sparsevb` packages are under version 3 or later of the same licence. `external_packages/lasso_inference.r` is based on code written by Hamid Javadi, Adel Javanmard, Andrea Montanari and Sven Schmit, and the riboflavin data come from Bühlmann, Kalisch and Meier (2014). Our licence does not cover their original work.
