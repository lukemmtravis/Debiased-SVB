## Debiased SVB ##
This repo contains functions to fit the methods explored in our paper.

* If one has not used the `sparsevb` package before, install it using the following command `install.packages('external_packages/sparsevb_0.1.0.tar.gz', repos = NULL, type="source")`.

* The main bulk of the functions are in `SVB.R`, and can be fitted to an $n \times p$ matrix $X$ accompanied by an $n-$ vector Y. For example,

  * `isvb.fit(X,Y)` returns an estimate for $\beta_1$, associated 95% confidence interval and fit time.
  * `isvb.fit(X,Y, k=2)` returns an estimate for $\beta_{1:2}$, associated covariance matrix for a 2-dimensional credible interval and fit time.

  * `zz.hdi.fit(X,Y)`, `zz.ldpe.fit(X,Y)` and `zz.rldpe.fit(X,Y)` fit three versions of the debiased lasso of Zhang and Zhang (2014): the `hdi` package with its default settings, and the authors' LDPE and restricted LDPE.
  * `jm.fit(X,Y)` fits the method of Javanmard and Montanari (2014), using their code in `external_packages/lasso_inference.r` with an accurate square-root lasso solver.

* The comparison with `zz.hdi.fit` needs the `hdi` package, `install.packages('hdi')`.

* `example.R` contains an example of how to make simulated data and fit various methods to it.

* The scripts below produce the simulation tables. Run them from the root of the repository, for example `CORES=4 Rscript experiment.R`. The environment variable `N_REPLICATES` sets the number of simulated datasets. The noise level is estimated in every simulation. Each script sets its random seeds, saves the metrics of every dataset in `results/raw`, and writes a LaTeX table to `results`.

  * `experiment.R`: one-dimensional simulations, Table 1 of the paper.
  * `experiment_k.R`: multi-dimensional simulations with autoregressive correlation, Table 2 of the paper.
  * `experiment_supplement.R`: additional one-dimensional scenarios (vii) to (xvi) in the supplement.
  * `experiment_priors.R`: comparison of the priors on g in the supplement.
  * `mean_v_sample.R`: table and figure in the supplement on replacing the nuisance samples by their posterior mean.
  * `riboflavin_experiment.R`: simulated responses with the riboflavin covariates in the supplement. `N_COLUMNS` sets the number of columns that take turns as the column of interest.

* `paper_tables.R` turns the results in `results/raw` into LaTeX tables with the layout of the paper, `results/paper_*.tex`. Run it after the scripts above.

* `set_plots.R` draws the 2-dimensional credible regions in the paper and the three related figures in the supplement.

* `set_plots_sandbox.R` and `visualisation.R` draw further figures that are not in the paper. `visualisation.R` needs `SASGibbsSampler.cpp`, which is not in this repository.


