# Multi-dimensional simulations with autoregressive correlation, Table 2 of the paper.
# Run from the root of the repository, for example: CORES=4 Rscript experiment_k.R
source('SVB.R')
library(kableExtra)

# Number of cores to use, 1 unless the environment variable CORES is set.
CORES = as.integer(Sys.getenv('CORES', '1'))
# Number of simulated datasets per scenario. Try a small number first.
n_replicates = as.integer(Sys.getenv('N_REPLICATES', '500'))
# Replicate i of every scenario uses random seed SEED + i.
SEED = 1

# Scenarios, named as in the paper. beta_0_1 is the value of the k coefficients of interest and signal_size
# that of the other active coefficients. NA draws them uniformly from (-5, 5).
param_list = list(
  i = list(n = 200, p = 400, k = 2, s0 = 10, beta_0_1 = log(200), signal_size = log(200),
       feature_correlation = 0),
  ii = list(n = 200, p = 400, k = 2, s0 = 10, beta_0_1 = log(200), signal_size = log(200),
       feature_correlation = 0.5),
  iii = list(n = 400, p = 800, k = 4, s0 = 10, beta_0_1 = log(400), signal_size = log(400),
       feature_correlation = 0.5),
  iv = list(n = 400, p = 800, k = 4, s0 = 10, beta_0_1 = c(0, 0, log(400), log(400)), signal_size = log(400),
       feature_correlation = 0.25),
  v = list(n = 400, p = 1000, k = 6, s0 = 12, beta_0_1 = log(400), signal_size = log(400),
       feature_correlation = 0.5),
  vi = list(n = 400, p = 1000, k = 6, s0 = 12, beta_0_1 = 0, signal_size = NA,
       feature_correlation = 0.9))

fits = list(isvb = isvb.fit,
            mf = mf.fit,
            jm = jm.fit,
            oracle = oracle.fit)

# The metrics of every dataset are saved in results/raw, and a scenario that is already there is not
# rerun. Delete its file to run it again.
results = lapply(names(param_list), function(name){
  par = param_list[[name]]
  estimate_stats(n=par$n, p=par$p, s0=par$s0,
                 beta_0_1=par$beta_0_1,
                 signal_size=par$signal_size,
                 signal_scheme='uniform',
                 feature_correlation=par$feature_correlation,
                 AR=TRUE,
                 k=par$k,
                 fits=fits,
                 n_replicates=n_replicates,
                 mc.cores=CORES,
                 seed=SEED,
                 save_to=paste0('results/raw/table2_', name, '_', n_replicates, '.rds'))
})
names(results) = names(param_list)

# k=2 selects the multi-dimensional metrics, for any k > 1.
formatted_results = lapply(results, function(res) format_results(res, methods=names(fits), k=2))
formatted_results = do.call(rbind, formatted_results)
colnames(formatted_results) = c('Method', 'Cov.', 'L2', 'Volume', 'Time')
res_tex = kable(formatted_results, format = 'latex', booktabs = TRUE,
                align = 'rcccc', row.names=TRUE,
                linesep = c(rep('', length(fits) - 1), '\\hline'))
writeLines(as.character(res_tex), 'results/experiment_k_results.tex')
