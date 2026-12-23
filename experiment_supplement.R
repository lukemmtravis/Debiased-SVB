# Additional one-dimensional simulations, scenarios (vii) to (xvi) in the supplement.
# Run from the root of the repository, for example: CORES=4 Rscript experiment_supplement.R
source('SVB.R')
library(kableExtra)

# Number of cores to use, 1 unless the environment variable CORES is set.
CORES = as.integer(Sys.getenv('CORES', '1'))
# Number of simulated datasets per scenario. Try a small number first.
n_replicates = as.integer(Sys.getenv('N_REPLICATES', '500'))
# Replicate i of every scenario uses random seed SEED + i.
SEED = 1

# Scenarios, named as in the paper. beta_0_1 is the coefficient of interest and signal_size the value of the
# other active coefficients. NA draws them at random according to signal_scheme.
param_list = list(
  vii = list(n = 200, p = 800, s0 = 3, beta_0_1 = log(200), signal_size = log(200), signal_scheme = NA,
       feature_correlation = 0, noise_var = 1),
  viii = list(n = 200, p = 800, s0 = 10, beta_0_1 = log(200), signal_size = log(200), signal_scheme = NA,
       feature_correlation = 0, noise_var = 1),
  ix = list(n = 400, p = 1500, s0 = 32, beta_0_1 = NA, signal_size = NA, signal_scheme = 'normal',
       feature_correlation = 0, noise_var = 1),
  x = list(n = 100, p = 1000, s0 = 3, beta_0_1 = log(100), signal_size = log(100), signal_scheme = NA,
       feature_correlation = 0.5, noise_var = 1),
  xi = list(n = 200, p = 800, s0 = 3, beta_0_1 = log(200), signal_size = log(200), signal_scheme = NA,
       feature_correlation = 0.5, noise_var = 1),
  xii = list(n = 100, p = 1000, s0 = 3, beta_0_1 = log(100), signal_size = log(100), signal_scheme = NA,
       feature_correlation = 0, noise_var = 16),
  xiii = list(n = 200, p = 1000, s0 = 5, beta_0_1 = 0, signal_size = log(200), signal_scheme = NA,
       feature_correlation = 0, noise_var = 1),
  xiv = list(n = 200, p = 1000, s0 = 10, beta_0_1 = 1, signal_size = log(200), signal_scheme = NA,
       feature_correlation = 0, noise_var = 1),
  xv = list(n = 500, p = 1000, s0 = 10, beta_0_1 = NA, signal_size = NA, signal_scheme = 'uniform',
       feature_correlation = 0, noise_var = 1),
  xvi = list(n = 200, p = 1000, s0 = 10, beta_0_1 = 1, signal_size = log(200), signal_scheme = NA,
       feature_correlation = 0.5, noise_var = 1))

fits = list(isvb = isvb.fit,
            mf = mf.fit,
            zz.hdi = zz.hdi.fit,
            zz.ldpe = zz.ldpe.fit,
            zz.rldpe = zz.rldpe.fit,
            jm = jm.fit)

# The metrics of every dataset are saved in results/raw, and a scenario that is already there is not
# rerun. Delete its file to run it again.
results = lapply(names(param_list), function(name){
  par = param_list[[name]]
  estimate_stats(n=par$n, p=par$p, s0=par$s0,
                 beta_0_1=par$beta_0_1,
                 signal_size=par$signal_size,
                 signal_scheme=par$signal_scheme,
                 feature_correlation=par$feature_correlation,
                 noise_var=par$noise_var,
                 fits=fits,
                 n_replicates=n_replicates,
                 mc.cores=CORES,
                 seed=SEED,
                 save_to=paste0('results/raw/supplement_', name, '_', n_replicates, '.rds'))
})
names(results) = names(param_list)

formatted_results = lapply(results, function(res) format_results(res, methods=names(fits)))
formatted_results = do.call(rbind, formatted_results)
colnames(formatted_results) = c('Method', 'Cov.', 'MAE', 'Length', 'Time')
res_tex = kable(formatted_results, format = 'latex', booktabs = TRUE,
                align = 'rcccc', row.names=TRUE,
                linesep = c(rep('', length(fits) - 1), '\\hline'))
writeLines(as.character(res_tex), 'results/experiment_supplement_results.tex')
