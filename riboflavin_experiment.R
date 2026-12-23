# Simulated responses with the riboflavin covariates, in the supplement.
# Run from the root of the repository, for example: CORES=4 Rscript riboflavin_experiment.R
source('SVB.R')
library(kableExtra)

# Number of cores to use, 1 unless the environment variable CORES is set.
CORES = as.integer(Sys.getenv('CORES', '1'))
# Number of simulated datasets per column. Try a small number first.
n_replicates = as.integer(Sys.getenv('N_REPLICATES', '100'))
# Number of randomly chosen columns that take turns as the column of interest.
N_COLUMNS = as.integer(Sys.getenv('N_COLUMNS', '100'))
# Replicate i for every column uses random seed SEED + i.
SEED = 1

n = 71
p = 4088
set.seed(SEED)
columns = sample(1:p, N_COLUMNS)

# The two scenarios differ in the coefficient of interest.
scenarios = list(i = log(n), ii = 0)

# Prior scale used by I-SVB for this design.
lambda_hat = sqrt(n*log(p)/6)

fits = list(isvb = function(X, Y, k) isvb.fit(X, Y, lambda=lambda_hat, k=k),
            mf = mf.fit,
            zz.hdi = zz.hdi.fit,
            zz.ldpe = zz.ldpe.fit,
            zz.rldpe = zz.rldpe.fit,
            jm = jm.fit,
            oracle = oracle.fit)

# The metrics of every dataset are saved in results/raw, and a column that is already there is not
# rerun. Delete its file to run it again.
for(name in names(scenarios)){
  results = lapply(columns, function(index){
    estimate_stats(n=n, p=p, s0=5,
                   beta_0_1=scenarios[[name]],
                   signal_size=log(n),
                   dataset='riboflavin',
                   index=index,
                   fits=fits,
                   n_replicates=n_replicates,
                   mc.cores=CORES,
                   seed=SEED,
                   save_to=paste0('results/raw/riboflavin_', name, '_', index, '_', n_replicates, '.rds'))
  })
  formatted_results = format_riboflavin_results(results, methods=names(fits), k=1)
  colnames(formatted_results) = c('Method', 'Cov.', 'MAE', 'Length', 'Time')
  res_tex = kable(formatted_results, format = 'latex', booktabs = TRUE,
                  align = 'rcccc', row.names=TRUE,
                  linesep = c(rep('', length(fits) - 1), '\\hline'))
  writeLines(as.character(res_tex), paste0('results/riboflavin_experiment_', name, '.tex'))
}
