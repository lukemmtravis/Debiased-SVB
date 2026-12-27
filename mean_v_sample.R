# Effect of replacing the samples of beta_{-1} by their VB posterior mean: table and figure in the supplement.
# Run from the root of the repository, for example: CORES=4 Rscript mean_v_sample.R
source('SVB.R')
library(kableExtra)

# Number of cores to use, 1 unless the environment variable CORES is set.
CORES = as.integer(Sys.getenv('CORES', '1'))
# Number of simulated datasets for the table. Try a small number first.
n_replicates = as.integer(Sys.getenv('N_REPLICATES', '1000'))
# Replicate i uses random seed SEED + i.
SEED = 1

n = 100
p = 200
s0 = 10

fits = list(isvb = isvb.fit,
            vb.mean = function(X, Y, k) isvb.fit(X, Y, k=k, randomize=FALSE))

results = estimate_stats(n=n, p=p, s0=s0, beta_0_1=log(n), signal_size=log(n),
                         fits=fits, n_replicates=n_replicates, mc.cores=CORES, seed=SEED,
                         save_to=paste0('results/raw/vb_mean_', n_replicates, '.rds'))
formatted_results = format_results(results, methods=names(fits))
colnames(formatted_results) = c('Method', 'Cov.', 'MAE', 'Length', 'Time')
res_tex = kable(formatted_results, format = 'latex', booktabs = TRUE, align = 'rcccc')
writeLines(as.character(res_tex), 'results/mean_v_sample_results.tex')

# Figure: both versions of the posterior of beta_1 on one dataset, with many posterior samples.
n_samples = 100000
set.seed(SEED)
dat = make_data(n, p, s0, beta_0_1=log(n), signal_size=log(n))
set.seed(SEED)
original = isvb.fit(dat$X, dat$Y, n_samples=n_samples)$samples
set.seed(SEED)
using_mean = isvb.fit(dat$X, dat$Y, n_samples=n_samples, randomize=FALSE)$samples
plot_dat = data.frame(beta_1 = c(original, using_mean),
                      Sample = rep(c('Original', 'Using Mean'), each=n_samples))

ggplot(plot_dat, aes(x = beta_1, fill = Sample)) +
  geom_histogram(aes(y = after_stat(density)), position='identity', alpha=0.5, bins=50) +
  scale_fill_discrete(name = 'Method') +
  xlab(TeX(r'($\beta_1$)')) +
  ylab('Density')
ggsave('results/using_vb_mean.pdf', width = 8, height = 5, units='in')
