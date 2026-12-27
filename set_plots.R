# Two-dimensional credible regions and their covariance structure: one figure in the paper and three in
# the supplement. Run from the root of the repository: Rscript set_plots.R
source('SVB.R')

SEED = 1
n = 200
p = 400
k = 2
s0 = 10
signal = 5
correlations = c(0, 0.5, 0.95)

make_regions = function(rho, AR){
  # Generate one dataset with feature correlation rho and compute the curves to plot.
  #
  # Args:
  #   rho: correlation parameter
  #   AR:  TRUE for autoregressive correlation, FALSE for equal correlation between all features
  # Returns: list with
  #   regions:    boundary of the 95% region of each method
  #   centers:    estimate of each method
  #   covariance: ellipses, centred at 0, of the covariance of beta, beta^* and the debiasing quantity
  #               under I-SVB, and of the covariance of the oracle
  set.seed(SEED)
  dat = make_data(n, p, s0, beta_0_1=signal, signal_size=signal, k=k, feature_correlation=rho, AR=AR)
  sigma_hat = estimate.sigma(dat$X, dat$Y)
  X = dat$X/sigma_hat
  Y = dat$Y/sigma_hat

  fits = list('JM' = jm.fit(X, Y, k=k),
              'I-SVB' = isvb.fit(X, Y, k=k),
              'MF' = mf.fit(X, Y, k=k),
              'Oracle' = oracle.fit(X, Y, S0=which(dat$beta_0 != 0), k=k))
  regions = do.call(rbind, lapply(names(fits), function(name) compute_level_sets(fit=fits[[name]], name=name)))
  centers = data.frame(beta1 = sapply(fits, function(fit) fit$beta_hat[1]),
                       beta2 = sapply(fits, function(fit) fit$beta_hat[2]),
                       Method = names(fits))

  covariances = list('beta' = fits[['I-SVB']]$cov_hat,
                     'beta_star' = fits[['I-SVB']]$cov_hat_beta_star,
                     'oracle' = fits[['Oracle']]$cov_hat,
                     'debiasing' = fits[['I-SVB']]$cov_hat_nuisance)
  covariance = do.call(rbind, lapply(names(covariances), function(name){
    compute_level_sets(cent=c(0, 0), mat=covariances[[name]], name=name)
  }))
  covariance$Method = factor(covariance$Method, levels=names(covariances))
  return(lapply(list(regions=regions, centers=centers, covariance=covariance),
                function(df) cbind(df, rho=rho)))
}

plot_figures = function(AR, regions_file, covariance_file){
  # Save the figure of the regions and that of the covariance structure, with one panel for each value
  # in `correlations`. AR is as in make_regions, and the other arguments are the file names.
  results = lapply(correlations, make_regions, AR=AR)
  combine = function(part) do.call(rbind, lapply(results, function(res) res[[part]]))
  truth = data.frame(beta1=signal, beta2=signal, Method='Truth')

  ggplot(combine('regions'), aes(x=beta1, y=beta2, color=Method)) +
    geom_path() +
    geom_point(data=combine('centers'), shape='cross', size=4) +
    geom_point(data=truth) +
    facet_wrap(~rho, nrow=1, scales='free') +
    theme(legend.position = 'bottom') +
    xlab(TeX(r'($\beta_1$)')) +
    ylab(TeX(r'($\beta_2$)'))
  ggsave(regions_file, units='in', width=10, height=5)

  ggplot(combine('covariance'), aes(x=beta1, y=beta2, color=Method)) +
    geom_path() +
    facet_wrap(~rho, nrow=1) +
    theme(legend.position = 'bottom', panel.spacing.x = unit(6, 'mm')) +
    scale_color_discrete(name='Covariance Matrix',
                         labels=c(TeX(r'($\beta$)'), TeX(r'($\beta^*$)'), 'Oracle', 'Debiasing Quantity')) +
    xlab(TeX(r'($\beta_1$)')) +
    ylab(TeX(r'($\beta_2$)'))
  ggsave(covariance_file, units='in', width=10, height=5)
}

plot_figures(AR=TRUE, 'results/AR_credible_regions.pdf', 'results/cov_structure_AR.pdf')
plot_figures(AR=FALSE, 'results/full_corr_credible_regions.pdf', 'results/cov_structure_full_corr.pdf')
