# Turn the saved results of the simulation scripts into LaTeX tables with the layout of the paper.
# Run from the root of the repository after the experiment scripts: Rscript paper_tables.R
# Reads results/raw and writes results/paper_*.tex. Tables with missing scenarios are skipped.

# As in the experiment scripts. The raw files have the number of replicates in their name.
n_replicates = as.integer(Sys.getenv('N_REPLICATES', '500'))
# Coverage below this value excludes a method from being highlighted for a short interval.
MIN_COVERAGE = 0.85

METHOD_NAMES = c(isvb='I-SVB', mf='MF', zz.hdi='ZZ (hdi)', zz.ldpe='ZZ (LDPE)', zz.rldpe='ZZ (RLDPE)',
                 jm='JM', oracle='Oracle', vb.mean='Using VB Mean',
                 gsvb.1='G-SVB-1', gsvb.4='G-SVB-4', lsvb.1='L-SVB-1', lsvb.4='L-SVB-4')

read_metric = function(replicates, metric){
  # Matrix of one metric, with one row per replicate and one column per method.
  return(as.matrix(do.call(rbind, lapply(replicates, function(r) r[[metric]]))))
}

format_entries = function(values, scale=1, bold=rep(FALSE, ncol(values))){
  # 'mean $\pm$ standard deviation' for every column of `values`, after division by `scale`. `bold` marks
  # the columns to highlight.
  entries = sprintf('%.3f $\\pm$ %.3f', colMeans(values)/scale, apply(values, 2, sd)/scale)
  return(ifelse(bold, paste0('\\textbf{', entries, '}'), entries))
}

is_smallest = function(means, eligible){
  # TRUE for the eligible methods whose mean equals the smallest one to three decimals.
  if(!any(eligible)){return(eligible)}
  return(eligible & round(means, 3) == min(round(means[eligible], 3)))
}

scenario_rows = function(file, name, description, highlight){
  # LaTeX rows for one scenario. `description` holds the lines printed below the label `name`, which
  # can be NA.
  replicates = readRDS(file)
  multi = 'l2' %in% names(replicates[[1]])
  coverage = colMeans(read_metric(replicates, 'hit'))
  error = read_metric(replicates, if(multi) 'l2' else 'mae')
  size = read_metric(replicates, if(multi) 'volume' else 'length')
  time = read_metric(replicates, 'time')
  methods = names(coverage)

  # Volumes are relative to the oracle, or to I-SVB if the oracle has volume 0.
  scale = 1
  if(multi){
    scale = mean(size[,'oracle'])
    if(scale == 0){scale = mean(size[,'isvb'])}
  }
  # The oracle is not a valid method, so it is never highlighted.
  valid = highlight & methods != 'oracle'
  bold_error = is_smallest(colMeans(error), valid)
  bold_size = is_smallest(colMeans(size)/scale, valid & coverage > MIN_COVERAGE)

  # Anything after an underscore only tells the raw files of variants of a scenario apart.
  first_column = if(is.na(name)) description else c(paste0('$(', sub('_.*', '', name), ')$'), description)
  n_rows = max(length(methods), length(first_column))
  first_column = c(first_column, rep('', n_rows - length(first_column)))
  cells = cbind(METHOD_NAMES[methods], sprintf('%.3f', coverage), format_entries(error, bold=bold_error),
                format_entries(size, scale, bold_size), format_entries(time))
  cells = rbind(cells, matrix('', nrow=n_rows - length(methods), ncol=ncol(cells)))
  return(paste0(apply(cbind(first_column, cells), 1, paste, collapse=' & '), '\\\\'))
}

write_table = function(output, prefix, scenarios, header, replicates=n_replicates, highlight=TRUE){
  # Write one table.
  #
  # Args:
  #   output:     name of the .tex file
  #   prefix:     start of the names of the raw files
  #   scenarios:  list with the description of every scenario, named as in the raw files. A list
  #               without names stands for a single scenario that has no label.
  #   header:     column names
  #   replicates: number of replicates in the names of the raw files
  #   highlight:  whether to print the smallest error and size in bold
  labels = if(is.null(names(scenarios))) NA else names(scenarios)
  files = paste0('results/raw/', prefix, ifelse(is.na(labels), '', labels), '_', replicates, '.rds')
  if(!all(file.exists(files))){
    cat('Skipped', output, 'because of missing files:', files[!file.exists(files)], '\n')
    return(invisible(NULL))
  }
  rows = lapply(seq_along(scenarios), function(i){
    scenario_rows(files[i], labels[i], scenarios[[i]], highlight)
  })
  body = rows[[1]]
  for(r in rows[-1]){body = c(body, '\\hline', r)}
  writeLines(c('\\begin{tabular}{r|r|cccc}', '\\toprule', paste0(paste(header, collapse=' & '), '\\\\'), '\\hline',
               body, '\\bottomrule', '\\end{tabular}'), output)
}

header_1d = c('Scenario $(n, p, s_0, \\beta_1^0, \\beta_j^0, \\rho, \\sigma^2)$', 'Method', 'Cov.', 'MAE', 'Length', 'Time')
header_kd = c('Scenario $(n, p, k, s_0, \\beta^0_j, \\rho)$', 'Method', 'Cov.', '$L_2-$error', 'Rel. Volume', 'Time')

write_table('results/paper_table1.tex', 'table1_', list(
  i = '$(100, 1000, 3, \\log n, \\log n, 0, 1)$',
  ii = '$(100, 1000, 3, \\log n, \\log n, 0.5, 16)$',
  iii = c('$(400, 1500, 32, \\mathcal{N}(0, 1), \\mathcal{N}(0, 1),$', '$0.25, 1)$'),
  iv = '$(200, 800, 10, \\log n, \\log n, 0.9, 1)$',
  v = '$(200, 1000, 5, 0, 0.5, 0.5, 1)$',
  vi = c('$(500, 1000, 10, \\mathcal{U}(-1, 1),$', '$\\mathcal{U}(-1, 1), 0.5, 1)$')), header_1d)

write_table('results/paper_table2.tex', 'table2_', list(
  i = c('$(200, 400, 2, 10, \\log n, 0)$', '$\\beta^0_{1:2} = (\\log n, \\log n)$'),
  ii = c('$(200, 400, 2, 10, \\log n, 0.5)$', '$\\beta^0_{1:2} = (\\log n, \\log n)$'),
  iii = c('$(400, 800, 4, 10, \\log n, 0.5)$', '$\\beta^0_{1:4} = (\\log n, \\dots, \\log n)$'),
  iv = c('$(400, 800, 4, 10, \\log n, 0.25)$', '$\\beta^0_{1:4} = (0, 0, \\log n, \\log n)$'),
  v = c('$(400, 1000, 6, 12, \\log n, 0.5)$', '$\\beta^0_{1:6} = (\\log n, \\dots, \\log n)$'),
  vi = c('$(400, 1000, 6, 12, \\mathcal{U}(-5, 5), 0.9)$', '$\\beta^0_{1:6} = (0, \\dots, 0)$')), header_kd)

write_table('results/paper_supplement_1.tex', 'supplement_', list(
  vii = '$(200, 800, 3, \\log n, \\log n, 0, 1)$',
  viii = '$(200, 800, 10, \\log n, \\log n, 0, 1)$',
  ix = '$(400, 1500, 32, \\mathcal{N}(0, 1), \\mathcal{N}(0, 1), 0, 1)$',
  x = '$(100, 1000, 3, \\log n, \\log n, 0.5, 1)$',
  xi = '$(200, 800, 3, \\log n, \\log n, 0.5, 1)$'), header_1d)

write_table('results/paper_supplement_2.tex', 'supplement_', list(
  xii = '$(100, 1000, 3, \\log n, \\log n, 0, 16)$',
  xiii = '$(200, 1000, 5, 0, \\log n, 0, 1)$',
  xiv = '$(200, 1000, 10, 1, \\log n, 0, 1)$',
  xv = '$(500, 1000, 10, \\mathcal{U}(-5, 5), \\mathcal{U}(-5, 5), 0, 1)$',
  xvi = '$(200, 1000, 10, 1, \\log n, 0.5, 1)$'), header_1d)

write_table('results/paper_priors.tex', 'priors_', list(
  i = '$(100, 1000, 3, \\log n, \\log n, 0, 1)$',
  ii = '$(100, 1000, 3, 2\\log n, 2\\log n, 0, 1)$',
  iii = '$(200, 800, 3, \\log n, \\log n, 0.5, 1)$',
  iv = '$(200, 800, 3, 2\\log n, 2\\log n, 0.5, 1)$',
  v = '$(200, 800, 3, (\\log n)^2, (\\log n)^2, 0.5, 1)$',
  vi = '$(200, 800, 10, 2\\log n, 2\\log n, 0, 1)$'), header_1d, highlight=FALSE)

# Scenario (v) with 10 active features, where the variational fit often fails. See experiment_priors.R.
write_table('results/paper_priors_s10.tex', 'priors_', list(
  v_s10 = '$(200, 800, 10, 2\\log n, 2\\log n, 0.5, 1)$',
  v_s10_strong = '$(200, 800, 10, (\\log n)^2, (\\log n)^2, 0.5, 1)$'), header_1d, highlight=FALSE)

write_table('results/paper_vb_mean.tex', 'vb_mean', list('$(100, 200, 10, \\log n, \\log n, 0, 1)$'), header_1d,
            replicates=1000, highlight=FALSE)

riboflavin_rows = function(files, name, description){
  # LaTeX rows for one riboflavin scenario, which has one raw file per column of interest. Means and
  # standard deviations are computed for each column and then averaged over the columns. Datasets where a
  # method has no interval are left out, see estimate_stats in SVB.R.
  replicates = lapply(files, readRDS)
  average = function(metric, summary){
    colMeans(do.call(rbind, lapply(replicates, function(r) apply(read_metric(r, metric), 2, summary, na.rm=TRUE))))
  }
  coverage = average('hit', mean)
  methods = names(coverage)
  valid = methods != 'oracle'
  entries = function(metric, eligible){
    means = average(metric, mean)
    text = sprintf('%.3f $\\pm$ %.3f', means, average(metric, sd))
    return(ifelse(is_smallest(means, eligible), paste0('\\textbf{', text, '}'), text))
  }
  first_column = c(paste0('{\\texttt riboflavin} $(', name, ')$'), description, rep('', length(methods) - 2))
  cells = cbind(first_column, METHOD_NAMES[methods], sprintf('%.3f', coverage), entries('mae', valid),
                entries('length', valid & coverage > MIN_COVERAGE), entries('time', rep(FALSE, length(methods))))
  return(paste0(apply(cells, 1, paste, collapse=' & '), '\\\\'))
}

# As in riboflavin_experiment.R.
n_columns = as.integer(Sys.getenv('N_COLUMNS', '100'))
n_replicates_riboflavin = as.integer(Sys.getenv('N_REPLICATES', '100'))
riboflavin_files = lapply(c(i='i', ii='ii'), function(name){
  list.files('results/raw', paste0('^riboflavin_', name, '_[0-9]+_', n_replicates_riboflavin, '\\.rds$'), full.names=TRUE)
})
if(all(lengths(riboflavin_files) == n_columns)){
  writeLines(c('\\begin{tabular}{r|r|cccc}', '\\toprule',
               'Scenario $(n, p, s_0, \\beta_j^0, \\beta_k^0)$ & Method & Cov. & MAE & Length & Time\\\\', '\\hline',
               riboflavin_rows(riboflavin_files$i, 'i', '$(71, 4088, 5, \\log n, \\log n)$'), '\\hline',
               riboflavin_rows(riboflavin_files$ii, 'ii', '$(71, 4088, 5, 0, \\log n)$'),
               '\\bottomrule', '\\end{tabular}'), 'results/paper_riboflavin.tex')
}else{
  cat('Skipped results/paper_riboflavin.tex because of missing columns:', lengths(riboflavin_files), 'found\n')
}
