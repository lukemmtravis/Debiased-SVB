library(ggplot2)
library(glmnet)
library(latex2exp)
library(tidyverse)
library(VGAM)
library(mvtnorm)
library(truncnorm)
library(parallel)

library(sparsevb)
source('external_packages/lasso_inference.r')

# By default glmnet stops its path of penalties once 99.9% of the variance is explained. With strong
# signals and correlated columns that is before the penalty that cross-validation should choose.
glmnet.control(fdev=0, devmax=1)

#### Data Generation Functions ####

make_Sigma = function(p, rho, block_size=NA, AR=FALSE){
	# Covariance matrix of the features.
	#
	# Args:
	#   p:          number of features
	#   rho:        correlation parameter
	#   block_size: with AR = FALSE, size of the blocks of features that have pairwise correlation rho.
	#               Features in different blocks are independent. NA means a single block of size p.
	#   AR:         TRUE gives autoregressive correlation, rho^|i - j| between features i and j
	# Returns: p x p matrix
	if(!AR){
		if(is.na(block_size)){
      block_size = p
    }
	  if(p %% block_size != 0){
	      stop('Block size does not divide p')
	    }
	  B = matrix(rho, nrow = block_size, ncol = block_size)
	  diag(B) = rep(1,block_size)
	    
	  Sigma = matrix(0, nrow = p, ncol = p)
	  for(block_num in 1:(p/block_size) ){
	    start_ix = (block_num - 1)*block_size + 1
	    end_ix = block_num*block_size
	    Sigma[start_ix:end_ix, start_ix:end_ix] = B
	  }
  	return(Sigma)	
	}else{
		Sigma = matrix(nrow=p, ncol=p)
		for(i in c(1:p)){
			for(j in c(1:p)){
				Sigma[i, j] = rho**abs(i - j)
			}
		}
		return(Sigma)
	}
}

sample_block_correlated_inputs = function(n, p, rho, block_size=NA, AR=FALSE){
	# Sample n rows from N(0, Sigma), with Sigma = make_Sigma(p, rho, block_size, AR).
	# Returns: n x p matrix
    Sigma = make_Sigma(p, rho, block_size, AR)
    U = chol(Sigma)
    normal_sample = matrix(rnorm(n*p), nrow = n, ncol = p)
    X = normal_sample%*%U
    return(X)
}

empirical_covariance = function(samples){
	# Covariance matrix of the rows of `samples`, with divisor n.
  n = dim(samples)[1]
  p = dim(samples)[2]
  mean_samples = apply(samples, 2, mean)
  demeaned_samples = t(apply(samples, 1, function(v) v - mean_samples))
  sigma_hat = matrix(apply(apply(demeaned_samples, 1, function(v) v %*% t(v)), 1, mean), nrow=p)
  return(sigma_hat)
}

make_beta = function(p, s0, k = 1, beta_0_1 = NA, signal_size = NA, signal_scheme='normal', randomized_coords=TRUE){
	# Generate the true coefficient vector beta_0.
	#
	# Args:
	#   p, s0:             number of features and of non-zero coefficients
	#   k:                 number of coefficients of interest, which are the first k and count towards s0
	#   beta_0_1:          value(s) of the first k coefficients. NA treats them like the other active ones.
	#   signal_size:       value of the active coefficients. NA draws them according to signal_scheme.
	#   signal_scheme:     'normal' for N(0, 1), 'uniform' for U(-5, 5), 'uniform_1' for U(-1, 1), or
	#                      'very_weak' for five coefficients of 0.01 and the rest log(p)/s0
	#   randomized_coords: TRUE places the remaining s0 - k active coefficients at random, FALSE uses the
	#                      first s0 positions
	# Returns: vector of length p
    beta_0 = rep(0,p)
    if(randomized_coords){
    	S_0 = c(1:k, sample(c((k+1):p), s0-k))	
    }else{
    	S_0 = c(1:s0)
    }
    if(is.na(signal_size)){
    	if(signal_scheme == 'normal'){
    		beta_0[S_0] = rnorm(s0)  
			}else if(signal_scheme=='uniform'){
				beta_0[S_0] = runif(s0, -5, 5)
			}else if(signal_scheme=='uniform_1'){
				beta_0[S_0] = runif(s0, -1, 1)
			}else if(signal_scheme=='very_weak'){
				if(s0 < 10){
					stop('For very_weak signal_scheme, s0 must be larger than 10')
				}
				weak_indices = S_0[1:5]
				strong_indices = S_0[6:s0]
				beta_0[weak_indices] = 0.01
				beta_0[strong_indices] = log(p)/s0 
				return(beta_0)
			}else{
				stop('signal_scheme, must be one in {normal, uniform, uniform_1, very_weak}.')
			}
    }else{
      beta_0[S_0] = signal_size
    }
    if(any(!is.na(beta_0_1))){
    	beta_0[1:k] = beta_0_1
    }
    return(beta_0)
}

make_X = function(n, p, 
				feature_correlation = 0, block_size = NA, rescale_first_column = FALSE, AR = FALSE){
	# Generate the n x p design matrix with N(0, Sigma) rows. See make_Sigma for the correlation
	# arguments. feature_correlation = NA gives independent features, and rescale_first_column = TRUE
	# scales the first column to have Euclidean norm 1.
	if(is.na(feature_correlation)){
      X = matrix(rnorm(n*p), nrow = n, ncol = p)  
      if(rescale_first_column){
        X[,1] = X[,1]/sqrt(sum(X[,1]*X[,1]))
      }
    }else{
      X = sample_block_correlated_inputs(n, p, rho = feature_correlation, block_size = block_size, AR = AR)
      if(rescale_first_column){
        X[,1] = X[,1]/sqrt(sum(X[,1]*X[,1]))
      }
    }
    return(X)
}

make_data = function(n, p, s0, noise_var=1, noise = 'gaussian',
					 beta_0_1 = NA, signal_size = NA, signal_scheme = 'normal',
					 feature_correlation = 0, block_size = NA, rescale_first_column = FALSE, AR = FALSE,
					 k = 1, dataset = 'generated', index=1, randomized_coords=TRUE){
	# Generate one dataset from Y = X beta_0 + noise.
	#
	# Args:
	#   n, p, s0:  number of observations, features and non-zero coefficients
	#   noise_var: variance of the noise
	#   noise:     noise distribution, one of 'gaussian', 'laplace' or 'uniform'
	#   dataset:   'generated' simulates X. 'riboflavin' uses the normalised riboflavin covariates and
	#              ignores n, p and the correlation arguments. There the first s0 columns are active,
	#              after column `index` has been moved to the front.
	#   Other arguments as in make_beta and make_X.
	# Returns: list with Y, X and beta_0

	# make design
	if(dataset=='generated'){
		X = make_X(n, p, feature_correlation=feature_correlation, block_size=block_size,
										 rescale_first_column=FALSE, AR=AR)	
		beta_0 = make_beta(p, s0, k, beta_0_1=beta_0_1, signal_size=signal_size, signal_scheme=signal_scheme, randomized_coords=randomized_coords)
	}else if(dataset=='riboflavin'){
		X = as.matrix(read.csv('data/riboflavin_normalized.csv'))
		n = dim(X)[1]
		p = dim(X)[2]
		# reorder columns so that index is first.
		X = X[,c(index, c(1:p)[-index])]
		beta_0 = rep(0,p)
    if(is.na(signal_size)){
    	if(signal_scheme == 'normal'){
    		beta_0[1:s0] = rnorm(s0)  
			}else if(signal_scheme=='uniform'){
				beta_0[1:s0] = runif(s0, -5, 5)
			}else{
				stop('signal_scheme, must be one in {normal, uniform}.')
			}
    }else{
      beta_0[1:s0] = signal_size
    }
    if(!is.na(beta_0_1)){
    	beta_0[1:k] = beta_0_1
    }
	}else{
		stop('dataset must be one of `generated` or `riboflavin`.')
	}

	# make eps
	if(noise == 'gaussian'){
      eps = rnorm(n, sd = sqrt(noise_var))  
    }else if(noise == 'laplace'){
      eps = rlaplace(n, scale=sqrt(noise_var/2))
    }else if(noise == 'uniform'){
      eps = runif(n, min=-sqrt(3*noise_var), max=sqrt(3*noise_var))
    }else{
    	stop('noise must be in {gaussian, laplace, uniform}.')
    }

  # make Y
  Y = X%*%beta_0 + eps

  return(list(Y=Y, X=X, beta_0=beta_0)) 
}

#### Methods ####

# Every method below takes
#   X: n x p design matrix, with the k columns of interest first
#   Y: response vector of length n, scaled so that the noise variance is 1 unless stated otherwise
#   k: number of coefficients of interest
# and returns a list with
#   beta_hat: estimate of the first k coefficients
#   CI:       95% interval for beta_1 (k = 1 only)
#   cov_hat:  k x k covariance matrix that defines the 95% ellipsoid around beta_hat (k > 1 only)
#   fit_time: computing time in seconds
# The variational methods also take
#   n_samples: number of samples from the variational posterior
#   lambda:    rate of the Laplace slab of the model selection prior. NA uses the default of sparsevb.

sample_from_VB_posterior = function(n, mu, sigma, gamma){
	# Draw n samples from the variational posterior, under which the coordinates are independent and
	# coordinate i is N(mu[i], sigma[i]^2) with probability gamma[i] and 0 otherwise.
	# Returns: matrix with n rows and length(mu) columns
	p = length(mu)
	samples = sapply(c(1:p), function(i) (runif(n) <= gamma[i])*rnorm(n,
	                                                                  mean = mu[i],
	                                                                  sd = sigma[i]))
	return(samples)
}

isvb.fit = function(X, Y, n_samples = 1000, lambda = NA, k = 1, randomize = TRUE){
	# I-SVB, our method with an improper uniform prior on the coefficients of interest.
	#
	# randomize = FALSE (k = 1 only) replaces the samples of the other coefficients by their
	# variational posterior mean.
	# The returned list also contains, for k = 1, the posterior samples of beta_1 (`samples`) and, for
	# k > 1, the two parts of the posterior covariance: that of beta^* (`cov_hat_beta_star`) and that of
	# the debiasing quantity (`cov_hat_nuisance`).
	t_1 = Sys.time()
	n = dim(X)[1]
	p = dim(X)[2]
	if(k == 1){
		# Treat k == 1 case separately because here we will use quantiles for cred interval
		X1 = X[,1]
    X1_norm_sq = sum(X1 * X1)
    H = X1 %*% t(X1) / X1_norm_sq
		#and the projection matrix onto span(X1)^perp
		I_minus_H = diag(rep(1,n)) - H

		#make the matrix P, consisting of basis vectors of span(X1)^perp
		svd_temp = svd(I_minus_H)
		U = svd_temp$u[,1:(n-1)]
		P = t(U)

		#make W_check and Y_check
		W_check = P %*% I_minus_H %*% X[,2:p]
		Y_check = P %*% I_minus_H %*% Y
		#apply svb package to the check model. Note can specify lambda via prior_scale arg
		if(is.na(lambda)){
			vbL_W<-svb.fit(W_check,Y_check,tol = 10e-5, max_iter = 10^4, family ="linear")  
		}else{
			vbL_W<-svb.fit(W_check,Y_check,tol = 10e-5, max_iter = 10^4, family ="linear",
		               	   lambda = lambda)
		}
		mu_hat = vbL_W$mu
	    sigmas_hat = abs(vbL_W$sigma)
		gammas_hat = vbL_W$gamma
		#sample from the variational posterior of beta_{-1}
		beta_minus_1_samples = sample_from_VB_posterior(n_samples,
		                                                mu = mu_hat,
		                                                sigma = sigmas_hat,
		                                                gamma = gammas_hat)
		if(!randomize){
			beta_minus_1_samples = matrix(mu_hat*gammas_hat, nrow=n_samples, ncol=p-1, byrow=TRUE)
		}
		
		
		#compute gammas (from DY paper, so call them gamma_prime)
		gamma_prime = apply(X[,2:p], 2, function(x) sum(X1*x)/X1_norm_sq)
		#diffs is a temporary variable which we subtract from beta_1^* to get beta_1
		diffs = beta_minus_1_samples %*% gamma_prime
		
		# improper specific part
		posterior_means_beta_1 = rep(1/X1_norm_sq * t(X1) %*% Y, n_samples) - diffs
	    posterior_V_beta_1 = 1/X1_norm_sq
	    posterior_samples_beta_1 = rnorm(n_samples, posterior_means_beta_1, 
	    								sd=sqrt(posterior_V_beta_1))
	    # end improper specific part

	    beta_hat = mean(posterior_samples_beta_1)
	    credible_interval = quantile(posterior_samples_beta_1, probs = c(0.025, 0.975))
	    t_2 = Sys.time()
	    return(list(beta_hat=beta_hat,
	    			CI=as.numeric(credible_interval),
	    			samples=posterior_samples_beta_1,
	    			fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))	
	}else{
		A_k = X[,1:k]
  	L = chol(t(A_k)%*% A_k)
  	H = A_k %*% solve(t(A_k)%*%A_k, t(A_k))
		I_minus_H = diag(rep(1,n)) - H
		#make the matrix P, consisting of basis vectors of span(X1)^perp
		svd_temp = svd(I_minus_H)
		U = svd_temp$u[,1:(n-k)]
		P = t(U)
		W_check = P %*% I_minus_H %*% X[,(k+1):p]
		Y_check = P %*% I_minus_H %*% Y
		#apply svb package to the check model. Note can specify lambda via prior_scale arg
		if(is.na(lambda)){
		  vbL_W<-svb.fit(W_check,Y_check,tol = 10e-5, max_iter = 10^4, family ="linear")  
		}else{
		  vbL_W<-svb.fit(W_check,Y_check,tol = 10e-5, max_iter = 10^4, family ="linear",
		                 lambda = lambda)
		}
		#extract relevant params from the fit
		mu_hat = vbL_W$mu
		sigmas_hat = abs(vbL_W$sigma)
		gammas_hat = vbL_W$gamma
		beta_minus_k_samples = sample_from_VB_posterior(n_samples,
		                                                mu = mu_hat,
		                                                sigma = sigmas_hat,
		                                                gamma = gammas_hat)
		
		
		Gamma_mat = solve(t(A_k)%*%A_k, t(A_k)) %*% X[,(k+1):p]
		
		diffs = beta_minus_k_samples %*% t(Gamma_mat)

		# Improper specific part
		Sigma_p = solve(t(A_k) %*% A_k, diag(k))  
		Mu_p = Sigma_p %*% t(A_k) %*% Y
		beta_star_k_samples = rmvnorm(n_samples, mean = Mu_p, sigma = Sigma_p)
		beta_k_samples = beta_star_k_samples - diffs
		# Improper specific part end

		beta_hat = apply(beta_k_samples, 2, mean)
		cov_hat = empirical_covariance(beta_k_samples)
		cov_hat_beta_star = Sigma_p 
		cov_hat_diffs = Gamma_mat %*% diag(sigmas_hat**2 * gammas_hat**2) %*% t(Gamma_mat)

		t_2 = Sys.time()
		return(list(beta_hat=beta_hat,
					cov_hat=cov_hat,
					cov_hat_beta_star = cov_hat_beta_star,
					cov_hat_nuisance = cov_hat_diffs,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
	}
	
}

isvb.qr.fit = function(X, Y, n_samples = 1000, lambda = NA, k = 1){
	# I-SVB for k = 1, with the projection matrix P computed from a Householder reflection instead of a
	# singular value decomposition.
  t_1 = Sys.time()
  n = dim(X)[1]
  p = dim(X)[2]
  if(k == 1){
    # Treat k == 1 case separately because here we will use quantiles for cred interval
    X1 = X[,1]
    X1_norm_sq = sum(X1 * X1)
    H = X1 %*% t(X1) / X1_norm_sq
    #and the projection matrix onto span(X1)^perp
    I_minus_H = diag(rep(1,n)) - H
    
    w = X1 + sign(X1[1]) * sqrt(X1_norm_sq)*c(1, rep(0, n-1))
    Q = diag(n) - 2 * (w %*% t(w))/sum(w*w)
    
    P = t(Q[,2:n])
    
    #make W_check and Y_check
    W_check = P %*% I_minus_H %*% X[,2:p]
    Y_check = P %*% I_minus_H %*% Y
    #apply svb package to the check model. Note can specify lambda via prior_scale arg
    if(is.na(lambda)){
      vbL_W<-svb.fit(W_check,Y_check,tol = 10e-5, max_iter = 10^4, family ="linear")  
    }else{
      vbL_W<-svb.fit(W_check,Y_check,tol = 10e-5, max_iter = 10^4, family ="linear",
                     lambda = lambda)
    }
    mu_hat = vbL_W$mu
    sigmas_hat = abs(vbL_W$sigma)
    gammas_hat = vbL_W$gamma
    #sample from the variational posterior of beta_{-1}
    beta_minus_1_samples = sample_from_VB_posterior(n_samples,
                                                    mu = mu_hat,
                                                    sigma = sigmas_hat,
                                                    gamma = gammas_hat)
    
    
    #compute gammas (from DY paper, so call them gamma_prime)
    gamma_prime = apply(X[,2:p], 2, function(x) sum(X1*x)/X1_norm_sq)
    #diffs is a temporary variable which we subtract from beta_1^* to get beta_1
    diffs = beta_minus_1_samples %*% gamma_prime
    
    # improper specific part
    posterior_means_beta_1 = rep(1/X1_norm_sq * t(X1) %*% Y, n_samples) - diffs
    posterior_V_beta_1 = 1/X1_norm_sq
    posterior_samples_beta_1 = rnorm(n_samples, posterior_means_beta_1, 
                                     sd=sqrt(posterior_V_beta_1))
    # end improper specific part
    
    beta_hat = mean(posterior_samples_beta_1)
    credible_interval = quantile(posterior_samples_beta_1, probs = c(0.025, 0.975))
    t_2 = Sys.time()
    return(list(beta_hat=beta_hat,
                CI=as.numeric(credible_interval),
                fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))	
  }else{
    stop('Only implemented for k = 1')
  } 
}

lsvb.fit = function(X, Y, n_samples = 1000, lambda = NA, prior_sd=1/sqrt(2), k = 1){
	# L-SVB, our method with a Laplace prior on beta_1. The rate of the prior is 1/prior_sd, so its
	# standard deviation is sqrt(2)*prior_sd.
	if(k != 1){
		stop('LSVB Method only implemented for k = 1 at present.')
	}
	n = dim(X)[1]
	p = dim(X)[2]
	t_1 = Sys.time()
	X1 = X[,1]
    X1_norm_sq = sum(X1 * X1)
    H = X1 %*% t(X1) / X1_norm_sq
	#and the projection matrix onto span(X1)^perp
	I_minus_H = diag(rep(1,n)) - H

	#make the matrix P, consisting of basis vectors of span(X1)^perp
	svd_temp = svd(I_minus_H)
	U = svd_temp$u[,1:(n-1)]
	P = t(U)

	#make W_check and Y_check
	W_check = P %*% I_minus_H %*% X[,2:p]
	Y_check = P %*% I_minus_H %*% Y
	#apply svb package to the check model. Note can specify lambda via prior_scale arg
	if(is.na(lambda)){
		vbL_W<-svb.fit(W_check,Y_check,tol = 10e-5, max_iter = 10^4, family ="linear")  
	}else{
		vbL_W<-svb.fit(W_check,Y_check,tol = 10e-5, max_iter = 10^4, family ="linear",
	               	   lambda = lambda)
	}
	mu_hat = vbL_W$mu
    sigmas_hat = abs(vbL_W$sigma)
	gammas_hat = vbL_W$gamma
	#sample from the variational posterior of beta_{-1}
	beta_minus_1_samples = sample_from_VB_posterior(n_samples,
	                                                mu = mu_hat,
	                                                sigma = sigmas_hat,
	                                                gamma = gammas_hat)
	
	
	#compute gammas (from DY paper, so call them gamma_prime)
	gamma_prime = apply(X[,2:p], 2, function(x) sum(X1*x)/X1_norm_sq)
	#diffs is a temporary variable which we subtract from beta_1^* to get beta_1
	diffs = beta_minus_1_samples %*% gamma_prime

	# laplace specific part
	tau = 1/prior_sd
	X1_norm = sqrt(sum(X1*X1))
	# Compute parameters for truncated normal distributions
	mu_plus = (sum(X1 * Y) + tau)/X1_norm_sq
	mu_minus = (sum(X1 * Y) - tau)/X1_norm_sq
	V = 1/X1_norm_sq
	# Compute weights, note lower.tail=FALSE gives Phi tilde, lower.tail=TRUE gives Phi
	w1 = exp(tau* sum(X1*Y)/X1_norm_sq) * pnorm(mu_plus/sqrt(V), lower.tail = FALSE)
	w2 = exp(-tau* sum(X1*Y)/X1_norm_sq) * pnorm(mu_minus/sqrt(V), lower.tail = TRUE)

	d1_samples = rtruncnorm(n_samples, a=-Inf, b=0, mean=mu_plus, sd=sqrt(V))
	d2_samples = rtruncnorm(n_samples, a=0, b=Inf , mean=mu_minus,sd=sqrt(V))

	prob_1 = w1/(w1+w2)
	mask = (runif(n_samples) <= prob_1)*1
	posterior_samples_beta_1_star = mask*d1_samples + (1-mask)*d2_samples
	posterior_samples_beta_1 = posterior_samples_beta_1_star - diffs
	# end laplace specific part
    beta_hat = mean(posterior_samples_beta_1)
    credible_interval = quantile(posterior_samples_beta_1, probs = c(0.025, 0.975))
    t_2 = Sys.time()
    return(list(beta_hat=beta_hat,
    			CI=as.numeric(credible_interval),
    			fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
}

gsvb.fit = function(X, Y, n_samples = 1000, lambda = NA, prior_sd = 1, k = 1){
	# G-SVB, our method with a N(0, prior_sd^2) prior on beta_1.
	if(k != 1){
		stop('GSVB Method only implemented for k = 1 at present.')
	}
	n = dim(X)[1]
	p = dim(X)[2]
	t_1 = Sys.time()
	X1 = X[,1]
    X1_norm_sq = sum(X1 * X1)
    H = X1 %*% t(X1) / X1_norm_sq
	#and the projection matrix onto span(X1)^perp
	I_minus_H = diag(rep(1,n)) - H

	#make the matrix P, consisting of basis vectors of span(X1)^perp
	svd_temp = svd(I_minus_H)
	U = svd_temp$u[,1:(n-1)]
	P = t(U)

	#make W_check and Y_check
	W_check = P %*% I_minus_H %*% X[,2:p]
	Y_check = P %*% I_minus_H %*% Y
	#apply svb package to the check model. Note can specify lambda via prior_scale arg
	if(is.na(lambda)){
		vbL_W<-svb.fit(W_check,Y_check,tol = 10e-5, max_iter = 10^4, family ="linear")  
	}else{
		vbL_W<-svb.fit(W_check,Y_check,tol = 10e-5, max_iter = 10^4, family ="linear",
	               	   lambda = lambda)
	}
	mu_hat = vbL_W$mu
    sigmas_hat = abs(vbL_W$sigma)
	gammas_hat = vbL_W$gamma
	#sample from the variational posterior of beta_{-1}
	beta_minus_1_samples = sample_from_VB_posterior(n_samples,
	                                                mu = mu_hat,
	                                                sigma = sigmas_hat,
	                                                gamma = gammas_hat)
	
	
	#compute gammas (from DY paper, so call them gamma_prime)
	gamma_prime = apply(X[,2:p], 2, function(x) sum(X1*x)/X1_norm_sq)
	#diffs is a temporary variable which we subtract from beta_1^* to get beta_1
	diffs = beta_minus_1_samples %*% gamma_prime
	
	# gaussian specific part
	posterior_means_beta_1 = rep(prior_sd^2/(1+prior_sd^2*X1_norm_sq) * t(X1) %*% Y, n_samples) - diffs
    posterior_V_beta_1 = prior_sd^2/(1+X1_norm_sq*prior_sd^2)
    posterior_samples_beta_1 = rnorm(n_samples, posterior_means_beta_1, 
    								sd=sqrt(posterior_V_beta_1))
    # end gaussian specific part

    beta_hat = mean(posterior_samples_beta_1)
    credible_interval = quantile(posterior_samples_beta_1, probs = c(0.025, 0.975))
    t_2 = Sys.time()
    return(list(beta_hat=beta_hat,
    			CI=as.numeric(credible_interval),
    			fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
}

mf.fit = function(X, Y, n_samples = 1000, lambda = NA, k = 1){
	# Mean-field variational Bayes for the model selection prior on all coefficients, with sparsevb.
	# The interval or ellipsoid uses the slab of the variational posterior and ignores the spike.
	n = dim(X)[1]
	p = dim(X)[2]
	t_1 = Sys.time()   
	if(k == 1){
		if(is.na(lambda)){
			vbL<-sparsevb::svb.fit(X,Y,tol = 10e-5, max_iter = 10^4, family ="linear")  
		}else{
			vbL<- sparsevb::svb.fit(X,Y,tol = 10e-5, max_iter = 10^4, family ="linear",
		                         lambda = lambda)
		}

		#extract relevant params from the fit
		mu_hat = vbL$mu
		sigmas_hat = abs(vbL$sigma)
		gammas_hat = vbL$gamma

		beta_hat = mu_hat[1]*gammas_hat[1]
		credible_interval = beta_hat + c(qnorm(0.025, mean = 0, sd = sigmas_hat[1]),
		                                        qnorm(0.975, mean = 0, sd = sigmas_hat[1]))
	    t_2 = Sys.time()
	    return(list(beta_hat=beta_hat,
	    			CI=as.numeric(credible_interval),
	    			fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
    }else{
    	if(is.na(lambda)){
        	vbL<-sparsevb::svb.fit(X,Y,tol = 10e-5, max_iter = 10^4, family ="linear")  
      	}else{
        	vbL<- sparsevb::svb.fit(X,Y,tol = 10e-5, max_iter = 10^4, family ="linear",
                                 lambda = lambda)
      	}
		#extract relevant params from the fit
		mu_hat = vbL$mu
		sigmas_hat = abs(vbL$sigma)
		gammas_hat = vbL$gamma

		vb_posterior_mean = mu_hat[1:k]
		vb_posterior_var = diag(sigmas_hat[1:k]**2)
		vb_posterior_inc = gammas_hat[1:k]

		beta_hat = vb_posterior_mean*vb_posterior_inc
		cov_hat = vb_posterior_var
		t_2 = Sys.time()
		return(list(beta_hat=beta_hat,
					cov_hat=cov_hat,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
	}
}

estimate.sigma = function(X, Y){
	# Estimate the noise standard deviation by ||Y - X beta||/sqrt(n - s - 1), where beta is the
	# cross-validated lasso with an intercept and s its number of non-zero coefficients.
	# We take the penalty with the smallest cross-validation error (lambda.min) among those that
	# select at most n/2 columns, because the estimate is unstable when s is close to n.
	n = dim(X)[1]
	Y = as.numeric(Y)
	cv_fit = cv.glmnet(X, Y, lambda.min.ratio=0.001)
	allowed = which(cv_fit$nzero <= n/2)
	lambda = cv_fit$lambda[allowed[which.min(cv_fit$cvm[allowed])]]
	residuals = Y - predict(cv_fit, X, s=lambda)
	s_hat = cv_fit$nzero[cv_fit$lambda == lambda]
	return(as.numeric(sqrt(sum(residuals^2)/(n - s_hat - 1))))
}

scaled.lasso.lse = function(X, Y){
	# Scaled lasso followed by least squares on the selected columns, which Zhang & Zhang (2014)
	# use for the initial estimate of beta and of the noise level.
	#
	# Args:
	#   X: n x p design matrix
	#   Y: response vector of length n
	# Returns: list with
	#   beta:  estimate of the whole parameter (length p)
	#   sigma: estimate of the noise standard deviation, using n - |selected columns| degrees of freedom
	n = dim(X)[1]
	p = dim(X)[2]
	Y = as.numeric(Y)
	col_scale = sqrt(colSums(X^2)/n)
	X_std = sweep(X, 2, col_scale, '/')
	lambda_0 = sqrt(2*log(p)/n)

	# The scaled lasso is the fixed point of beta = lasso(lambda_0*sigma), sigma = ||Y - X beta||/sqrt(n).
	path = glmnet(X_std, Y, intercept=FALSE, standardize=FALSE, thresh=1e-9)
	sigma = sqrt(mean(Y^2))
	converged = FALSE
	for(iter in c(1:200)){
		beta = as.numeric(coef(path, s=lambda_0*sigma, exact=TRUE, x=X_std, y=Y,
		                       intercept=FALSE, standardize=FALSE, thresh=1e-9))[-1]
		sigma_new = sqrt(mean((Y - X_std %*% beta)^2))
		converged = abs(sigma_new - sigma) <= 1e-5*sigma_new
		sigma = sigma_new
		if(converged) break
	}
	if(!converged) warning('Scaled lasso did not converge.')

	S = which(beta != 0)
	if(length(S) > 0 && length(S) < n){
		refit = lm.fit(X_std[,S,drop=FALSE], Y)
		beta[S] = ifelse(is.na(refit$coefficients), 0, refit$coefficients)
		sigma = sqrt(sum(refit$residuals^2)/(n - refit$rank))
	}
	return(list(beta=beta/col_scale, sigma=sigma))
}

zz.score.vector = function(x_1, X_minus_1, eta_star, kappa_0 = 0.25, kappa_1 = 0.5){
	# Compute the score vector z_1 with the penalty selection algorithm of Zhang & Zhang (2014),
	# Section 2.3: z_1 is the residual of a lasso regression of x_1 on X_minus_1.
	#
	# Args:
	#   x_1:       the column of interest
	#   X_minus_1: the other columns, standardised to have norm sqrt(n)
	#   eta_star:  target bound for the bias factor, sqrt(2 log p) in their paper
	#   kappa_0:   allowed relative increase of the noise factor (1/4 in their simulations)
	#   kappa_1:   relaxation of the bias bound, used only if no penalty attains it
	# Returns: the score vector z_1 (length n)
	path = glmnet(X_minus_1, x_1, intercept=FALSE, standardize=FALSE,
	              nlambda=200, lambda.min.ratio=0.005, thresh=1e-9)
	Z = x_1 - as.matrix(X_minus_1 %*% path$beta)
	z_norms = sqrt(colSums(Z^2))
	bias_factor = apply(abs(crossprod(X_minus_1, Z)), 2, max)/z_norms
	noise_factor = z_norms/abs(colSums(Z*x_1))

	# Step 1: largest penalty whose bias factor meets the bound. Penalties are in decreasing order.
	if(all(bias_factor > eta_star)){
		eta_star = (1 + kappa_1)*min(bias_factor)
	}
	first = which(bias_factor <= eta_star)[1]
	# Step 2: smallest penalty that inflates the noise factor by at most 1 + kappa_0
	chosen = max(which(noise_factor <= (1 + kappa_0)*noise_factor[first]))
	return(Z[,chosen])
}

zz.ldpe.fit = function(X, Y, k = 1, n_restricted = 0, sigma = NA){
	# Fit the low-dimensional projection estimator (LDPE) of Zhang & Zhang (2014) for beta_1.
	#
	# Args:
	#   X, Y:         design matrix and response
	#   k:            only k = 1 is implemented
	#   n_restricted: number m of columns most correlated with x_1 that are projected out before
	#                 computing the score vector. 0 gives the LDPE and m > 0 the restricted LDPE.
	#   sigma:        noise standard deviation used in the interval. By default it is estimated by the
	#                 scaled lasso followed by least squares, as Zhang & Zhang do.
	# Returns: list with beta_hat, CI (95% confidence interval) and fit_time (seconds)
	if(k != 1){
		stop('Only implemented for k = 1')
	}
	t_1 = Sys.time()
	n = dim(X)[1]
	p = dim(X)[2]
	x_1 = X[,1]
	init = scaled.lasso.lse(X, Y)

	W = X[,-1]
	W = sweep(W, 2, sqrt(colSums(W^2)/n), '/')
	x_1_proj = x_1
	if(n_restricted > 0){
		restricted = order(abs(crossprod(W, x_1)), decreasing=TRUE)[1:n_restricted]
		Q = qr.Q(qr(W[,restricted]))
		x_1_proj = as.numeric(x_1 - Q %*% crossprod(Q, x_1))
		W = W[,-restricted]
		W = W - Q %*% crossprod(Q, W)
	}
	z_1 = zz.score.vector(x_1_proj, W, eta_star=sqrt(2*log(p)))

	if(is.na(sigma)){
		sigma = init$sigma
	}
	z_1_x_1 = sum(z_1*x_1)
	beta_hat = init$beta[1] + sum(z_1*(Y - X %*% init$beta))/z_1_x_1
	std_err = sigma*sqrt(sum(z_1^2))/abs(z_1_x_1)
	CI = beta_hat + c(-1, 1)*qnorm(0.975)*std_err
	t_2 = Sys.time()
	return(list(beta_hat=beta_hat,
				CI=CI,
				fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
}

zz.rldpe.fit = function(X, Y, k = 1){
	# Fit the restricted LDPE of Zhang & Zhang (2014), with m = 4 as in their simulations.
	# Arguments and return value as in zz.ldpe.fit.
	return(zz.ldpe.fit(X, Y, k=k, n_restricted=4))
}

zz.hdi.fit = function(X, Y, k = 1){
	# Fit the desparsified lasso with hdi::lasso.proj, following its default recipe: the initial
	# estimate is the cross-validated lasso with lambda.1se, and its residuals give the noise level.
	#
	# We pass two quantities to lasso.proj instead of letting it compute them:
	#   - the initial estimate, so that the path of penalties is long enough (lambda.min.ratio),
	#   - the score vector of column 1. The package computes one for all p columns, which is far too
	#     slow for simulations. The penalty is chosen by cross-validation for column 1 alone, where
	#     the package shares one penalty between all columns. The other columns of Z are
	#     placeholders and do not affect beta_1.
	#
	# Arguments and return value as in zz.ldpe.fit.
	if(k != 1){
		stop('Only implemented for k = 1')
	}
	t_1 = Sys.time()
	n = dim(X)[1]
	Y = as.numeric(Y)
	X_std = scale(X)
	cv_init = cv.glmnet(X_std, Y, lambda.min.ratio=0.001)
	coef_init = as.numeric(coef(cv_init, s='lambda.1se'))
	residuals = Y - predict(cv_init, X_std, s='lambda.1se')
	sigma_hat = sqrt(sum(residuals^2)/(n - sum(coef_init != 0)))

	cv_score = cv.glmnet(X_std[,-1], X_std[,1])
	Z = X_std
	Z[,1] = X_std[,1] - predict(cv_score, X_std[,-1], s='lambda.min')
	# lasso.proj warns whenever the noise level is supplied. Here it matches the initial estimate.
	fit = suppressWarnings(hdi::lasso.proj(X, Y, betainit=coef_init[-1], sigma=sigma_hat, Z=Z,
	                                       suppress.grouptesting=TRUE))
	beta_hat = as.numeric(fit$bhat[1])
	CI = beta_hat + c(-1, 1)*qnorm(0.975)*as.numeric(fit$se[1])
	t_2 = Sys.time()
	return(list(beta_hat=beta_hat,
				CI=CI,
				fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
}

jm.fit = function(X, Y, k = 1){
	# Debiased lasso of Javanmard & Montanari (2014), using their code for the first k coordinates only.
	# For k > 1 the list also contains add_length, their bound on the remaining bias of each coordinate,
	# which kHit and volume use to widen the ellipsoid.
	if(k == 1){
		n = dim(X)[1]
		p = dim(X)[2]
		t_1 = Sys.time()
		jm_fit = SSLassoFirstCoordAdjusted(X, Y)
		beta_hat = jm_fit$unb.coef
		CI = c(jm_fit$low.lim, jm_fit$up.lim)
		t_2 = Sys.time()
		return(list(beta_hat=beta_hat,
					CI=CI,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))	
	}else{
		n = dim(X)[1]
		p = dim(X)[2]
		t_1 = Sys.time()
		jm_fit = SSLassok(X, Y, k)
		beta_hat = jm_fit$beta_hat
		cov_hat = jm_fit$cov_hat
		addlength = jm_fit$addlength
		t_2 = Sys.time()
		return(list(beta_hat=beta_hat,
					cov_hat=cov_hat,
					add_length=addlength,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))	
	}
}

jm18.fit = function(X, Y, Sigma, k = 1){
	# Debiased lasso of Javanmard & Montanari (2018), which needs the true feature covariance Sigma.
	n = dim(X)[1]
	p = dim(X)[2]
	if(k == 1){
		t_1 = Sys.time()
    jm18_fit = SSLassoKnownSigmaK(X, Y, Sigma, k)
 		CI = c(jm18_fit$low.lim, jm18_fit$up.lim)
		t_2 = Sys.time()
		return(list(beta_hat=jm18_fit$beta_hat,
					CI=CI,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))	
	}else{
		t_1 = Sys.time()
    jm18_fit = SSLassoKnownSigmaK(X, Y, Sigma, k)
		t_2 = Sys.time()
		return(list(beta_hat=jm18_fit$beta_hat,
					cov_hat=jm18_fit$cov_hat,
					add_length=jm18_fit$add_length,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))	
	}
}

jm.org.fit = function(X, Y, k = 1){
	# Javanmard & Montanari (2014) with their original code, which treats all p coordinates and is much
	# slower than jm.fit.
	if(k == 1){
		n = dim(X)[1]
		p = dim(X)[2]
		t_1 = Sys.time()
		jm_fit = SSLassoFirstCoord(X, Y)
		beta_hat = jm_fit$unb.coef
		CI = c(jm_fit$low.lim, jm_fit$up.lim)
		t_2 = Sys.time()
		return(list(beta_hat=beta_hat,
					CI=CI,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))	
	}else{
		n = dim(X)[1]
		p = dim(X)[2]
		t_1 = Sys.time()
		jm_fit = SSLasso(X, Y)
		beta_hat = jm_fit$unb.coef[1:k]
		cov_hat = jm_fit$M_est[1:k, 1:k]
		t_2 = Sys.time()
		return(list(beta_hat=beta_hat,
					cov_hat=cov_hat,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))	
	}
}

jmo.fit = function(X, Y, Sigma, k = 1){
	# Debiased lasso with the inverse of the true feature covariance Sigma in place of an estimate.
	t_1 = Sys.time()
	n = dim(X)[1]
	p = dim(X)[2]
	
	gamma = 0.95
	cv_fit = cv.glmnet(X, Y)
	beta_lasso = glmnet(X, Y,lambda =cv_fit$lambda.min)$beta
	M = solve(Sigma, diag(rep(1, p)))
	beta_hat = beta_lasso + (1/n)* M %*% t(X) %*% (Y - X%*%beta_lasso)
	beta_hat = beta_hat[1:k]
	Sigma_hat = t(X)%*%X / n
	C =  M %*% Sigma_hat  %*% M/n
	if(k == 1){
		t_2 = Sys.time()
		CI = c(beta_hat - qnorm((1+gamma)/2)*sqrt(C[1,1]),
            	beta_hat + qnorm((1+gamma)/2)*sqrt(C[1,1]))
		return(list(beta_hat=beta_hat,
					CI=CI,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
	}else{
		t_2 = Sys.time()
		return(list(beta_hat = beta_hat,
				cov_hat = C[1:k, 1:k],
				fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
	}
}

br23.fit = function(X, Y, k = 1, delta = 1){
	# Ridge-type estimator of beta_1 with penalty delta on the other coefficients. Only for k = 1.
	n = dim(X)[1]
	p = dim(X)[2]

	t_1 = Sys.time()
	tau=1
	gamma=0.95
	if(k > 1){
		stop('Only implemented for k = 1.')
	}
	Xv <- X[,1]
  Xnotv <- X[, -1, drop = FALSE]
  M <- Xnotv %*% t(Xnotv)
  qOpt <- solve( delta*diag(n) + M, Xv)
  scale <- t(qOpt) %*% Xv
  variance <- tau * (t(qOpt) %*% qOpt) / (t(qOpt) %*% Xv)^2
  beta_hat <- t(qOpt) %*% Y / t(qOpt) %*% Xv

  cv = qnorm((1+gamma)/2)
  upperlimit <- beta_hat + cv * sqrt(variance)
  lowerlimit <- beta_hat - cv * sqrt(variance)
  CI = c(lowerlimit, upperlimit)

  t_2 = Sys.time()

  return(list(beta_hat=beta_hat,
					CI=CI,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))	
}

freq.fit = function(X, Y, k = 1){
	# Frequentist analogue of I-SVB: the other coefficients are estimated by the cross-validated lasso
	# on the projected data, and their uncertainty is ignored.
	t_1 = Sys.time()
	n = dim(X)[1]
	p = dim(X)[2]
	if(k == 1){
		# Treat k == 1 case separately because here we will use quantiles for cred interval
		X1 = X[,1]
    X1_norm_sq = sum(X1 * X1)
    H = X1 %*% t(X1) / X1_norm_sq
		#and the projection matrix onto span(X1)^perp
		I_minus_H = diag(rep(1,n)) - H

		#make the matrix P, consisting of basis vectors of span(X1)^perp
		svd_temp = svd(I_minus_H)
		U = svd_temp$u[,1:(n-1)]
		P = t(U)

		#make W_check and Y_check
		W_check = P %*% I_minus_H %*% X[,2:p]
		Y_check = P %*% I_minus_H %*% Y
		#apply svb package to the check model. Note can specify lambda via prior_scale arg
		mod = cv.glmnet(W_check, Y_check)
	  fit = glmnet(W_check, Y_check, lambda = mod$lambda.min)
	  beta_minus_1_hat = fit$beta

	  beta_hat = as.numeric(t(X1) %*% (Y - X[,-1] %*% beta_minus_1_hat) / X1_norm_sq)

	  z_95 = as.numeric(qnorm(0.975))
    credible_interval = c(
    	beta_hat - z_95 / sqrt(X1_norm_sq),
    	beta_hat + z_95 / sqrt(X1_norm_sq)
    	)
    t_2 = Sys.time()
    return(list(beta_hat=beta_hat,
    			CI=credible_interval,
    			fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))	
	}else{
		
		A_k = X[,1:k]
    L = chol(t(A_k)%*% A_k)
    H = A_k %*% solve(t(A_k)%*%A_k, t(A_k))
		I_minus_H = diag(rep(1,n)) - H
		#make the matrix P, consisting of basis vectors of span(X1)^perp
		svd_temp = svd(I_minus_H)
		U = svd_temp$u[,1:(n-k)]
		P = t(U)
		W_check = P %*% I_minus_H %*% X[,(k+1):p]
		Y_check = P %*% I_minus_H %*% Y
		mod = cv.glmnet(W_check, Y_check)
	  fit = glmnet(W_check, Y_check, lambda = mod$lambda.min)
	  beta_minus_k_hat = fit$beta

	  beta_hat = as.numeric(solve(t(A_k)%*% A_k ) %*% t(A_k) %*% (Y - X[,-c(1:k)] %*% beta_minus_k_hat))
		cov_hat = solve(t(A_k) %*% A_k )

		t_2 = Sys.time()
		return(list(beta_hat=beta_hat,
					cov_hat=cov_hat,
					fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
	}	
}

oracle.theoretical.length = function(X, Y, S0, k=1, rho=0, AR=FALSE){
	# Asymptotic interval length of the oracle for the given correlation, returned as an interval that
	# starts at 0 so that int_length can be applied to it. S0 is the set of active coordinates.
	n = dim(X)[1]
	p = dim(X)[2]
	s0 = length(S0)
	if(AR){
		theoretical_var = 1/((1-rho**2)*n)
	}else{
		theoretical_var = (1/(1-rho)) * (1 - 2*rho + rho*s0)/(1-rho + rho*s0) / n 
	}
	theoretical_length = 2*qnorm(0.975)*sqrt(theoretical_var)
	return(list(beta_hat = rep(0, k), 
	  						CI = c(0, theoretical_length),
	  						fit_time=as.numeric(0)))	
}

isvb.theoretical.length = function(X, Y, S0, k=1, rho=0, AR=FALSE){
	# Asymptotic interval length of I-SVB, in the same format as oracle.theoretical.length.
	n = dim(X)[1]
	p = dim(X)[2]
	s0 = length(S0)
	if(AR){
		theoretical_var = (1/n) * (1-rho**(2*s0))/(1-rho**2)
	}else{
		theoretical_var = (1+rho**2 *(s0 - 1) )/ n
	}
	theoretical_length = 2*qnorm(0.975)*sqrt(theoretical_var)
	return(list(beta_hat = rep(0, k), 
	  						CI = c(0, theoretical_length),
	  						fit_time=as.numeric(0)))
}

oracle.fit = function(X, Y, S0, k = 1){
	# Least squares on the active columns S0, the benchmark that knows the support. Coefficients of
	# interest outside S0 are estimated as exactly 0. If only some of the k are active, they must be the
	# last ones.
	if(k == 1){
		gamma=0.95
		t_1 = Sys.time()
		if(!(1 %in% S0)){
			# The oracle knows that beta_1 is zero.
			return(list(beta_hat = 0, CI = c(0, 0), fit_time = as.numeric(difftime(Sys.time(), t_1, units = 'secs'))))
		}
		X_S0 = X[,S0]
		oracle_centering = (solve(t(X_S0) %*% X_S0) %*% t(X_S0) %*% Y)[1]
		oracle_matrix = solve(t(X_S0) %*% X_S0)

		CI = c(oracle_centering - qnorm((1+gamma)/2)*sqrt(oracle_matrix[1,1]),
					 oracle_centering + qnorm((1+gamma)/2)*sqrt(oracle_matrix[1,1]))
		t_2 = Sys.time()
	  return(list(beta_hat = oracle_centering, 
	  						CI = CI,
	  						fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
	}else{
		t_1 = Sys.time()
		if(length(intersect(S0, c(1:k))) == 0){
			t_2 = Sys.time()
			return(list(beta_hat = rep(0, k), 
	  						cov_hat = matrix(0, nrow=k, ncol=k),
	  						fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
		}else if(length(intersect(S0, c(1:k))) == k){
			X_S0 = X[,S0]
			oracle_centering = (solve(t(X_S0) %*% X_S0) %*% t(X_S0) %*% Y)[1:k]
			oracle_matrix = solve(t(X_S0) %*% X_S0)[1:k, 1:k]
			t_2 = Sys.time()
		  return(list(beta_hat = oracle_centering, 
	  						cov_hat = oracle_matrix,
	  						fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
		}else{
			X_S0 = X[,S0]
			full_oracle_centering = (solve(t(X_S0) %*% X_S0) %*% t(X_S0) %*% Y)
			full_oracle_matrix = solve(t(X_S0) %*% X_S0)
			# Assume that beta_0 consists of zero coordinates followed by non-zero coordinates
			nnz = length(intersect(S0, c(1:k)))
			nz = k - nnz
			beta_hat = c(rep(0, nz), full_oracle_centering[1:nnz])
			cov_hat = matrix(0, nrow=k, ncol=k)
			cov_hat[(nz+1):k, (nz+1):k] = full_oracle_matrix[1:nnz, 1:nnz]
			t_2 = Sys.time()
		  return(list(beta_hat = beta_hat, 
	  						cov_hat = cov_hat,
	  						fit_time=as.numeric(difftime(t_2, t_1, units = 'secs'))))
		}
	}
}

oracle.fit.cond = function(X, Y, S0, cond_on = NA, k = 1){
	# Distribution of the oracle estimate of the first k coefficients, given that the other active
	# coefficients equal cond_on. Returns only beta_hat and cov_hat.
	if(length(S0) == k){
		return(oracle.fit(X, Y, S0, k))
	}
	X_S0 = X[,S0]

	oracle_centering = (solve(t(X_S0) %*% X_S0) %*% t(X_S0) %*% Y)
	oracle_matrix = solve(t(X_S0) %*% X_S0)

	mu_k = oracle_centering[1:k]
	mu_minus_k = oracle_centering[-c(1:k)]

	M_k = oracle_matrix[1:k, 1:k]
	M_k_minus_k = oracle_matrix[1:k, -c(1:k)]
	M_minus_k = oracle_matrix[-c(1:k), -c(1:k)]

	beta_hat = as.numeric(mu_k + M_k_minus_k %*% solve(M_minus_k) %*% (cond_on - mu_minus_k))
	cov_hat = M_k - M_k_minus_k %*% solve(M_minus_k) %*% t(M_k_minus_k)

	return(list(beta_hat = beta_hat, cov_hat = cov_hat))
}

#### Compute and Evaluate Fits ####

# The functions in this section take `fit`, the list returned by one of the methods above, and `truth`,
# the true value of beta_1 for the 1-dimensional metrics and the whole vector beta_0 for the others.

# 1 dimensional metrics
MAE = function(fit, truth){
	# Absolute error of the estimate of beta_1.
	est = fit$beta_hat
	return(abs(est-truth))
}

CI_hit = function(fit, truth){
	# 1 if the interval contains beta_1 and 0 otherwise.
	ind = 1*(fit$CI[1] <= truth && truth <= fit$CI[2])
	return(ind)
}

int_length = function(fit, truth){
	# Length of the interval. `truth` is not used.
	return(fit$CI[2] - fit$CI[1])
}

# k dimensional metrics
L2 = function(fit, truth){
	# Euclidean distance between the estimate and the first k coefficients.
	est = fit$beta_hat
	k = length(est)
	beta_0_k = truth[1:k]
	return( sqrt(sum( (est-beta_0_k)**2) ) ) 
}

kHit = function(fit, truth){
	# TRUE if the 95% ellipsoid contains the first k coefficients. Coordinates with variance 0 must be
	# estimated exactly, and the ellipsoid is then checked for the others.
	est = fit$beta_hat
	k = length(est)
	beta_0_k = truth[1:k]
	chi_zval = qchisq(0.95, df = k)
	mat = fit$cov_hat

	if('add_length' %in% names(fit)){
		add_length = fit$add_length
  	cov=cov.adj(mat, add_length, chi_zval)
  }else{
  	cov=mat
  }

  zero_inds = which(diag(mat) == 0)
	non_zero_inds = which(diag(mat) != 0)

	if(length(non_zero_inds) == k){
		test_val = t(beta_0_k - est) %*% solve(cov) %*% (beta_0_k - est) 
		hit = test_val <= chi_zval
	}else if(length(zero_inds) == k){
	  hit = all(est == beta_0_k)
	}else{
	  zero_equality = all(est[zero_inds] == beta_0_k[zero_inds])
	  sub_cov = cov[non_zero_inds, non_zero_inds]
	  sub_est = est[non_zero_inds]
	  sub_beta_0 = beta_0_k[non_zero_inds]
	  test_val = t(sub_beta_0 - sub_est) %*% solve(sub_cov) %*% (sub_beta_0 - sub_est) 
	  sub_hit = test_val <= chi_zval
	  hit = sub_hit && zero_equality
	}
	return(hit)
}

volume = function(fit){
	# Volume of the 95% ellipsoid, up to a constant that depends only on k.
	k = length(fit$beta_hat)
	mat = fit$cov_hat
	chi_zval = qchisq(0.95, df = k)
	if('add_length' %in% names(fit)){
		add_length = fit$add_length
  	cov=cov.adj(mat, add_length, chi_zval)
  }else{
  	cov=mat
  }
	svd_cov = svd(cov)
	vol = sqrt(prod(svd_cov$d))
	return(vol)
}

#### Utility Functions ####

cov.adj = function(mat, add_length, chi_zval){
	# Widen the JM confidence ellipsoid to allow for the bias of their estimator.
	#
	# The ellipsoid {v : v' solve(mat) v <= chi_zval} extends sqrt(chi_zval*mat[i,i]) along axis i.
	# We rescale each axis so that it extends add_length[i] further, as in the one-dimensional JM
	# interval. This keeps the correlations and always gives a valid covariance matrix.
	#
	# Args:
	#   mat:        k x k covariance matrix of the estimator
	#   add_length: bias bound for each of the k coordinates
	#   chi_zval:   chi-squared quantile that defines the region
	# Returns: the adjusted k x k covariance matrix
	axis_scale = 1 + add_length/sqrt(chi_zval*diag(mat))
	return(mat * outer(axis_scale, axis_scale))
}

compute_level_sets = function(cent=NA, mat=NA, name, fit = NA){
	# Points on the boundary of a 95% ellipse, for plotting. Only for k = 2.
	#
	# Args:
	#   cent, mat: centre and 2 x 2 covariance matrix of the ellipse, or
	#   fit:       list returned by one of the methods above, which replaces cent and mat
	#   name:      label for the column Method. NA leaves that column out.
	# Returns: data frame with 100 rows and columns beta1, beta2 and Method
  if(!any(is.na(fit))){
  	cent = fit$beta_hat
  	mat = fit$cov_hat	
  }else{
  	if( any(is.na(cent)) || any(is.na(mat))){
  		stop('Must supply a centering and a matrix or a fit with the quantities.')
  	}
  	cent=cent
  	mat=mat
  }
  if('add_length' %in% names(fit)){
  	addLength=TRUE
  	add_length = fit$add_length
  }else{
  	addLength=FALSE
  }

  k = length(cent)
  if(k != 2){
  	stop('Only works for k = 2')
  }
  chi_zval = qchisq(0.95, k)
  if(addLength){
  	new_mat = cov.adj(mat, add_length, chi_zval)
  	L = chol(solve(new_mat))	
  }else{
  	L = chol(solve(mat))	
  }
  P = solve(L)
  r = sqrt(chi_zval)
  
  
  thetas = seq(0, 2*pi, length.out = 100)
  xs = r*cos(thetas)
  ys = r*sin(thetas)
  circle_points = cbind(xs, ys)
  
  levels = as.data.frame(t(apply(circle_points, 1, function(v) P %*% v + cent)))
  colnames(levels) = c('beta1', 'beta2')
  
  if(is.na(name)){
    return(levels)    
  }else{
    levels['Method'] = name
    return(levels)
  }
}

#### Experiment Functions ####

sample_fits = function(n, p, s0, noise_var=1, noise='gaussian',
					   fits = list(isvb=isvb.fit, zz.hdi=zz.hdi.fit, jm=jm.fit),
					   beta_0_1 = NA, signal_size = NA, signal_scheme = 'normal',
					   feature_correlation = 0, block_size = NA, rescale_first_column = FALSE, AR = FALSE, randomized_coords=TRUE,
					   k=1,
					   dataset='generated', index=1){
	# Generate one dataset, apply every method in `fits` and compute the metrics.
	#
	# Args:
	#   fits: named list of functions of (X, Y, k) that return a list as described under Methods. The
	#         names oracle, jm18, oracle.theoretical.len and isvb.theoretical.len are special: their
	#         functions are replaced by versions that know the active set or the feature covariance.
	#   Other arguments as in make_data.
	# Returns: list with one-row data frames that have a column for each method. These are hit, mae, length
	#   and time for k = 1, and hit, l2, volume and time for k > 1.
	# Generate data according to input parameters
	dat = make_data(n, p, s0, noise_var, noise=noise,
					beta_0_1=beta_0_1, signal_size=signal_size, signal_scheme=signal_scheme,
					feature_correlation=feature_correlation, block_size=block_size, rescale_first_column=rescale_first_column, AR=AR,
					k=k, dataset=dataset, index=index, randomized_coords=randomized_coords)
	X = dat$X
	Y = dat$Y
	beta_0 = dat$beta_0	

	# Rescale the data by an estimate of the noise level. The fits then assume noise variance 1,
	# except for the ZZ methods, which estimate the noise level themselves.
	sigma_hat = estimate.sigma(X, Y)
	X_scaled = X/sigma_hat
	Y_scaled = Y/sigma_hat

	# use anonymous functions to place 'oracle' quantities as necessary
	if('oracle' %in% names(fits)){
		S0 = which(beta_0!=0)
		fits[['oracle']] = function(x, y, k) oracle.fit(x, y, S0=S0, k=k)
	}
	if('jm18' %in% names(fits)){
		Sigma = make_Sigma(p=p, rho=feature_correlation, block_size=block_size)
		fits[['jm18']] = function(x, y, k) jm18.fit(x, y, Sigma, k=k)	
	}
	if('oracle.theoretical.len' %in% names(fits)){
		S0 = which(beta_0!=0)
		fits[['oracle.theoretical.len']] = function(x, y, k) oracle.theoretical.length(x, y, S0=S0, k=k, rho=feature_correlation, AR=AR)
	}
	if('isvb.theoretical.len' %in% names(fits)){
		S0 = which(beta_0!=0)
		fits[['isvb.theoretical.len']] = function(x, y, k) isvb.theoretical.length(x, y, S0=S0, k=k, rho=feature_correlation, AR=AR)
	}


  fitted = lapply(fits, function(fn) fn(X_scaled, Y_scaled, k=k))	
  
	# Compute Losses
	if(k==1){
		fit_maes = data.frame(lapply(fitted, function(fit) MAE(fit, beta_0[1])))
		fit_hits = data.frame(lapply(fitted, function(fit) CI_hit(fit, beta_0[1])))
		fit_lengths = data.frame(lapply(fitted, function(fit) int_length(fit, beta_0[1])))
		fit_times = data.frame(lapply(fitted, function(fit) fit$fit_time))	
		return(list('hit'=fit_hits, 'mae'=fit_maes, 'length'=fit_lengths, 'time' = fit_times))
	}else{
		fit_l2s = data.frame(lapply(fitted, function(fit) L2(fit, beta_0)))
		fit_hits = data.frame(lapply(fitted, function(fit) kHit(fit, beta_0)))
		fit_vols = data.frame(lapply(fitted, function(fit) volume(fit)))
		fit_times = data.frame(lapply(fitted, function(fit) fit$fit_time))	
		return(list('hit'=fit_hits, 'l2'=fit_l2s, 'volume'=fit_vols, 'time' = fit_times))
	}	
}

estimate_stats = function(n, p, s0, beta_0_1, noise_var=1, noise='gaussian',
					   fits = list(isvb=isvb.fit, zz.hdi=zz.hdi.fit, jm=jm.fit),
					   signal_size = NA, signal_scheme = 'normal',
					   feature_correlation = 0, block_size = NA, rescale_first_column = FALSE, AR = FALSE, randomized_coords=TRUE,
					   n_replicates = 100, mc.cores = 1,
					   k = 1, dataset = 'generated', index = 1, override_core_warning=FALSE,
					   seed = 1, save_to = NA){
	# Run sample_fits on n_replicates datasets and average the metrics.
	#
	# Args:
	#   n_replicates: number of datasets
	#   mc.cores:     number of cores. More than 8 needs override_core_warning = TRUE.
	#   seed:         replicate i uses random seed `seed` + i, so results do not depend on mc.cores
	#   save_to:      file in which to save the metrics of every replicate. If the file exists, it is
	#                 loaded and nothing is recomputed. NA does not save.
	#   Other arguments as in sample_fits.
	# Returns: list with `mean` and `sd`, each a list of metrics with one value per method. There is no
	#   standard deviation for hit.
	cat('\n---------------------------',
		'\nRunning experiment with:',
		'\n index: ', index,
		'\nn: ',n,
		'\np: ', p,'\ns0: ',s0,'\nbeta_0_1: ',beta_0_1,
		'\nnoise_var: ',noise_var,'\nnoise: ',noise,
		'\nsignal_size: ',signal_size,'\nsignal_scheme: ',signal_scheme,
		'\nfeature_correlation: ', feature_correlation,'\nn_replicates: ',n_replicates,
		'\ncores: ',mc.cores,
		'\n----------------------------\n')
	if((mc.cores > 8) && !override_core_warning){
		stop('Are you sure you want to use more than 8 cores?
		 If so, call this funciton with override_core_warning=TRUE')
	}
	if(!is.na(save_to) && file.exists(save_to)){
		reps = readRDS(save_to)
	}else{
		reps = mclapply(1:n_replicates, function(i){
			set.seed(seed + i)
			fit_warnings = c()
			metrics = withCallingHandlers(
				sample_fits(n, p, s0, noise_var, noise,
						   fits, beta_0_1, signal_size, signal_scheme,
						   feature_correlation, block_size, rescale_first_column, AR, randomized_coords, k, dataset, index),
				warning = function(w){
					fit_warnings <<- c(fit_warnings, conditionMessage(w))
					invokeRestart('muffleWarning')
				})
			return(c(metrics, list(warnings=fit_warnings)))
		}, mc.cores=mc.cores, mc.preschedule=FALSE)
		failed = sapply(reps, inherits, 'try-error')
		if(any(failed)){
			stop('Replicate ', which(failed)[1], ' failed: ', reps[[which(failed)[1]]])
		}
		if(!is.na(save_to)){
			dir.create(dirname(save_to), recursive=TRUE, showWarnings=FALSE)
			saveRDS(reps, save_to)
		}
	}
	all_warnings = unlist(lapply(reps, function(r) r$warnings))
	if(length(all_warnings) > 0){
		cat('Warnings raised by the fits:\n')
		print(table(all_warnings))
	}
	print('Finished replicates.')
	if(k == 1){
		metrics = 		c('hit', 'mae', 'length','time')
		compute_sd = 	c(FALSE,  TRUE, TRUE,  TRUE)
	}else{
		metrics = 		c('hit', 'l2', 'volume','time')
		compute_sd = 	c(FALSE,  TRUE, TRUE,  TRUE)
	}
	results=list()
	results_sds=list()
	for(i in c(1:length(metrics))){
		metric=metrics[i]
		values = do.call(rbind, lapply(reps, function(r) r[[metric]]))
		# ZZ (hdi) has no interval when its initial lasso selects at least n features, because its estimate
		# of the noise level is then undefined. Such datasets are left out of the averages and reported here.
		undefined = colSums(is.na(values))
		if(any(undefined > 0)){
			cat('Datasets left out of', metric, 'because it is undefined:\n')
			print(undefined[undefined > 0])
		}
		met_mean = colMeans(values, na.rm=TRUE)
		results = append(results, list(met_mean))
		
		if(compute_sd[i]){
			met_sd = apply(values, 2, sd, na.rm=TRUE)
			results_sds = append(results_sds, list(met_sd))
		}
	}
	names(results)=metrics
	names(results_sds) = metrics[compute_sd]
	return(list('mean'=results, 'sd'=results_sds))
}

format_results = function(res, round=3, methods=names(fits), k=1){
	# Turn the output of estimate_stats into a data frame with one row per method and entries of the form
	# mean ± standard deviation. `round` is the number of decimals and `methods` the row labels.
	# For k > 1, volumes are divided by the mean volume of the oracle, or by that of I-SVB when the oracle
	# is missing or has volume 0.
  mean_df = res$mean
  sd_df = res$sd
  
  if(k == 1){
    metrics = 		c('hit', 'mae', 'length','time')
    metrics_sd = 	c(FALSE,  TRUE, TRUE,  TRUE)
  }else{
    metrics = 		c('hit', 'l2', 'volume','time')
    metrics_sd = 	c(FALSE,  TRUE, TRUE,  TRUE)
  }
  formatted_results = methods
  for(i in c(1:length(metrics))){
    metric = metrics[i]
    metric_sd = metrics_sd[i]
    if(metric == 'volume'){
      # Then normalise
      if('oracle' %in% methods){
      		normalisation = mean_df[[metric]]['oracle']
      		if(normalisation == 0){normalisation = mean_df[[metric]]['isvb']}
      		met_col = paste(format(round(mean_df[[metric]]/normalisation,round), round),
                      format(round(sd_df[[metric]]/normalisation,round), round), sep = ' ± ')		
      	}else{
      		met_col = paste(format(round(mean_df[[metric]]/mean_df[[metric]]['isvb'],round), round),
                      format(round(sd_df[[metric]]/mean_df[[metric]]['isvb'],round), round), sep = ' ± ')		
      	}
    }else if(metric_sd){
      met_col = paste(format(round(mean_df[[metric]],round), round),
                      format(round(sd_df[[metric]],round), round), sep = ' ± ')
    }else{
      met_col = format(round(mean_df[[metric]],round), round)
    }
    formatted_results = cbind(formatted_results, met_col)
  }
  formatted_results = as.data.frame(formatted_results)
  colnames(formatted_results) = c('method', metrics)
  rownames(formatted_results) = c()
  return(formatted_results)
}

format_riboflavin_results = function(results, round=3, methods=names(fits), k=1){
	# Average a list of estimate_stats outputs, one per column of interest, and format as format_results.
	if(k != 1){
		stop('format_riboflavin_results() only implemented with k = 1.')
	}
  mean_data <- lapply(results, function(x) x$mean)
	sd_data <- lapply(results, function(x) x$sd)
	metrics = c('hit', 'mae', 'length','time')
	metrics_sd = 	c(FALSE,  TRUE, TRUE,  TRUE)
	mean_results = list()
	sd_results = list()
	for(i in c(1:length(metrics))){
	  metric = metrics[i]
	  metric_sd  = metrics_sd[i]
	  metric_list = lapply(mean_data, function(x) x[[metric]])
	  metric_mean = colMeans(do.call(rbind, metric_list))  
	  mean_results[[metric]] = metric_mean
	  if(metric_sd){
	    sd_metric_list = lapply(sd_data, function(x) x[[metric]])
	    sd_metric_mean = colMeans(do.call(rbind, sd_metric_list))  
	    sd_results[[metric]] = sd_metric_mean
	  }
	}

	return(format_results(list('mean'=mean_results, 'sd'=sd_results)))
}
