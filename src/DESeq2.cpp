/*
 * DESeq2 C++ functions
 * 
 * Author: Michael I. Love, Constantin Ahlmann-Eltze
 * Last modified: November 22, 2019
 * License: LGPL (>= 3)
 *
 * Note: The canonical, up-to-date DESeq2.cpp lives in 
 * the DESeq2 library, the development branch of which 
 * can be viewed here: 
 *
 * https://github.com/thelovelab/DESeq2/blob/devel/src/DESeq2.cpp
 */

// include RcppArmadillo and Rcpp
#include "RcppArmadillo.h"

using namespace Rcpp;

// [[Rcpp::depends(RcppArmadillo)]]

// user includes
#include <R.h>
#include <Rmath.h>
#include <R_ext/Utils.h>
#include <iostream>

// this function returns the log posterior of dispersion parameter alpha, for negative binomial variables
// given the counts y, the expected means mu, the design matrix x (used for calculating the Cox-Reid adjustment),
// and the parameters for the normal prior on log alpha
double log_posterior(double log_alpha, NumericMatrix::Row y, NumericMatrix::Row mu, arma::mat x, double log_alpha_prior_mean, double log_alpha_prior_sigmasq, bool usePrior, NumericMatrix::Row weights, bool useWeights, double weightThreshold, bool useCR) {
  double prior_part;
  double cr_term;
  double alpha = exp(log_alpha);
  if (useCR) {
    arma::vec w_diag = pow(pow(mu, -1) + alpha, -1);
    arma::mat b;
    if (useWeights) {
      NumericVector wts_vec = weights;
      arma::vec wts = as<arma::vec>(wts_vec);
      x = x.rows(find(wts > weightThreshold));
      x = x.cols(find(sum(abs(x)) > 0.0));
      w_diag = w_diag(find(wts > weightThreshold));
    }
    b = x.t() * (x.each_col() % w_diag);
    cr_term = -0.5 * log(det(b));
  } else {
    cr_term = 0.0;
  }
  double alpha_neg1 = R_pow_di(alpha, -1);
  double ll_part;
  if (useWeights) {
    ll_part = sum(weights * (lgamma(y + alpha_neg1) - Rf_lgammafn(alpha_neg1) - y * log(mu + alpha_neg1) - alpha_neg1 * log(1.0 + mu * alpha)));
  } else {
    ll_part = sum(lgamma(y + alpha_neg1) - Rf_lgammafn(alpha_neg1) - y * log(mu + alpha_neg1) - alpha_neg1 * log(1.0 + mu * alpha));
  }
  if (usePrior) {
    prior_part = -0.5 * R_pow_di(log_alpha - log_alpha_prior_mean,2)/log_alpha_prior_sigmasq;
  } else {
    prior_part = 0.0;
  }
  double res =  ll_part + prior_part + cr_term;
  return(res);
}

// this function returns the derivative of the log posterior with respect to the log of the 
// dispersion parameter alpha, given the same inputs as the previous function
double dlog_posterior(double log_alpha, NumericMatrix::Row y, NumericMatrix::Row mu, arma::mat x, double log_alpha_prior_mean, double log_alpha_prior_sigmasq, bool usePrior, NumericMatrix::Row weights, bool useWeights, double weightThreshold, bool useCR) {
  double prior_part;
  double cr_term;
  double alpha = exp(log_alpha);
  if (useCR) {
    arma::vec w_diag = pow(pow(mu, -1) + alpha, -1);
    arma::vec dw_diag = -1.0 * pow(pow(mu, -1) + alpha, -2);
    if (useWeights) {
      NumericVector wts_vec = weights;
      arma::vec wts = as<arma::vec>(wts_vec);
      x = x.rows(find(wts > weightThreshold));
      x = x.cols(find(sum(abs(x)) > 0.0));
      w_diag = w_diag(find(wts > weightThreshold));
      dw_diag = dw_diag(find(wts > weightThreshold));
    }
    arma::mat b = x.t() * (x.each_col() % w_diag);
    arma::mat db = x.t() * (x.each_col() % dw_diag);
    double ddetb = ( det(b) * trace(b.i() * db) );
    cr_term = -0.5 * ddetb / det(b);
  } else {
    cr_term = 0.0;
  }
  double alpha_neg1 = R_pow_di(alpha, -1);
  double alpha_neg2 = R_pow_di(alpha, -2);
  double ll_part;
  if (useWeights) {
    ll_part = alpha_neg2 * sum(weights * (Rf_digamma(alpha_neg1) + log(1 + mu*alpha) - mu*alpha*pow(1.0 + mu*alpha, -1) - digamma(y + alpha_neg1) + y * pow(mu + alpha_neg1, -1)));
  } else {
    ll_part = alpha_neg2 * sum(Rf_digamma(alpha_neg1) + log(1 + mu*alpha) - mu*alpha*pow(1.0 + mu*alpha, -1) - digamma(y + alpha_neg1) + y * pow(mu + alpha_neg1, -1));
  }
  // only the prior part is w.r.t log alpha
  if (usePrior) {
    prior_part = -1.0 * (log_alpha - log_alpha_prior_mean)/log_alpha_prior_sigmasq;
  } else {
    prior_part = 0.0;
  }
  // Note: return dlog_post/dalpha * alpha because we take derivatives w.r.t log alpha
  double res = (ll_part + cr_term) * alpha + prior_part;
  return(res);
}

// this function returns the second derivative of the log posterior with respect to the log of the 
// dispersion parameter alpha, given the same inputs as the previous function
double d2log_posterior(double log_alpha, NumericMatrix::Row y, NumericMatrix::Row mu, arma::mat x, double log_alpha_prior_mean, double log_alpha_prior_sigmasq, bool usePrior, NumericMatrix::Row weights, bool useWeights, double weightThreshold, bool useCR) {
  double prior_part;
  double cr_term;
  double alpha = exp(log_alpha);
  arma::mat x_orig = x;
  if (useCR) {
    arma::vec w_diag = pow(pow(mu, -1) + alpha, -1);
    arma::vec dw_diag = -1 * pow(pow(mu, -1) + alpha, -2);
    arma::vec d2w_diag = 2 * pow(pow(mu, -1) + alpha, -3);
    if (useWeights) {
      NumericVector wts_vec = weights;
      arma::vec wts = as<arma::vec>(wts_vec);
      x = x.rows(find(wts > weightThreshold));
      x = x.cols(find(sum(abs(x)) > 0.0));
      w_diag = w_diag(find(wts > weightThreshold));
      dw_diag = dw_diag(find(wts > weightThreshold));
      d2w_diag = d2w_diag(find(wts > weightThreshold));
    }    
    arma::mat b = x.t() * (x.each_col() % w_diag);
    arma::mat b_i = b.i();
    arma::mat db = x.t() * (x.each_col() % dw_diag);
    arma::mat d2b = x.t() * (x.each_col() % d2w_diag);
    double ddetb = ( det(b) * trace(b_i * db) );
    double d2detb = ( det(b) * (R_pow_di(trace(b_i * db), 2) - trace(b_i * db * b_i * db) + trace(b_i * d2b)) );
    cr_term = 0.5 * R_pow_di(ddetb/det(b), 2) - 0.5 * d2detb / det(b);
  } else {
    cr_term = 0.0;
  }
  double alpha_neg1 = R_pow_di(alpha, -1);
  double alpha_neg2 = R_pow_di(alpha, -2);
  double ll_part;
  if (useWeights) {
    ll_part = -2 * R_pow_di(alpha, -3) * sum(weights * (Rf_digamma(alpha_neg1) + log(1 + mu*alpha) - mu*alpha*pow(1 + mu*alpha, -1) - digamma(y + alpha_neg1) + y * pow(mu + alpha_neg1, -1))) + alpha_neg2 * sum(weights * (-1 * alpha_neg2 * Rf_trigamma(alpha_neg1) + pow(mu, 2) * alpha * pow(1 + mu*alpha, -2) + alpha_neg2 * trigamma(y + alpha_neg1) + alpha_neg2 * y * pow(mu + alpha_neg1, -2)));
  } else {
    ll_part = -2 * R_pow_di(alpha, -3) * sum(Rf_digamma(alpha_neg1) + log(1 + mu*alpha) - mu*alpha*pow(1 + mu*alpha, -1) - digamma(y + alpha_neg1) + y * pow(mu + alpha_neg1, -1)) + alpha_neg2 * sum(-1 * alpha_neg2 * Rf_trigamma(alpha_neg1) + pow(mu, 2) * alpha * pow(1 + mu*alpha, -2) + alpha_neg2 * trigamma(y + alpha_neg1) + alpha_neg2 * y * pow(mu + alpha_neg1, -2));
  }
  // only the prior part is w.r.t log alpha
  if (usePrior) {
    prior_part = -1.0/log_alpha_prior_sigmasq; 
  } else {
    prior_part = 0.0;
  }
  // Note: return (d2log_post/dalpha2 * alpha^2 + dlog_post/dalpha * alpha) 
  //            = (d2log_post/dalpha2 * alpha^2 + dlog_post/dlogalpha)
  // because we take derivatives w.r.t log alpha
  double res = ((ll_part + cr_term) * R_pow_di(alpha, 2) + dlog_posterior(log_alpha, y, mu, x_orig, log_alpha_prior_mean, log_alpha_prior_sigmasq, false, weights, useWeights, weightThreshold, useCR)) + prior_part;
  return(res);
}

// Obtain the MLE or MAP dispersion estimate using line search.
// fitting occurs on the scale of log(alpha)
//
// [[Rcpp::export]]
List fitDisp(SEXP ySEXP, SEXP xSEXP, SEXP mu_hatSEXP, SEXP log_alphaSEXP, SEXP log_alpha_prior_meanSEXP, SEXP log_alpha_prior_sigmasqSEXP, SEXP min_log_alphaSEXP, SEXP kappa_0SEXP, SEXP tolSEXP, SEXP maxitSEXP, SEXP usePriorSEXP, SEXP weightsSEXP, SEXP useWeightsSEXP, SEXP weightThresholdSEXP, SEXP useCRSEXP) {
  NumericMatrix y(ySEXP);
  arma::mat x = as<arma::mat>(xSEXP);
  int y_n = y.nrow();
  NumericVector log_alpha(clone(log_alphaSEXP));
  NumericMatrix mu_hat(mu_hatSEXP);
  NumericVector log_alpha_prior_mean(log_alpha_prior_meanSEXP);
  double log_alpha_prior_sigmasq = as<double>(log_alpha_prior_sigmasqSEXP);
  double min_log_alpha = as<double>(min_log_alphaSEXP);
  double kappa_0 = as<double>(kappa_0SEXP);
  int maxit = as<int>(maxitSEXP);
  double epsilon = 1.0e-4;
  double a, a_propose, kappa, lp, lpnew, dlp, theta_kappa, theta_hat_kappa, change;
  // record log posterior values
  NumericVector initial_lp(y_n);
  NumericVector initial_dlp(y_n);
  NumericVector last_lp(y_n);
  NumericVector last_dlp(y_n);
  NumericVector last_d2lp(y_n);
  NumericVector last_change(y_n);
  IntegerVector iter(y_n);
  IntegerVector iter_accept(y_n);
  double tol = as<double>(tolSEXP);
  bool usePrior = as<bool>(usePriorSEXP);
  // observation weights
  NumericMatrix weights(weightsSEXP);
  bool useWeights = as<bool>(useWeightsSEXP);
  double weightThreshold = as<double>(weightThresholdSEXP);
  bool useCR = as<bool>(useCRSEXP);

  for (int i = 0; i < y_n; i++) {
    if (i % 100 == 0) checkUserInterrupt();
    NumericMatrix::Row yrow = y(i,_);
    NumericMatrix::Row mu_hat_row = mu_hat(i,_);
    // maximize the log likelihood over the variable a, the log of alpha, the dispersion parameter.
    // in order to express the optimization in a typical manner, 
    // for calculating theta(kappa) we multiple the log likelihood by -1 and seek a minimum
    a = log_alpha(i);
    // we use a line search based on the Armijo rule.
    // define a function theta(kappa) = f(a + kappa * d), where d is the search direction.
    // in this case the search direction is taken by the first derivative of the log likelihood
    lp = log_posterior(a, yrow, mu_hat_row, x, log_alpha_prior_mean(i), log_alpha_prior_sigmasq, usePrior, weights.row(i), useWeights, weightThreshold, useCR);
    dlp = dlog_posterior(a, yrow, mu_hat_row, x, log_alpha_prior_mean(i), log_alpha_prior_sigmasq, usePrior, weights.row(i), useWeights, weightThreshold, useCR);
    kappa = kappa_0;
    initial_lp(i) = lp;
    initial_dlp(i) = dlp;
    change = -1.0;
    last_change(i) = -1.0;
    for (int t = 0; t < maxit; t++) {
      // iter counts the number of steps taken out of  maxit;
      iter(i)++;
      a_propose = a + kappa * dlp;
      // note: lgamma is unstable for values around 1e17, where there is a switch in lgamma.c
      // we limit log alpha from going lower than -30
      if (a_propose < -30.0) {
	      kappa = (-30.0 - a)/dlp;
      }
      // note: we limit log alpha from going higher than 10
      if (a_propose > 10.0) {
	      kappa = (10.0 - a)/dlp;
      }
      theta_kappa = -1.0 * log_posterior(a + kappa*dlp, yrow, mu_hat_row, x, log_alpha_prior_mean(i), log_alpha_prior_sigmasq, usePrior, weights.row(i), useWeights, weightThreshold, useCR);
      theta_hat_kappa = -1.0 * lp - kappa * epsilon * R_pow_di(dlp, 2);
      // if this inequality is true, we have satisfied the Armijo rule and 
      // accept the step size kappa, otherwise we halve kappa
      if (theta_kappa <= theta_hat_kappa) {
      	// iter_accept counts the number of accepted proposals;
      	iter_accept(i)++;
      	a = a + kappa * dlp;
      	lpnew = log_posterior(a, yrow, mu_hat_row, x, log_alpha_prior_mean(i), log_alpha_prior_sigmasq, usePrior, weights.row(i), useWeights, weightThreshold, useCR);
      	// look for change in log likelihood
      	change = lpnew - lp;
      	if (change < tol) {
      	  lp = lpnew;
      	  break;
      	}
      	// if log(alpha) is going to -infinity
      	// break the loop
      	if (a < min_log_alpha) {
      	  break;
      	}
      	lp = lpnew;
      	dlp = dlog_posterior(a, yrow, mu_hat_row, x, log_alpha_prior_mean(i), log_alpha_prior_sigmasq, usePrior, weights.row(i), useWeights, weightThreshold, useCR);
      	// instead of resetting kappa to kappa_0 
      	// multiple kappa by 1.1
      	kappa = fmin(kappa * 1.1, kappa_0);
      	// every 5 accepts, halve kappa
      	// to prevent slow convergence
      	// due to overshooting
      	if (iter_accept(i) % 5 == 0) {
      	  kappa = kappa / 2.0;
      	}
      } else {
	kappa = kappa / 2.0;
      }
    }
    last_lp(i) = lp;
    last_dlp(i) = dlp;
    last_d2lp(i) = d2log_posterior(a, yrow, mu_hat_row, x, log_alpha_prior_mean(i), log_alpha_prior_sigmasq, usePrior, weights.row(i), useWeights, weightThreshold, useCR);
    log_alpha(i) = a;
    // last change indicates the change for the final iteration
    last_change(i) = change;
  }

  return List::create(Named("log_alpha",log_alpha),
		      Named("iter",iter),
		      Named("iter_accept",iter_accept),
		      Named("last_change",last_change),
		      Named("initial_lp",initial_lp),
		      Named("initial_dlp",initial_dlp),
		      Named("last_lp",last_lp),
		      Named("last_dlp",last_dlp),
		      Named("last_d2lp",last_d2lp));
}

// fit the Negative Binomial GLM.
// note: the betas are on the natural log scale
//
// [[Rcpp::export]]
List fitBeta(SEXP ySEXP, SEXP xSEXP, SEXP nfSEXP, SEXP alpha_hatSEXP, SEXP contrastSEXP, SEXP beta_matSEXP, SEXP lambdaSEXP, SEXP weightsSEXP, SEXP useWeightsSEXP, SEXP tolSEXP, SEXP maxitSEXP, SEXP useQRSEXP, SEXP minmuSEXP) {
  
  arma::mat y = as<arma::mat>(ySEXP);
  arma::mat nf = as<arma::mat>(nfSEXP);
  arma::mat x = as<arma::mat>(xSEXP);
  int y_n = y.n_rows;
  int y_m = y.n_cols;
  int x_p = x.n_cols;
  arma::vec alpha_hat = as<arma::vec>(alpha_hatSEXP);
  arma::mat beta_mat = as<arma::mat>(beta_matSEXP);
  arma::mat beta_var_mat = arma::zeros(beta_mat.n_rows, beta_mat.n_cols);
  arma::mat contrast_num = arma::zeros(beta_mat.n_rows, 1);
  arma::mat contrast_denom = arma::zeros(beta_mat.n_rows, 1);
  arma::mat hat_diagonals = arma::zeros(y.n_rows, y.n_cols);
  arma::colvec lambda = as<arma::colvec>(lambdaSEXP);
  arma::colvec contrast = as<arma::colvec>(contrastSEXP);
  int maxit = as<int>(maxitSEXP);
  arma::colvec yrow, nfrow, beta_hat, mu_hat, z;
  arma::mat ridge, sigma;
  arma::vec w_vec, w_sqrt_vec;
  // observation weights
  arma::mat weights = as<arma::mat>(weightsSEXP);
  bool useWeights = as<bool>(useWeightsSEXP);
  // vars for QR
  bool useQR = as<bool>(useQRSEXP);
  arma::colvec gamma_hat, big_z;
  arma::vec big_w_diag;
  arma::mat weighted_x_ridge, q, r, big_w_sqrt;
  // deviance, convergence and tolerance
  double dev, dev_old, conv_test;
  double tol = as<double>(tolSEXP);
  // bound the estimated count, as weights include 1/mu
  double minmu = as<double>(minmuSEXP);
  double large = 30.0;
  NumericVector iter(y_n);
  NumericVector deviance(y_n);
  for (int i = 0; i < y_n; i++) {
    if (i % 100 == 0) checkUserInterrupt();
    nfrow = nf.row(i).t();
    yrow = y.row(i).t();
    beta_hat = beta_mat.row(i).t();
    mu_hat = nfrow % exp(x * beta_hat);
    for (int j = 0; j < y_m; j++) {
      mu_hat(j) = fmax(mu_hat(j), minmu);
    }
    ridge = diagmat(lambda);
    dev = 0.0;
    dev_old = 0.0;
    if (useQR) {
      // make an orthonormal design matrix including
      // the ridge penalty
      for (int t = 0; t < maxit; t++) {
	iter(i)++;
	if (useWeights) {
	  w_vec = weights.row(i).t() % mu_hat/(1.0 + alpha_hat(i) * mu_hat);
	  w_sqrt_vec = sqrt(w_vec);
	} else {
	  w_vec = mu_hat/(1.0 + alpha_hat(i) * mu_hat);
	  w_sqrt_vec = sqrt(w_vec);
	}
	// prepare matrices
	weighted_x_ridge = join_cols(x.each_col() % w_sqrt_vec, sqrt(ridge));
	qr_econ(q, r, weighted_x_ridge);
	big_w_diag = arma::ones(y_m + x_p);
	big_w_diag(arma::span(0, y_m - 1)) = w_vec;
	// big_w_sqrt = diagmat(sqrt(big_w_diag));
	z = arma::log(mu_hat / nfrow) + (yrow - mu_hat) / mu_hat;
	arma::vec w_diag = w_vec;
	arma::mat z_sqrt_w = z.each_col() % sqrt(w_diag);
	arma::colvec big_z_sqrt_w = arma::zeros(y_m + x_p);
	big_z_sqrt_w(arma::span(0,y_m - 1)) = z_sqrt_w;
	// IRLS with Q matrix for X    
	gamma_hat = q.t() * big_z_sqrt_w;
	solve(beta_hat, r, gamma_hat);
	if (sum(abs(beta_hat) > large) > 0) {
	  iter(i) = maxit;
	  break;
	}
	mu_hat = nfrow % exp(x * beta_hat);
	for (int j = 0; j < y_m; j++) {
	  mu_hat(j) = fmax(mu_hat(j), minmu);
	}
	dev = 0.0;
	for (int j = 0; j < y_m; j++) {
	  // note the order for Rf_dnbinom_mu: x, sz, mu, lg
	  if (useWeights) {
	    dev = dev + -2.0 * weights(i,j) * Rf_dnbinom_mu(yrow(j), 1.0/alpha_hat(i), mu_hat(j), 1);
	  } else {
	    dev = dev + -2.0 * Rf_dnbinom_mu(yrow(j), 1.0/alpha_hat(i), mu_hat(j), 1);
	  }
	}
	conv_test = fabs(dev - dev_old)/(fabs(dev) + 0.1);
	if (std::isnan(conv_test)) {
	  iter(i) = maxit;
	  break;
	}
	if ((t > 0) & (conv_test < tol)) {
	  break;
	}
	dev_old = dev;
      }

    } else {
      // use the standard design matrix x
      // and matrix inversion
      for (int t = 0; t < maxit; t++) {
	iter(i)++;
	if (useWeights) {
	  w_vec = weights.row(i).t() % mu_hat/(1.0 + alpha_hat(i) * mu_hat);
	  w_sqrt_vec = sqrt(w_vec);
	} else {
	  w_vec = mu_hat/(1.0 + alpha_hat(i) * mu_hat);
	  w_sqrt_vec = sqrt(w_vec);
	}
	z = arma::log(mu_hat / nfrow) + (yrow - mu_hat) / mu_hat;
	solve(beta_hat, x.t() * (x.each_col() % w_vec) + ridge, x.t() * (z % w_vec));
	if (sum(abs(beta_hat) > large) > 0) {
	  iter(i) = maxit;
	  break;
	}
	mu_hat = nfrow % exp(x * beta_hat);
	for (int j = 0; j < y_m; j++) {
	  mu_hat(j) = fmax(mu_hat(j), minmu);
	}
	dev = 0.0;
	for (int j = 0; j < y_m; j++) {
	  // note the order for Rf_dnbinom_mu: x, sz, mu, lg
	  if (useWeights) {
	    dev = dev + -2.0 * weights(i,j) * Rf_dnbinom_mu(yrow(j), 1.0/alpha_hat(i), mu_hat(j), 1);
	  } else {
	    dev = dev + -2.0 * Rf_dnbinom_mu(yrow(j), 1.0/alpha_hat(i), mu_hat(j), 1);
	  }
	}
	conv_test = fabs(dev - dev_old)/(fabs(dev) + 0.1);
	if (std::isnan(conv_test)) {
	  iter(i) = maxit;
	  break;
	}
	if ((t > 0) & (conv_test < tol)) {
	  break;
	}
	dev_old = dev;
      }
    }
    deviance(i) = dev;
    beta_mat.row(i) = beta_hat.t();
    // recalculate w so that this is identical if we start with beta_hat
    if (useWeights) {
      w_vec = weights.row(i).t() % mu_hat/(1.0 + alpha_hat(i) * mu_hat);
      w_sqrt_vec = sqrt(w_vec);
    } else {
      w_vec = mu_hat/(1.0 + alpha_hat(i) * mu_hat);
      w_sqrt_vec = sqrt(w_vec);
    }
    arma::vec hat_matrix_diag = arma::zeros(x.n_rows);
    arma::mat xw = x.each_col() % w_sqrt_vec;
    arma::mat xtwxr_inv = (x.t() * (x.each_col() % w_vec) + ridge).i();
    
    // Verbose, but fast way to get diagonal of:
    // hat_matrix = xw * xtwxr_inv * xw.t() ;
    for(int jp = 0; jp < y_m; jp++){
      for(int idx1 = 0; idx1 < x_p; idx1++){
        for(int idx2 = 0; idx2 < x_p; idx2++){
          hat_matrix_diag(jp) += xw(jp, idx1) * (xw(jp, idx2) * xtwxr_inv(idx2, idx1));     
        }
      }
    }
    hat_diagonals.row(i) = hat_matrix_diag.t();
    // sigma is the covariance matrix for the betas
    sigma = (x.t() * (x.each_col() % w_vec) + ridge).i() * x.t() * (x.each_col() % w_vec) * (x.t() * (x.each_col() % w_vec) + ridge).i();
    contrast_num.row(i) = contrast.t() * beta_hat;
    contrast_denom.row(i) = sqrt(contrast.t() * sigma * contrast);
    beta_var_mat.row(i) = diagvec(sigma).t();
  }

  return List::create(Named("beta_mat",beta_mat),
		      Named("beta_var_mat",beta_var_mat),
		      Named("iter",iter),
		      Named("hat_diagonals",hat_diagonals),
		      Named("contrast_num",contrast_num),
		      Named("contrast_denom",contrast_denom),
		      Named("deviance",deviance));
}


// [[Rcpp::export]]
List fitDispGrid(SEXP ySEXP, SEXP xSEXP, SEXP mu_hatSEXP, SEXP disp_gridSEXP, SEXP log_alpha_prior_meanSEXP, SEXP log_alpha_prior_sigmasqSEXP, SEXP usePriorSEXP, SEXP weightsSEXP, SEXP useWeightsSEXP, SEXP weightThresholdSEXP, SEXP useCRSEXP) {
  NumericMatrix y(ySEXP);
  arma::mat x = as<arma::mat>(xSEXP);
  int y_n = y.nrow();
  NumericMatrix mu_hat(mu_hatSEXP);
  arma::vec disp_grid = as<arma::vec>(disp_gridSEXP);
  int disp_grid_n = disp_grid.n_elem;
  NumericVector log_alpha_prior_mean(log_alpha_prior_meanSEXP);
  double log_alpha_prior_sigmasq = as<double>(log_alpha_prior_sigmasqSEXP);
  bool usePrior = as<bool>(usePriorSEXP);
  double a;
  double delta = disp_grid(1) - disp_grid(0);
  double a_hat;
  arma::vec disp_grid_fine;
  arma::vec logpostvec = arma::zeros(disp_grid.n_elem);
  arma::vec log_alpha = arma::zeros(y_n);
  arma::uword idxmax;
  // observation weights
  NumericMatrix weights(weightsSEXP);
  bool useWeights = as<bool>(useWeightsSEXP);
  double weightThreshold = as<double>(weightThresholdSEXP);
  bool useCR = as<bool>(useCRSEXP);

  for (int i = 0; i < y_n; i++) {
    if (i % 100 == 0) checkUserInterrupt();
    NumericMatrix::Row yrow = y(i,_);
    NumericMatrix::Row mu_hat_row = mu_hat(i,_);
    for (int t = 0; t < disp_grid_n; t++) {
      // maximize the log likelihood over the variable a, the log of alpha, the dispersion parameter
      a = disp_grid(t);
      logpostvec(t) = log_posterior(a, yrow, mu_hat_row, x, log_alpha_prior_mean(i), log_alpha_prior_sigmasq, usePrior, weights.row(i), useWeights, weightThreshold, useCR);
    }
    idxmax = logpostvec.index_max();
    a_hat = disp_grid(idxmax);
    disp_grid_fine = arma::linspace<arma::vec>(a_hat - delta, a_hat + delta, disp_grid_n);
    for (int t = 0; t < disp_grid_n; t++) {
      a = disp_grid_fine(t);
      logpostvec(t) = log_posterior(a, yrow, mu_hat_row, x, log_alpha_prior_mean(i), log_alpha_prior_sigmasq, usePrior, weights.row(i), useWeights, weightThreshold, useCR);
    }
    idxmax = logpostvec.index_max();
    log_alpha(i) = disp_grid_fine(idxmax);
  }

  return List::create(Named("log_alpha",log_alpha));
}

// Huber M-estimator regression of each row of Y (genes x samples) on X
// (samples x parameters), by iteratively reweighted least squares, see
// huberRegression() in R/helper.R. Starts at beta0 (genes x parameters).
// The scale of each count is sqrt(1/mu + alpha0)/log(2), with mu the
// back-transformed fitted value, updated at each iteration. The weights are
// min(1, k/|r/s|), and X'WX is formed as X'X minus the downweighted samples,
// (1 - w_i) x_i x_i', then solved by Cholesky. Stops for a gene when no
// coefficient changes by tol or more, or after maxit iterations.
// [[Rcpp::export]]
arma::mat huberIRLS(const arma::mat& Y, const arma::mat& X, const arma::mat& beta0,
                    double alpha0, double k, int maxit, double tol) {
  const arma::uword n = Y.n_rows, m = X.n_rows, p = X.n_cols;
  const double log2e = std::log(2.0);
  arma::mat beta = beta0;
  arma::mat XtX = X.t() * X;
  arma::vec y, f, s, w, b, nb, rhs;
  arma::mat A(p, p), R(p, p);
  for (arma::uword g = 0; g < n; g++) {
    if (g % 256 == 0) Rcpp::checkUserInterrupt();
    y = Y.row(g).t();
    b = beta.row(g).t();
    for (int it = 0; it < maxit; it++) {
      f = X * b;
      s = arma::sqrt(1.0 / arma::clamp(arma::exp2(f) - 1.0, 1e-8, arma::datum::inf) + alpha0) / log2e;
      w = arma::min(arma::ones(m), k / arma::clamp(arma::abs(y - f) / s, 1e-8, arma::datum::inf));
      A = XtX;
      arma::uvec low = arma::find(w < 1.0);
      if (low.n_elem > 0) {
        arma::mat Xl = X.rows(low);
        arma::mat XlS = Xl.each_col() % (1.0 - w.elem(low));
        A -= XlS.t() * Xl;
      }
      rhs = X.t() * (w % y);
      if (arma::chol(R, A)) {
        nb = arma::solve(arma::trimatu(R), arma::solve(arma::trimatl(R.t()), rhs));
      } else if (!arma::solve(nb, A, rhs)) {
        break;
      }
      bool done = arma::max(arma::abs(nb - b)) < tol;
      b = nb;
      if (done) break;
    }
    beta.row(g) = b.t();
  }
  return beta;
}
