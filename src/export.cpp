/***************************************************************
 * @file    export.cpp
 * @author  Gabriel Hoffman
 * @email   gabriel.hoffman@mssm.edu
 * @brief   Export functions to R
 * Copyright (C) 2024 Gabriel Hoffman
 **************************************************************/

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

#include "fastglmm.h"
#include "exportToR_fastlmm.h"
#include "nb_theta.h"
#include "glmmFitFeatures.h"
#include "glmmFitResponses.h"
#include "log_moments_nb.h"

using namespace Rcpp; 
using namespace arma;
using namespace fastglmmLib;


// X = mat
// U = mat
// [[Rcpp::export(".fastlmm_mm")]]
List fastlmm_mm( 
  const arma::vec &y, 
  const arma::mat &X,  
  const arma::mat &U, 
  const arma::vec &s,
  const arma::vec &weights,
  const std::string &dcmpMethod,
  const double &delta,
  const double &left,
  const double &right,
  const double &tol,
  const double &lambda,
  const int &nthreads,
  const bool &REML = true){

  ModelDetail md = MAX;

  ZTYPE type = dcmpMethod == "categorical" ? 
                CATEGORICAL : GENERAL;
  spectralDecomp dcmp(U, s, type);

  // initialize
  fastlmm fit = fastlmm(y, X, dcmp, weights, md, lambda, REML);

  if( delta > 0 ){
    fit.eval_delta( delta ); 
  }else{
    fit.estimate_delta( left, right, tol );
  }

  List res = toList(fit);
  res["y"] = y;
  res["weights"] = fit.get_weights();

  return res;
}

// [[Rcpp::export(".fastlmm_ms")]]
List fastlmm_ms( 
  const arma::vec &y, 
  const arma::mat &X,  
  const arma::sp_mat &U, 
  const arma::vec &s,
  const arma::vec &weights,
  const std::string &dcmpMethod,
  const double &delta,
  const double &left,
  const double &right,
  const double &tol,
  const double &lambda,
  const int &nthreads,
  const bool &REML = true){

  ModelDetail md = MAX;

  ZTYPE type = dcmpMethod == "categorical" ? 
                CATEGORICAL : GENERAL;
  spectralDecomp dcmp(U, s, type);

  // initialize
  fastlmm fit = fastlmm(y, X, dcmp, weights, md, lambda, REML);

  if( delta > 0 ){
    fit.eval_delta( delta ); 
  }else{
    fit.estimate_delta( left, right, tol );
  }

  List res = toList(fit);
  res["y"] = y;
  res["weights"] = fit.get_weights();
  
  return res;
}



// [[Rcpp::export(".fastlmm_sm")]]
List fastlmm_sm( 
  const arma::vec &y, 
  const arma::sp_mat &X,  
  const arma::mat &U, 
  const arma::vec &s,
  const arma::vec &weights,
  const std::string &dcmpMethod,
  const double &delta,
  const double &left,
  const double &right,
  const double &tol,
  const double &lambda,
  const int &nthreads,
  const bool &REML = true){

  ModelDetail md = MAX;

  ZTYPE type = dcmpMethod == "categorical" ? 
                CATEGORICAL : GENERAL;
  spectralDecomp dcmp(U, s, type);

  // initialize
  fastlmm fit = fastlmm(y, X, dcmp, weights, md, lambda, REML);

  if( delta > 0 ){
    fit.eval_delta( delta ); 
  }else{
    fit.estimate_delta( left, right, tol );
  }

  List res = toList(fit);
  res["y"] = y;
  res["weights"] = fit.get_weights();
  
  return res;
}

// [[Rcpp::export(".fastlmm_ss")]]
List fastlmm_ss( 
  const arma::vec &y, 
  const arma::sp_mat &X,  
  const arma::sp_mat &U, 
  const arma::vec &s,
  const arma::vec &weights,
  const std::string &dcmpMethod,
  const double &delta,
  const double &left,
  const double &right,
  const double &tol,
  const double &lambda,
  const int &nthreads,
  const bool &REML = true){

  ModelDetail md = MAX;

  ZTYPE type = dcmpMethod == "categorical" ? 
                CATEGORICAL : GENERAL;
  spectralDecomp dcmp(U, s, type);

  // initialize
  fastlmm fit = fastlmm(y, X, dcmp, weights, md, lambda, REML);

  if( delta > 0 ){
    fit.eval_delta( delta ); 
  }else{
    fit.estimate_delta( left, right, tol );
  }

  List res = toList(fit);
  res["y"] = y;
  res["weights"] = fit.get_weights();
  
  return res;
}



// [[Rcpp::export(".nb_theta")]]
double nb_theta(
  const arma::vec &y,
  const arma::vec &mu,
  const double &n, 
  const arma::vec &weights,
  const arma::mat &X,
  const arma::sp_mat &Z,
  const double &sigSq_g = 0,
  const bool doCoxReid = true,
  const double &left = -5,
  const double &right = 20,
  const double &tol = 1e-5){

  spectralDecomp dcmp(Z, CATEGORICAL);

  return nb_theta_ml<sp_mat>(y, mu, n, weights, X, dcmp, sigSq_g, doCoxReid, {}, left, right, tol);
}


// y = vec
// X = mat
// U = mat
// [[Rcpp::export(".fastglmm_mm")]]
List fastglmm_mm( 
  const arma::vec &y, 
  const arma::mat &X,  
  const arma::mat &U, 
  const arma::vec &s,
  const arma::vec &weights,
  const arma::vec &offset,
  const std::string &family,
  const std::string &dcmpMethod,
  const double &delta,
  const double &left,
  const double &right,
  const double &tol,
  const double &tol_eta,
  const int &maxit,
  const double &lambda,
  const int &nthreads, 
  const bool &doCoxReid = true,
  const bool &REML = true){

  ModelDetail md = MAX;

  ZTYPE type = dcmpMethod == "categorical" ? 
                CATEGORICAL : GENERAL;
  spectralDecomp dcmp(U, s, type);

  // initialize
  fastglmm fit = fastglmm<vec,mat,mat>(y, X, dcmp, weights, offset, family, md, tol, tol_eta, maxit, lambda, delta, left, right, true, doCoxReid, REML);

  List res = toList(fit);
  res["y"] = y;
  res["weights"] = fit.get_weights();
  
  return res;
}


// y = vec
// X = mat
// U = sp_mat
// [[Rcpp::export(".fastglmm_ms")]]
List fastglmm_ms( 
  const arma::vec &y, 
  const arma::mat &X,  
  const arma::sp_mat &U, 
  const arma::vec &s,
  const arma::vec &weights,
  const arma::vec &offset,
  const std::string &family,
  const std::string &dcmpMethod,
  const double &delta,
  const double &left,
  const double &right,
  const double &tol,
  const double &tol_eta,
  const int &maxit,
  const double &lambda,
  const int &nthreads, 
  const bool &doCoxReid = true,
  const bool &REML = true){

  ModelDetail md = MAX;

  ZTYPE type = dcmpMethod == "categorical" ? 
                CATEGORICAL : GENERAL;
  spectralDecomp dcmp(U, s, type);

  // initialize
  fastglmm fit = fastglmm<vec,mat,sp_mat>(y, X, dcmp, weights, offset, family, md, tol, tol_eta, maxit, lambda, delta, left, right, true, doCoxReid, REML);

  List res = toList(fit);
  res["y"] = y;
  res["weights"] = fit.get_weights();
  
  return res;
}


/* Log Moments of NB given mu vector
*/
// [[Rcpp::export]]
DataFrame log_moments_nb_mu(
  const vec &mu,
  const double & theta, // overdispersion
  const string & method,
  const double & c = 1.0, // pseudocount
  const double & p_tail = 1e-4) {

  if (c < 0) {
    stop("Pseudocount value must be non-negative");
  }

  if( method != "exact" && method != "approximate" ){
    stop("method must be 'exact' or 'approximate'");
  } 

  auto [signal, noise, alpha] = _log_moments_nb_mu(mu, theta, method, c, p_tail);

  return DataFrame::create(
    Named("var.signal") = signal,
    Named("var.noise")  = noise,
    Named("alpha")  = alpha
  );
}



/* Log Moments of NB given X, Beta, and offset */
//' Log Moments of NB given X, Beta, and offset
//'
//' @param X design matrix
//' @param Beta coefs
//' @param offset offset
//' @param theta overdispersion parameters
//' @param method method
//' @param c pseudocount
//' @param p_tail probability cutoff
//' @param nthreads number of threads
//' 
//' @return variance of the signal (var.signal), variance of the noise (var.noise), (alpha) fraction of Poisson noise
//' 
//' @examples
//' library(MASS)
//' data(PsychAD)
//' 
//' # regression formula
//' form <- PTPRG ~ offset(log(libSize))
//' 
//' \donttest{
//' # NB GLM on PTPRG expression 
//' fit <- glm.nb(form, PsychAD)
//' 
//' log_moments_nb_XB(
//'   model.matrix(fit), 
//'   as.matrix(coef(fit)), 
//'   fit$offset, 
//'   getNBTheta(fit), 
//'   method="exact")
//' }
//' @keywords internal
//' @export
// [[Rcpp::export]]
DataFrame log_moments_nb_XB(
  const mat & X,
  const mat & Beta,
  const vec & offset,
  const vec & theta, // overdispersion
  const string &method,
  const double & c = 1.0, // pseudocount
  const double & p_tail = 1e-4,
  const int & nthreads = 10) {

  if (c < 0) {
    stop("Pseudocount value must be non-negative");
  }

  if( method != "exact" && method != "approximate" ){
    stop("method must be 'exact' or 'approximate'");
  } 

  auto [signal, noise, alpha] = _log_moments_nb_XB(X, Beta, offset, theta, method, c, p_tail, nthreads);

  return DataFrame::create(
    Named("var.signal") = wrap(signal),
    Named("var.noise")  = wrap(noise),
    Named("alpha")  = wrap(alpha)
  );
}

//' Log Moments of NB given X, Beta, and offset
//'
//' @param BLUP BLUP
//' @param X design matrix
//' @param Beta coefs
//' @param Z random effects design matrix
//' @param weights sample-level weights
//' @param offset offset
//' @param theta overdispersion parameters
//' @param delta ratio of variance components
//' @param method method
//' @param dcmpMethod dcmpMethod
//' @param c pseudocount
//' @param p_tail probability cutoff
//' @param nthreads number of threads
//' 
//' @return variance of the signal (var.signal), variance of the noise (var.noise), (alpha) fraction of Poisson noise
//' 
//' @examples
//' library(fastglmm)
//' 
//' data(PsychAD)
//' 
//' # regression formula
//' form <- PTPRG ~ (1|SubID) + offset(log(libSize))
//' 
//' # NB GLMM on PTPRG expression via PQL
//' fit <- fastglmm.nb(form, PsychAD)
//' 
//' log_moments_nb_BlupXBZ(
//'   BLUP = ranef(fit)$SubID,
//'   X = model.matrix(fit), 
//'   Beta = as.matrix(coef(fit)), 
//'   Z = as.matrix(fit$Z),
//'   weights = fit$prior.weights,
//'   offset = fit$offset, 
//'   theta = getNBTheta(fit),
//'   delta = fit$delta,
//'   method = "exact", 
//'   dcmpMethod = "categorical"
//'   )
//' @keywords internal
//' @export
// [[Rcpp::export]]
DataFrame log_moments_nb_BlupXBZ(
  const mat & BLUP,
  const mat & X,
  const mat & Beta,
  const mat & Z,  
  const vec & weights,
  const vec & offset,
  const vec & theta, // overdispersion
  const vec & delta, // variance component ratio
  const string &method,
  const string &dcmpMethod, 
  const double & c = 1.0, // pseudocount
  const double & p_tail = 1e-4,
  const int & nthreads = 10) {

  if (c < 0) {
    stop("Pseudocount value must be non-negative");
  }

  if( method != "exact" && method != "approximate" ){
    stop("method must be 'exact' or 'approximate'");
  } 

  auto [signal, noise, alpha] = _log_moments_nb_BlupXBZ(BLUP, X, Beta, Z, weights, offset, theta, delta, method, dcmpMethod, c, p_tail, nthreads);

  return DataFrame::create(
    Named("var.signal") = wrap(signal),
    Named("var.noise")  = wrap(noise),
    Named("alpha")  = wrap(alpha)
  );
}

//' Log Moments of NB given X, Beta, and offset
//'
//' @param BLUP BLUP
//' @param X design matrix
//' @param Beta coefs
//' @param Z random effects design matrix
//' @param weights sample-level weights
//' @param offset offset
//' @param theta overdispersion parameters
//' @param delta ratio of variance components
//' @param method method
//' @param dcmpMethod dcmpMethod
//' @param c pseudocount
//' @param p_tail probability cutoff
//' @param nthreads number of threads
//' 
//' @return variance of the signal (var.signal), variance of the noise (var.noise), (alpha) fraction of Poisson noise
//' 
//' @examples
//' library(fastglmm)
//' 
//' data(PsychAD)
//' 
//' # regression formula
//' form <- PTPRG ~ (1|SubID) + offset(log(libSize))
//' 
//' # NB GLMM on PTPRG expression via PQL
//' fit <- fastglmm.nb(form, PsychAD)
//' 
//' log_moments_nb_BlupXBZ_sp(
//'   BLUP = ranef(fit)$SubID,
//'   X = model.matrix(fit), 
//'   Beta = as.matrix(coef(fit)), 
//'   Z = fit$Z,
//'   weights = fit$prior.weights,
//'   offset = fit$offset, 
//'   theta = getNBTheta(fit),
//'   delta = fit$delta,
//'   method = "exact", 
//'   dcmpMethod = "categorical"
//'   )
//' @keywords internal
//' @export
// [[Rcpp::export]]
DataFrame log_moments_nb_BlupXBZ_sp(
  const mat & BLUP,
  const mat & X,
  const mat & Beta,
  const sp_mat & Z,  
  const vec & weights,
  const vec & offset,
  const vec & theta, // overdispersion
  const vec & delta, // variance component ratio
  const string &method,
  const string &dcmpMethod, 
  const double & c = 1.0, // pseudocount
  const double & p_tail = 1e-4,
  const int & nthreads = 10) {

  if (c < 0) {
    stop("Pseudocount value must be non-negative");
  }

  if( method != "exact" && method != "approximate" ){
    stop("method must be 'exact' or 'approximate'");
  } 

  auto [signal, noise, alpha] = _log_moments_nb_BlupXBZ(BLUP, X, Beta, Z, weights, offset, theta, delta, method, dcmpMethod, c, p_tail, nthreads);

  return DataFrame::create(
    Named("var.signal") = wrap(signal),
    Named("var.noise")  = wrap(noise),
    Named("alpha")  = wrap(alpha)
  );
}




