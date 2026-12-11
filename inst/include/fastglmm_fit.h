/***************************************************************
 * @file		fastglmm_fit.h
 * @author	Gabriel Hoffman
 * @email		gabriel.hoffman@mssm.edu
 * @brief		Fit generalizd linear mixed model
 * Copyright (C) 2024 Gabriel Hoffman
 **************************************************************/

#ifndef _FASTGLMM_FIT_H_
#define _FASTGLMM_FIT_H_

// if -D USE_R, use RcppArmadillo library
#ifdef USE_R
// [[Rcpp::depends(RcppParallel)]]	
#include <RcppArmadillo.h>
#else
#include <armadillo>
#endif

#include "fastlmm_fit.h"
#include "glm_family.h"
#include "glm.h"
#include "ModelFit.h"
#include "spectralDecomp.h"

using namespace arma;
using namespace std;
using namespace fastglmmLib;

namespace fastglmmLib {

// Order of template variables
// T1 y
// T2 X
// T3 U
template <typename T1, typename T2, typename T3> 
class fastglmm {       
  public:  

	// constructor, minimal
	fastglmm(){};

	fastglmm(	const T1 &y, 
						const T2 &X, 
						spectralDecomp<T3> &dcmp,
						const vec &weights,
						const vec &offset,
						const string &family, 
						const ModelDetail md = LOW, 
						const double &tol = 1e-5,
						const double &tol_eta = 1e-7,
						const int &maxit = 1000,
						const double &lambda = 0,
						const double &delta = -1,
						const double &left = -10,
						const double &right = 10,
						const bool &returnUS = false,
						const bool &doCoxReid = true,
  					const bool &REML = true);

	const vec residuals() const ; // Response
	const vec residuals_pearson() const ; // Pearson
	const vec fitted() const ;
	const vec devianceResiduals() const;
	const vec get_blup() const;
	const vec get_weights() const {
		return fit.get_weights();
	}

	// extract results
  ModelFitGLMM get_result();

  private:
  fastlmm<T1,T2,T3> fit;
  vec y;
  mat X;
  vec blup;
  vec weights, mu, eta, offset; 
	spectralDecomp<T3> dcmp;
  string family;
  double lambda;
  bool returnUS;
  int niter_pql;
  double w_mean; 
  double mu_mean = datum::nan;
  double y_mean = datum::nan;
  double eta_var = datum::nan;
  ModelDetail md;
	shared_ptr<GLMFamily> fam;
	bool isValid = true;
	mat V;
};

template <typename T1, typename T2, typename T3> 
fastglmm<T1, T2, T3>::fastglmm(
	const T1 &y, 
	const T2 &X, 
	spectralDecomp<T3> &dcmp,
	const vec &weights,
	const vec &offset,
	const string &family, 
	const ModelDetail md, 
	const double &tol,
	const double &tol_eta,
	const int &maxit,
	const double &lambda,
	const double &delta,
	const double &left,
	const double &right,
	const bool &returnUS,
	const bool &doCoxReid,
  const bool &REML):
	y(y), 
	X(X),
	weights(weights), 
	offset(offset), 
	dcmp(dcmp), 
	family(family), 
	lambda(lambda),
	returnUS(returnUS),
	md(md)
	{

	int _maxit = maxit;
	fam = getGLMFamily( family );

	// if Negative Binomial with unspecified theta
	// estimate theta, and initialize with Poisson GLM
	bool estimateTheta = family == "nb" ? true : false;
	if( estimateTheta ){
		this->family = "poisson/log";
	}

	checkResponse(y, this->family);

	shared_ptr<GLMWork> work = make_shared<GLMWork>();
	vec eta_old, eta_old2;

	// Initialize eta
	// just need a rough starting value
	ModelFitGLM fit_init = GLM(X, y, this->family, LEAST, weights, offset, work, {}, 1e-3, 50, lambda);

	// if GLM fails, 
	if( ! fit_init.success ){

		// fit simple fastlmm, 
		// set _maxit to zero to avoid PQL iterations
		// set isValid to FALSE
		work->w = vec(y.n_elem, fill::value(1));
		this->dcmp.reweight(work->w);
		fit = fastlmm(y, X, this->dcmp, work->w, LEAST, lambda, REML);
		fit.eval_delta( 1 ); 
		_maxit = 0;
		isValid = false;
	}

	int iter_in = 0;
	double theta;
	double sigSq_g = 0;
	uvec idx_drop = find(weights < 1e-12);
	double n_active = weights.n_elem - idx_drop.n_elem;

	CountTable ct;
	if( estimateTheta && _maxit > 0){
		// Precompute lgamma() on each unique count
		ct = CreateLUT(y, weights);	
	}

	// PQL iterations
	for(niter_pql=0; niter_pql<_maxit; niter_pql++){

		// if Negative Binomial with unspecified theta
		if( estimateTheta ){
			theta = nb_theta_ml<T3>(y, work->mu, y.n_elem, weights, X, dcmp, sigSq_g, doCoxReid, ct, -5, 20);
			fam->setOverdispersion( theta );
		}

		// update mu, eta, z, w, eta, 		
		if( niter_pql > 0){
			// 
			if( niter_pql > 1) eta_old2 = eta_old;
			eta_old = work->eta;
			work->eta = fit.fitted() + offset;
		}

		if( niter_pql > 2){
			// if change in eta is small, break from PQL loop
			if( norm(work->eta - eta_old) < tol_eta){
				break;
			}
			// also compare eta to values from 2 interations back
			// this handles the rare case where estimating delta
			// and theta produce a bistable system that
			// jumps between two similar states
			if( norm(work->eta - eta_old2) < tol_eta){
				break;
			}
		}		

		// entries with zero weights have NAN value
		work->eta.elem( idx_drop ).zeros();

		// mu <- family$linkinv(eta)
		work->mu = fam->linkinv( work->eta );

		// mu.eta.val <- family$mu.eta(eta)
		work->gprime = fam->mu_eta( work->eta );

		// zz <- eta + (y.orig - mu)/mu.eta.val - offset
		work->z = (work->eta - offset) + (y - work->mu) / work->gprime;

 		// wz <- w * mu.eta.val^2/family$variance(mu)
		if( fam->family() == "NB" ){
			// Numerically stable evaluation for NB		
			theta = fam->getOverdispersion();		
	    // vec x = work->eta - log(theta);
	    // work->w = weights % (theta * (0.5 * (1.0 + tanh(0.5 * x))));
	    work->w = weights % (theta * work->mu / (theta + work->mu));

		}else if( fam->family() == "PoissonLog" ){

			work->w = weights % work->mu;
		}else{
			work->w = square(work->gprime) % (weights / fam->variance( work->mu ));
		}

		// wz <- wz / mean(wz)
		// work->w.clamp(0, 1e8);
		w_mean = sum(work->w) / n_active;
		work->w = work->w / w_mean;

		// if model has nan values in z or w, 
		// it can't be fit
		// so set beta values to nan 
		// and set isValid to false
		if( work->z.has_nan() || work->w.has_nan() || niter_pql== _maxit - 1 ){
			fit.set_model_failure();
			isValid = false;
			break;
		}

		// recompute U and s since work->w changed
		this->dcmp.reweight(work->w);

		// fit fastlmm
		fit = fastlmm(work->z, X, this->dcmp, work->w, LEAST, lambda, REML);

		if( delta > 0 ){
			fit.eval_delta( delta ); 
		}else{
			fit.estimate_delta(left, right, tol);	
		}
		sigSq_g = fit.get_sigSq_g();

		// check condition number of vcov matrix
		if( fit.get_vcov_kappa() > 1e10 ){
			fit.set_model_failure();
			isValid = false;
			break;
		}

		// increment interation count
		iter_in += fit.get_iter();
	}	

	// Final fit with ModelDetail md
	if( isValid && (md > LEAST) ){		

		// fit fastlmm
		fit = fastlmm(work->z, X, this->dcmp, work->w, md, lambda, REML);

		if( delta > 0 ){
			fit.eval_delta( delta ); 
		}else{
			fit.estimate_delta(left, right, tol);	
		}
	}

	if( estimateTheta ){
		// update family to include estimated theta
		this->family = "nb:" + to_string(theta);
	}

	// Use result of lmm and inverse link
	// to get final value of mu
	if( isValid ){
		eta = fit.fitted() + offset;
  	mu = fam->linkinv(eta);

		// save the BLUP from the fastlmm into the fastglmm object
		// apply V to correct ordering
		blup = this->dcmp.get_V() * fit.blup();
	}else{
		eta = vec(offset.n_elem, fill::value(datum::nan));
		mu = vec(offset.n_elem, fill::value(datum::nan));
		blup = vec(this->dcmp.get_V().n_rows, fill::value(datum::nan));
	}

	// Compute mean of mu
	// use robust mean to avoid influence of outliers
	// This can happen with many zero and a few large values
	mu_mean = robust_mean(mu, 4);

	eta_var = var(eta);
}


template <typename T1, typename T2, typename T3> 
const vec fastglmm<T1, T2, T3>::residuals() const {

	// Response residuals
	return( y - mu ); 
}


template <typename T1, typename T2, typename T3> 
const vec fastglmm<T1, T2, T3>::residuals_pearson() const {

	// Pearson residuals
	// (y - mu) * sqrt(wts) / sqrt(fam$variance(mu))
	return (y - mu) % sqrt(weights) / sqrt(fam->variance(mu));
}


template <typename T1, typename T2, typename T3> 
const vec fastglmm<T1, T2, T3>::fitted() const {

	return fam->linkinv( fit.fitted() );
}


template <typename T1, typename T2, typename T3> 
const vec fastglmm<T1, T2, T3>::devianceResiduals() const {

	// transform from residuals.glm
	// d.res <- sqrt(pmax((object$family$dev.resids)(y, mu, 
  //     wts), 0))
  // ifelse(y > mu, d.res, -d.res)

	// compute raw deviance residuals
	vec dr = fam->dev_resids(y, mu, weights);

	vec drMod = sqrt(pmax(dr, 0));
	uvec idx = find(y <= mu);
	drMod.elem(idx) = -1.0*drMod.elem(idx);

	return drMod;
}


template <typename T1, typename T2, typename T3> 
ModelFitGLMM fastglmm<T1, T2, T3>::get_result(){

	ModelFitLMM res1 = fit.get_result(true, true);
	res1.set_w_mean( w_mean );

	// if model is not valid, it failed before final calculations
	// so set values to NAN matching ModelDetail
	if( ! isValid ){
		// number of coefs
		int p = X.n_cols;
		res1.coef = vec(p, fill::value(datum::nan));

		switch( md ){
	    case MAX:       
	    case MOST:
	      res1.mu.fill(datum::nan); 
	      res1.hatvalues.fill(datum::nan); 
	    case HIGH: 
	      res1.residuals.fill(datum::nan);
	    case MEDIUM: 
				res1.vcov = mat(p, p, fill::value(datum::nan));
	    case LOW: 
				res1.se = vec(p, fill::value(datum::nan));
				res1.rdf = datum::nan;
	    case LEAST: 
	      break;
		}
	}

	ModelFitGLMM mf(res1, family, niter_pql);

	mf.mu_mean = mu_mean;
	mf.y_mean = mean(y);
	mf.varFitted = eta_var;

	// BLUP
	mf.blup = blup;

  // QL dispersion based on Pearson residuals
  // sum((w*r^2)[w > 0]) / df.r
  // need to drop elements without nan  
  vec rp = residuals_pearson();
  vec rp_clean = rp.elem(find_finite(rp));
  double disp = dot(rp_clean, rp_clean) / res1.rdf ;

	if( fam->estimateDispersion() ){ 
	  mf.dispersion = disp;
	}else{
		mf.dispersion = 1.0;
		// unscale variances by dispersion
		mf.vcov /= disp;
		mf.se /= sqrt(disp);
	}

  if( md == MAX ){
		mf.devianceResiduals = devianceResiduals();
  }

  if( md >= HIGH ){
  	// response residuals
		mf.residuals = residuals(); 
  }
  
  if( md >= MOST ){
  	// Respones residuals
		mf.mu = fitted(); 
		// mf.hatvalues = hatvalues(); 
  } 

	return mf;
}


} // end namespace
#endif