#ifndef GLMM_FIT_RESPONSE_H_
#define GLMM_FIT_RESPONSE_H_

// if -D USE_R, use RcppArmadillo library
#ifdef USE_R
// [[Rcpp::depends(RcppParallel)]]  
// [[Rcpp::depends(RcppParallel)]]
#include <RcppArmadillo.h>
#include <RcppParallel.h>
#else
#include <armadillo>
#include <tbb/tbb.h>
#endif

#include "fastglmm_fit.h"
#include "ModelFit.h"

using namespace arma;
using namespace std;

namespace fastglmmLib {

// Order of template variables
// T1 Y
// T2 X
// T3 Z
template <typename T1, typename T2, typename T3> 
class glmmFitResponses {

  public:
  glmmFitResponses(
    const T2 &X, 
    const spectralDecomp<T3> &dcmp,
    const vec &weights = {}, 
    const vec &offset = {}, 
    const double &left = -10,
    const double &right = 10,
    const double &tol = 1e-5,
    const double &tol_eta = 1e-7,
    const int &maxit = 100,
    const double &lambda = 0,
    const int &nthreads = 1,
    const ModelDetail md = LOW,    
    const bool &REML = true,
    const bool &doCoxReid = true);

  ModelFitGLMMList eval(
    const T1 &Y,
    const vector<string> &ids,
    const vector<string> &family);

  private:
  T2 X;  
  spectralDecomp<T3> dcmp;
  vec weights, offset;
  double left, right, tol, tol_eta;
  int maxit;
  double lambda;
  int nthreads;
  ModelDetail md;
  bool REML, doCoxReid;

  uvec idx_drop;
  T2 X_clean;
};



// constructor
template <typename T1, typename T2, typename T3> 
glmmFitResponses<T1, T2, T3>::glmmFitResponses(
      const T2 &X, 
      const spectralDecomp<T3> &dcmp,
      const vec &weights, 
      const vec &offset, 
      const double &left,
      const double &right,
      const double &tol,
      const double &tol_eta,
      const int &maxit,
      const double &lambda,
      const int &nthreads,
      const ModelDetail md,    
      const bool &REML,
      const bool &doCoxReid):
  X(X), 
  dcmp(dcmp),
  weights(weights),
  offset(offset),
  left(left),
  right(right),
  tol(tol),
  tol_eta(tol_eta),
  maxit(maxit),
  lambda(lambda),
  nthreads(nthreads),
  md(md),
  REML(REML),
  doCoxReid(doCoxReid)
  {

  // find rows in X with NAN values
  idx_drop = rows_with_nan(X);  
  X_clean = X;
  rows_to_zero(X_clean, idx_drop);
}



template <typename T1, typename T2, typename T3> 
ModelFitGLMMList 
  glmmFitResponses<T1, T2, T3>::eval(
      const T1 &Y,
      const vector<string> &ids,
      const vector<string> &family){

  // store results
  ModelFitGLMMList result(Y.n_cols, ModelFitGLMM());
  if( nthreads == 1 ){
   disable_parallel_blas();

    T1 y;
    vec w;
    uvec idx;
    // need local version due to reweighting
    spectralDecomp dcmp_lcl(dcmp);

    // iterate through responses 
    for (int j = 0; j < 1; ++j) { 
      y = Y.col(j);
      w = weights;

      // idx = unique(join_cols(find_nan(y), idx_drop));
      // y.elem(idx).zeros();
      // w.elem(idx).zeros();

      fastglmm fit = fastglmm<vec, T2, T3>(y, X_clean, dcmp_lcl, w, offset, family[j], md, tol, tol_eta, maxit, lambda, -1, left, right, false, doCoxReid, REML);

      result.at(j) = fit.get_result();
      result.at(j).ID = ids[j];
    }

    // size_t size = 0, size_x = 0;;
    // for (int j = 0; j < Y.n_cols; ++j) { 
    //   result.at(j) = result.at(0);
    //   result.at(j).y.reset();
    //   result.at(j).weights.reset();
    //   size += result.at(j).bytes();
    //   size_x += result.at(j).y.n_elem * sizeof(double); 
    // }

    // cout << "Size: "<< size / 1024.0 / 1024.0 << " MB\n";
    // cout << "Size x: "<< size_x / 1024.0 / 1024.0 << " MB\n";



  }else{

    tbb::mutex myMutex; // avoid issue with rdf and hatvalues
    // Parallel part using Thread Building Blocks
    tbb::task_arena limited_arena(nthreads);
    limited_arena.execute([&] {
    tbb::parallel_for(
      tbb::blocked_range<int>(0, Y.n_cols, 10), 
      [&](const tbb::blocked_range<int>& r){ 

      disable_parallel_blas();

      T1 y;
      vec w;
      uvec idx;
      // need local version due to reweighting
      spectralDecomp dcmp_lcl(dcmp);

      // iterate through responses 
      for (int j = r.begin(); j != r.end(); ++j) { 

        y = Y.col(j);
        w = weights;

        idx = unique(join_cols(find_nan(y), idx_drop));
        y.elem(idx).zeros();
        w.elem(idx).zeros();

        // fit model
        fastglmm fit = fastglmm<vec, T2, T3>(y, X_clean, dcmp_lcl, w, offset, family[j], md, tol, tol_eta, maxit, lambda, -1, left, right, false, doCoxReid, REML);

        // get result
        ModelFitGLMM res = fit.get_result();
        res.ID = ids[j];
        // free memoy not used later
        res.y.reset(); 
        res.weights.reset();

        {
          tbb::mutex::scoped_lock myLock(myMutex); 
          result.at(j) = res;
        }
      }
    }); });  
  }
  
  return result;
}


} // end namespace


#endif