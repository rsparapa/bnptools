/*
 *  BART: Bayesian Additive Regression Trees
 *  Copyright (C) 2026 Robert McCulloch and Rodney Sparapani
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, a copy is available at
 *  https://www.R-project.org/Licenses/GPL-2
 */

#ifndef GUARD_rmnorm
#define GUARD_rmnorm

Rcpp::NumericMatrix rmnorm(int n, Rcpp::NumericVector mu, 
			   Rcpp::NumericMatrix Sigma, rn& gen)
{
  int m=mu.size();
  Rcpp::NumericMatrix U=dpotrf(Sigma), Z(n, m);
  
  for(int j=0; j<m; ++j) 
    for(int i=0; i<n; ++i) 
      Z(i, j)=gen.normal();

  Rcpp::NumericMatrix A=dgemm(Z, U);

  for(int j=0; j<m; ++j) 
    for(int i=0; i<n; ++i) 
      A(i, j) += mu[j];

  return A;
}

Rcpp::NumericVector rmnorm(Rcpp::NumericVector mu, 
			   Rcpp::NumericMatrix Sigma, rn& gen)
{
  Rcpp::NumericMatrix A=rmnorm(1, mu, Sigma, gen);
  Rcpp::NumericVector b=A(0, Rcpp::_);
  return b;
}
 
RcppExport SEXP crmnorm(SEXP _n, SEXP _mu, SEXP _Sigma) 
{
BEGIN_RCPP
  arn gen;
  int n=Rcpp::as<int>(_n);
  Rcpp::NumericVector mu(_mu);
  Rcpp::NumericMatrix Sigma(_Sigma), A=rmnorm(n, mu, Sigma, gen);
  return Rcpp::wrap(A);
END_RCPP
}

#endif
