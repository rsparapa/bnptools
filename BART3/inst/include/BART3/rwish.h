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

#ifndef GUARD_rwish
#define GUARD_rwish

Rcpp::NumericMatrix rwish(double df, Rcpp::NumericMatrix Sigma, rn& gen)
{
  int d=Sigma.ncol();
  Rcpp::NumericVector V(d);

  for(int i=0; i<d; ++i) V[i]=gen.chi_square(df-i); 

  Rcpp::NumericMatrix N(d, d), B(d, d), U=dpotrf(Sigma);
  
  for(int j=0; j<d; ++j) 
    for(int i=0; i<d; ++i)
      N(i, j)=gen.normal();

  for(int j=0; j<d; ++j) 
    for(int i=0; i<=j; ++i) {
      if(i==j) {
	B(i, i)=V[i];
	for(int k=0; k<i; ++k) B(i, i)+=pow(N(k, j), 2.);
      } else {
	B(i, j)=N(i, j)*sqrt(V[i]);
	for(int k=0; k<i; ++k) B(i, j)+=N(k, i)*N(k, j);
	B(j, i)=B(i, j);
      }
    }

  return dgemm(U, dgemm(B, U), 1);
}

RcppExport SEXP crwish(SEXP _df, SEXP _A) 
{
BEGIN_RCPP
  arn gen;
  double df=Rcpp::as<double>(_df);
  Rcpp::NumericMatrix A(_A), B=rwish(df, A, gen);
  return Rcpp::wrap(B);
END_RCPP
}

#endif
