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

#ifndef GUARD_riwish
#define GUARD_riwish

Rcpp::NumericMatrix riwish(double df, Rcpp::NumericMatrix Sigma, rn& gen)
{
  return dgetri(rwish(df, Sigma, gen));
}

RcppExport SEXP criwish(SEXP _df, SEXP _A) 
{
BEGIN_RCPP
  arn gen;
  double df=Rcpp::as<double>(_df);
  Rcpp::NumericMatrix A(_A), B=riwish(df, A, gen);
  return Rcpp::wrap(B);
END_RCPP
}

#endif
