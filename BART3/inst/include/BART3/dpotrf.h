
Rcpp::NumericMatrix dpotrf(Rcpp::NumericMatrix A, int upper=1) 
{
//LAPACK routine for Cholesky root
    int n = A.nrow(), info = 0;
    if (n != A.ncol()) Rcpp::stop("Matrix must be square");

    Rcpp::NumericMatrix C = Rcpp::clone(A);
    char uplo= (upper==1) ? 'U' : 'L';

    F77_CALL(dpotrf)(&uplo, &n, C.begin(), &n, &info FCONE);

    if (info != 0) 
      Rcpp::stop("Cholesky factorization failed: info = %d", info);
    // uplo='U' ('L') leaves the upper (upper) triangle unchanged
    for (int j = 0; j < n; ++j)
        for (int i = j + 1; i < n; ++i) {
	  if(uplo=='U') C(i,j) = 0.0;
	  else C(j,i) = 0.0;
	}

    return C;
}

RcppExport SEXP cdpotrf(SEXP _A, SEXP _upper) 
{
BEGIN_RCPP
  int upper=Rcpp::as<int>(_upper);
  Rcpp::NumericMatrix A(_A), C=dpotrf(A, upper);
  return Rcpp::wrap(C);
END_RCPP
}
