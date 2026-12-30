
Rcpp::NumericVector dgemv(Rcpp::NumericMatrix A,
                          Rcpp::NumericVector x,
			  int Atrans=0)
{
    int m = A.nrow(), n = A.ncol();
    if (x.size() != n)
        Rcpp::stop("Nonconformable dimensions");

    Rcpp::NumericVector y(m);
    double alpha = 1.0, beta = 0.0;
    int inc = 1;
    char transA = 'N';
    if(Atrans==1) transA='T';

    F77_CALL(dgemv)(&transA, &m, &n, &alpha,
                    A.begin(), &m, x.begin(), &inc,
                    &beta, y.begin(), &inc FCONE);

    return y;
}

RcppExport SEXP cdgemv(SEXP _A, SEXP _x, SEXP _Atrans) 
{
BEGIN_RCPP
  int Atrans=Rcpp::as<int>(_Atrans);
  Rcpp::NumericMatrix A(_A);
  Rcpp::NumericVector x(_x), y=dgemv(A, x, Atrans);
  return Rcpp::wrap(y);
END_RCPP
}
