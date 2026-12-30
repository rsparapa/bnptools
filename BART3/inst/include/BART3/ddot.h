
double ddot(Rcpp::NumericVector x, Rcpp::NumericVector y)
{
    int n = x.size(), inc = 1;

    if (n != y.size())
        Rcpp::stop("Nonconformable vectors");

    return F77_CALL(ddot)(&n, x.begin(), &inc,
                          y.begin(), &inc);
}

RcppExport SEXP cddot(SEXP _x, SEXP _y) 
{
BEGIN_RCPP
  Rcpp::NumericVector x(_x), y(_y);
  return Rcpp::wrap(ddot(x, y));
END_RCPP
}
