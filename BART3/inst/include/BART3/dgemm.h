
Rcpp::NumericMatrix dgemm(Rcpp::NumericMatrix A, Rcpp::NumericMatrix B,
			  int Atrans=0, int Btrans=0) 
{
    int m = A.nrow();
    int k = A.ncol();
    int n = B.ncol();

    if (k != B.nrow()) Rcpp::stop("Nonconformable matrices");

    Rcpp::NumericMatrix C(m, n);

    double alpha = 1.0, beta = 0.0;
    char transA = 'N', transB = 'N';
    if(Atrans==1) transA='T';
    if(Btrans==1) transB='T';

    F77_CALL(dgemm)(&transA, &transB, &m, &n, &k,
                    &alpha, A.begin(), &m,
                    B.begin(), &k,
                    &beta, C.begin(), &m FCONE FCONE);

    return C;
}

RcppExport SEXP cdgemm(SEXP _A, SEXP _B, SEXP _Atrans, SEXP _Btrans) 
{
BEGIN_RCPP
  int Atrans=Rcpp::as<int>(_Atrans), Btrans=Rcpp::as<int>(_Btrans);
  Rcpp::NumericMatrix A(_A), B(_B), C=dgemm(A, B, Atrans, Btrans);
  return Rcpp::wrap(C);
END_RCPP
}
