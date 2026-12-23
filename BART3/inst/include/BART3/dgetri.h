
Rcpp::NumericMatrix dgetri(Rcpp::NumericMatrix A)
{
    int n = A.nrow();
    if (n != A.ncol())
        Rcpp::stop("Matrix must be square");

    Rcpp::NumericMatrix B = Rcpp::clone(A);
    std::vector<int> ipiv(n);
    int info = 0;

    // LU factorization
    F77_CALL(dgetrf)(&n, &n, B.begin(), &n, ipiv.data(), &info);

    if (info != 0)
        Rcpp::stop("LU factorization failed: info = %d", info);

    // Query optimal workspace
    double work_query;
    int lwork = -1;

    F77_CALL(dgetri)(&n, B.begin(), &n, ipiv.data(),
                     &work_query, &lwork, &info);

    if (info != 0)
        Rcpp::stop("Workspace query failed: info = %d", info);

    lwork = static_cast<int>(work_query);
    std::vector<double> work(lwork);

    // Compute inverse
    F77_CALL(dgetri)(&n, B.begin(), &n, ipiv.data(),
                     work.data(), &lwork, &info);

    if (info != 0)
        Rcpp::stop("Matrix inversion failed: info = %d", info);

    return B;
}

RcppExport SEXP cdgetri(SEXP _A) 
{
BEGIN_RCPP
  Rcpp::NumericMatrix A(_A), B=dgetri(A);
  return Rcpp::wrap(B);
END_RCPP
}
