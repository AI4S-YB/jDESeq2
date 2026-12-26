// Oracle for the mixsqp 0.3-54 SQP direction step, compiled against the same
// RcppArmadillo 0.10.8.1.0 (Armadillo 10.8.1) headers and reference LAPACK
// 3.10.0 as the installed mixsqp binary.
//
// mixsqp 0.3-54 src/mixsqp.cpp: compute_activeset_searchdir() (lines 351-378)
// computes p = solve(B, -y) with B = H + a*I after the
// Cholesky-with-added-multiple-of-identity loop (Nocedal & Wright Alg. 3.3).
// This file replicates that function EXACTLY (chol loop + arma::solve) and
// additionally classifies which armadillo/LAPACK sub-driver solve() uses,
// replicating glue_solve_gen::apply() decisions from Armadillo 10.8.1.
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

static const double EPS_HALF = 0.5 * std::numeric_limits<double>::epsilon(); // auxlib::epsilon_lapack

// exact replica of mixsqp.cpp init_hessian_correction + compute_activeset_searchdir
// [[Rcpp::export]]
List mixsqp_direction(NumericMatrix H_in, NumericVector y_in, double ainc) {
  mat H(as<mat>(H_in));   // copies; column-major
  vec y(as<vec>(y_in));
  const double a0 = 1e-15;
  const double amax = 1e15;
  const int n = y.n_elem;
  mat I(n, n, fill::eye);
  mat R(n, n), B;

  double d = H.diag().min();
  double a;
  if (d > a0) a = 0.0;
  else        a = a0 - d;

  while (true) {
    B = H + a * I;
    if (a * ainc > amax)
      break;
    else if (chol(R, B))
      break;
    else if (a <= 0.0)
      a = a0;
    else
      a *= ainc;
  }

  vec p = solve(B, -y);   // the exact armadillo call mixsqp makes
  return List::create(Named("p") = p, Named("B") = B, Named("shift") = a);
}

// classify which sub-driver glue_solve_gen::apply (default mode, square
// system) would take for matrix M: band/triangular/sympd guesses, potrf+pocon
// rcond, getrf+gecon rcond.
// [[Rcpp::export]]
List classify(NumericMatrix M_in) {
  mat M(as<mat>(M_in));
  blas_int n = (blas_int)M.n_rows;
  char norm_id = '1';
  blas_int info = 0;
  double rcond = 0.0, norm_val = 0.0;

  uword KL = 0, KU = 0;
  bool is_band = band_helper::is_band(KL, KU, M, uword(32));
  bool is_triu = trimat_helper::is_triu(M);
  bool is_tril = trimat_helper::is_tril(M);
  bool gs = false;
  if (n >= 16) gs = sympd_helper::guess_sympd(M, uword(16));

  // solve_sympd_rcond replica: dlansy('1','L') + dpotrf('L') + dpocon('L')
  mat A1(M);
  char uploL = 'L';
  podarray<double> workS(3 * (size_t)n);
  podarray<blas_int> iworkS((size_t)n);
  norm_val = lapack::lansy(&norm_id, &uploL, &n, A1.memptr(), &n, workS.memptr());
  lapack::potrf(&uploL, &n, A1.memptr(), &n, &info);
  int potrf_info = (int)info;
  double pocon_rcond = NA_REAL;
  bool pocon_ok = false;
  if (info == 0) {
    lapack::pocon(&uploL, &n, A1.memptr(), &n, &norm_val, &rcond,
                  workS.memptr(), iworkS.memptr(), &info);
    if (info == 0) { pocon_rcond = (double)rcond; pocon_ok = true; }
  }
  bool sympd_fast = gs && potrf_info == 0 && pocon_ok && pocon_rcond >= EPS_HALF;

  // solve_square_rcond replica: dlange('1') + dgetrf + dgecon('1')
  mat A2(M);
  blas_int m_ = n;
  podarray<double> junk(1);
  podarray<blas_int> ipiv((size_t)n + 2);
  podarray<double> workG(4 * (size_t)n);
  podarray<blas_int> iworkG((size_t)n);
  char norm_id2 = '1';
  norm_val = lapack::lange(&norm_id2, &m_, &n, A2.memptr(), &n, junk.memptr());
  lapack::getrf(&m_, &n, A2.memptr(), &n, ipiv.memptr(), &info);
  int getrf_info = (int)info;
  double gecon_rcond = NA_REAL;
  bool gecon_ok = false;
  if (info == 0) {
    lapack::gecon(&norm_id2, &n, A2.memptr(), &n, &norm_val, &rcond,
                  workG.memptr(), iworkG.memptr(), &info);
    if (info == 0) { gecon_rcond = (double)rcond; gecon_ok = true; }
  }
  bool square_fast = potrf_info != 0 || !sympd_fast;
  bool lu_fast = square_fast && getrf_info == 0 && gecon_ok && gecon_rcond >= EPS_HALF;

  // driver decision for default-mode square solve in glue_solve_gen::apply
  int path;
  if (is_band) path = 10;                 // solve_band_rcond (not exercised here)
  else if (is_triu) path = 11;            // solve_trimat_rcond upper
  else if (is_tril) path = 12;            // solve_trimat_rcond lower
  else if (gs && sympd_fast) path = 0;    // dpotrf+dpotrs (sympd fast path)
  else if (lu_fast) path = 1;             // dgetrf+dgetrs (LU fast path)
  else path = 2;                          // dgelsd minimum-norm fallback

  return List::create(
    Named("is_band") = is_band, Named("is_triu") = is_triu, Named("is_tril") = is_tril,
    Named("guess_sympd") = gs,
    Named("potrf_info") = potrf_info,
    Named("pocon_rcond") = pocon_rcond,
    Named("sympd_fast") = sympd_fast,
    Named("getrf_info") = getrf_info,
    Named("gecon_rcond") = gecon_rcond,
    Named("lu_fast") = lu_fast,
    Named("path") = path,
    Named("eps_half") = EPS_HALF);
}
