#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppArmadillo)]]

namespace {

inline int rp_threads(int ncores) {
#ifdef _OPENMP
  return ncores > 1 ? ncores : 1;
#else
  (void) ncores;
  return 1;
#endif
}

// Compute regional probability for a single beta_draws row using per-thread w_buf (zero allocations).
inline double eval_one_regionprob(const arma::mat& X_k, size_t n_valid, int n_covs,
                                  const arma::mat& beta_draws, int row_idx,
                                  const double* m_valid, double* w_buf) {
  bool all_fin = true;
  double max_W = -std::numeric_limits<double>::infinity();
  if (n_covs == 1) {
    const double b0 = beta_draws(row_idx, 0);
    const double* x0 = X_k.colptr(0);
    for (size_t v = 0; v < n_valid; v++) {
      const double wv = b0 * x0[v];
      w_buf[v] = wv;
      if (!std::isfinite(wv)) { all_fin = false; }
      else if (wv > max_W) max_W = wv;
    }
  } else if (n_covs == 2) {
    const double b0 = beta_draws(row_idx, 0);
    const double b1 = beta_draws(row_idx, 1);
    const double* x0 = X_k.colptr(0);
    const double* x1 = X_k.colptr(1);
    for (size_t v = 0; v < n_valid; v++) {
      const double wv = b0 * x0[v] + b1 * x1[v];
      w_buf[v] = wv;
      if (!std::isfinite(wv)) { all_fin = false; }
      else if (wv > max_W) max_W = wv;
    }
  } else {
    const double b0 = beta_draws(row_idx, 0);
    const double* x0 = X_k.colptr(0);
    for (size_t v = 0; v < n_valid; v++) w_buf[v] = b0 * x0[v];
    for (int j = 1; j < n_covs - 1; j++) {
      const double bj = beta_draws(row_idx, j);
      const double* xj = X_k.colptr(j);
      for (size_t v = 0; v < n_valid; v++) w_buf[v] += bj * xj[v];
    }
    const double blast = beta_draws(row_idx, n_covs - 1);
    const double* xlast = X_k.colptr(n_covs - 1);
    for (size_t v = 0; v < n_valid; v++) {
      const double wv = w_buf[v] + blast * xlast[v];
      w_buf[v] = wv;
      if (!std::isfinite(wv)) { all_fin = false; }
      else if (wv > max_W) max_W = wv;
    }
  }

  if (all_fin) {
    double num = 0.0, den = 0.0;
    for (size_t v = 0; v < n_valid; v++) {
      const double e = std::exp(w_buf[v] - max_W);
      den += e;
      num += e * m_valid[v];
    }
    return num / den;
  }
  size_t n_fin = 0;
  double num = 0.0, den = 0.0;
  for (size_t v = 0; v < n_valid; v++) {
    if (std::isfinite(w_buf[v])) {
      const double e = std::exp(w_buf[v] - max_W);
      den += e;
      num += e * m_valid[v];
      n_fin++;
    }
  }
  return n_fin > 0 ? (num / den) : arma::datum::nan;
}

} // namespace

// [[Rcpp::export]]
arma::mat simulate_regionprob_cpp(int nSims, int n_cells, int n_layers, int n_covs,
                                  const arma::mat& beta_draws, const Rcpp::List& cov_mats_list,
                                  const arma::mat& mask_mat, bool show_progress,
                                  int ncores = 1, int m_inner = 1) {

  if (m_inner < 1) Rcpp::stop("'m_inner' must be a positive integer.");
  if ((long long) beta_draws.n_rows < (long long) nSims * m_inner) {
    Rcpp::stop("'beta_draws' must have at least nSims * m_inner rows.");
  }

  // Zero-copy pointers into R's covariate vectors/matrices (coerce only if not REALSXP).
  std::vector<const double*> cov_ptrs(n_covs);
  std::vector<int> cov_ncols(n_covs);
  std::vector<Rcpp::NumericVector> keep_alive;
  for (int j = 0; j < n_covs; j++) {
    SEXP obj = cov_mats_list[j];
    if (Rf_isReal(obj)) {
      cov_ptrs[j] = REAL(obj);
      cov_ncols[j] = Rf_isMatrix(obj) ? Rf_ncols(obj) : 1;
    } else {
      Rcpp::NumericVector tmp = Rcpp::as<Rcpp::NumericVector>(obj);
      cov_ncols[j] = Rf_isMatrix(obj) ? Rf_ncols(obj) : 1;
      cov_ptrs[j] = REAL(tmp);
      keep_alive.push_back(tmp);
    }
  }

  const int total_rows = nSims * m_inner;
  std::vector<unsigned char> beta_finite(total_rows, 1);
  for (int i = 0; i < total_rows; i++) {
    for (int j = 0; j < n_covs; j++) {
      if (!std::isfinite(beta_draws(i, j))) { beta_finite[i] = 0; break; }
    }
  }

  arma::mat P_sims(nSims, n_layers);
  P_sims.fill(arma::datum::nan);

  if (nSims <= 0 || n_cells <= 0 || n_layers <= 0) return P_sims;

  const int nthr = std::min(rp_threads(ncores), nSims);
  const int CHUNK = (m_inner > 1) ? std::max(nthr * 4, 16) : std::max(nthr * 16, 64);
  int last_pct = -1;
  const long long total_work = (long long) n_layers * nSims;
  std::vector<int> valid_idx;
  valid_idx.reserve(n_cells);
  std::vector<double> m_valid;

  for (int k = 0; k < n_layers; k++) {
    std::vector<const double*> col_ptrs(n_covs);
    for (int j = 0; j < n_covs; j++) {
      col_ptrs[j] = cov_ptrs[j] + (cov_ncols[j] > 1 ? (size_t) k * n_cells : 0);
    }
    valid_idx.clear();
    for (int r = 0; r < n_cells; r++) {
      bool ok = true;
      for (int j = 0; j < n_covs; j++) {
        if (!std::isfinite(col_ptrs[j][r])) { ok = false; break; }
      }
      if (ok) valid_idx.push_back(r);
    }

    const size_t n_valid = valid_idx.size();
    if (n_valid == 0) continue;

    arma::mat X_k(n_valid, n_covs);
    for (int j = 0; j < n_covs; j++) {
      double* dst = X_k.colptr(j);
      const double* src = col_ptrs[j];
      for (size_t v = 0; v < n_valid; v++) dst[v] = src[valid_idx[v]];
    }

    const double* mask_col = (mask_mat.n_cols == 1) ? mask_mat.colptr(0) : mask_mat.colptr(k);
    m_valid.resize(n_valid);
    for (size_t v = 0; v < n_valid; v++) m_valid[v] = mask_col[valid_idx[v]];

    double* p_col = P_sims.colptr(k);
    std::vector<std::vector<double> > thr_w(nthr, std::vector<double>(n_valid));

    for (int s0 = 0; s0 < nSims; s0 += CHUNK) {
      Rcpp::checkUserInterrupt();
      const int s1 = std::min(nSims, s0 + CHUNK);
      const int nt = std::min(nthr, s1 - s0);

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if (nt > 1)
#endif
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
        const int nact = omp_get_num_threads();
#else
        const int tid = 0;
        const int nact = 1;
#endif
        const int span = s1 - s0;
        const int lo = s0 + (span * tid) / nact;
        const int hi = s0 + (span * (tid + 1)) / nact;
        double* w_buf = thr_w[tid].data();
        const double* mv = m_valid.data();

        if (m_inner == 1) {
          for (int s = lo; s < hi; s++) {
            if (!beta_finite[s]) continue;
            p_col[s] = eval_one_regionprob(X_k, n_valid, n_covs, beta_draws, s, mv, w_buf);
          }
        } else {
          for (int s = lo; s < hi; s++) {
            const int row0 = s * m_inner;
            double sum_p = 0.0;
            int n_ok = 0;
            for (int m = 0; m < m_inner; m++) {
              const int row = row0 + m;
              if (!beta_finite[row]) continue;
              const double p = eval_one_regionprob(X_k, n_valid, n_covs, beta_draws, row, mv, w_buf);
              if (!std::isnan(p)) { sum_p += p; n_ok++; }
            }
            if (n_ok > 0) p_col[s] = sum_p / (double) n_ok;
          }
        }
      }

      if (show_progress && total_work > 0) {
        long long done = (long long) k * nSims + s1;
        int pct = (int) (done * 100 / total_work);
        if (pct > last_pct) {
          std::string bar(pct / 2, '=');
          std::string space(50 - pct / 2, ' ');
          Rprintf("\r  |%s%s| %3d%%", bar.c_str(), space.c_str(), pct);
          last_pct = pct;
        }
      }
    }
  }

  if (show_progress) Rprintf("\n");

  return P_sims;
}
