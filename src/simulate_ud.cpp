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

inline int ud_threads(int ncores) {
#ifdef _OPENMP
  return ncores > 1 ? ncores : 1;
#else
  (void) ncores;
  return 1;
#endif
}

// Compute w_buf[v] = sum_j beta[j] * X_k(v, j) and return max_W; sets all_fin = false if any non-finite.
inline double compute_linear_pred(const arma::mat& X_k, size_t n_valid, int n_covs,
                                  const arma::mat& beta_draws, int row_idx,
                                  double* w_buf, bool& all_fin) {
  all_fin = true;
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
    return max_W;
  }
  if (n_covs == 2) {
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
    return max_W;
  }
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
  return max_W;
}

// Evaluate softmax probabilities in-place into w_buf; returns false if no finite entries.
inline bool softmax_inplace(double* w_buf, size_t n_valid, double max_W, bool all_fin) {
  if (all_fin) {
    double sum_pi = 0.0;
    for (size_t v = 0; v < n_valid; v++) {
      const double e = std::exp(w_buf[v] - max_W);
      w_buf[v] = e;
      sum_pi += e;
    }
    const double inv_sum = 1.0 / sum_pi;
    for (size_t v = 0; v < n_valid; v++) w_buf[v] *= inv_sum;
    return true;
  }
  // Rare overflow fallback
  size_t n_fin = 0;
  double sum_pi = 0.0;
  for (size_t v = 0; v < n_valid; v++) {
    if (std::isfinite(w_buf[v])) {
      const double e = std::exp(w_buf[v] - max_W);
      w_buf[v] = e;
      sum_pi += e;
      n_fin++;
    } else {
      w_buf[v] = arma::datum::nan;
    }
  }
  if (n_fin == 0) return false;
  const double inv_sum = 1.0 / sum_pi;
  for (size_t v = 0; v < n_valid; v++) w_buf[v] *= inv_sum;
  return true;
}

} // namespace

// [[Rcpp::export]]
Rcpp::List simulate_ud_cpp(int nSims, int n_cells, int n_ud_layers, int n_covs,
                           const arma::mat& beta_draws, const Rcpp::List& cov_mats_list,
                           bool show_progress, int ncores = 1, int m_inner = 1) {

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

  arma::mat mean_pi(n_cells, n_ud_layers);
  arma::mat M2_pi(n_cells, n_ud_layers);
  mean_pi.fill(arma::datum::nan);
  M2_pi.fill(arma::datum::nan);

  if (nSims <= 0 || n_cells <= 0 || n_ud_layers <= 0) {
    return Rcpp::List::create(Rcpp::Named("mean_pi") = mean_pi, Rcpp::Named("M2_pi") = M2_pi);
  }

  const int nthr = std::min(ud_threads(ncores), nSims);
  // Process outer draws in chunks so the main thread can check interrupts and update progress safely.
  const int CHUNK = (m_inner > 1) ? std::max(nthr * 4, 16) : std::max(nthr * 16, 64);
  int last_pct = -1;
  const long long total_work = (long long) n_ud_layers * nSims;
  std::vector<int> valid_idx;
  valid_idx.reserve(n_cells);

  for (int k = 0; k < n_ud_layers; k++) {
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

    // Per-thread Welford accumulators and scratch buffers (merged via Chan's formula at the end).
    std::vector<std::vector<double> > thr_mean(nthr, std::vector<double>(n_valid, 0.0));
    std::vector<std::vector<double> > thr_M2(nthr, std::vector<double>(n_valid, 0.0));
    std::vector<std::vector<double> > thr_w(nthr, std::vector<double>(n_valid));
    std::vector<std::vector<double> > thr_inner;
    if (m_inner > 1) thr_inner.assign(nthr, std::vector<double>(n_valid));
    std::vector<long long> thr_cnt(nthr, 0);
    std::vector<unsigned char> thr_nan(nthr, 0);
    const double inv_m = 1.0 / (double) m_inner;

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

        double* mean_v = thr_mean[tid].data();
        double* M2_v = thr_M2[tid].data();
        double* w_buf = thr_w[tid].data();
        double* inner_buf = (m_inner > 1) ? thr_inner[tid].data() : NULL;
        long long cnt = thr_cnt[tid];
        unsigned char has_nan = thr_nan[tid];

        if (m_inner == 1) {
          for (int s = lo; s < hi; s++) {
            if (!beta_finite[s]) { has_nan = 1; continue; }
            bool all_fin = true;
            const double max_W = compute_linear_pred(X_k, n_valid, n_covs, beta_draws, s, w_buf, all_fin);
            if (!softmax_inplace(w_buf, n_valid, max_W, all_fin)) { has_nan = 1; continue; }
            cnt++;
            const double inv_n = 1.0 / (double) cnt;
            for (size_t v = 0; v < n_valid; v++) {
              const double pi_val = w_buf[v];
              const double d1 = pi_val - mean_v[v];
              const double m_new = mean_v[v] + d1 * inv_n;
              mean_v[v] = m_new;
              M2_v[v] += d1 * (pi_val - m_new);
            }
          }
        } else {
          for (int s = lo; s < hi; s++) {
            const int row0 = s * m_inner;
            std::fill(inner_buf, inner_buf + n_valid, 0.0);
            bool outer_nan = false;
            for (int m = 0; m < m_inner; m++) {
              const int row = row0 + m;
              if (!beta_finite[row]) { outer_nan = true; break; }
              bool all_fin = true;
              const double max_W = compute_linear_pred(X_k, n_valid, n_covs, beta_draws, row, w_buf, all_fin);
              if (!softmax_inplace(w_buf, n_valid, max_W, all_fin)) { outer_nan = true; break; }
              for (size_t v = 0; v < n_valid; v++) inner_buf[v] += w_buf[v];
            }
            if (outer_nan) { has_nan = 1; continue; }
            cnt++;
            const double inv_n = 1.0 / (double) cnt;
            for (size_t v = 0; v < n_valid; v++) {
              const double pi_val = inner_buf[v] * inv_m;
              const double d1 = pi_val - mean_v[v];
              const double m_new = mean_v[v] + d1 * inv_n;
              mean_v[v] = m_new;
              M2_v[v] += d1 * (pi_val - m_new);
            }
          }
        }
        thr_cnt[tid] = cnt;
        thr_nan[tid] = has_nan;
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

    // Merge thread accumulators in deterministic thread order (Chan's parallel variance formula).
    bool any_nan = false;
    for (int t = 0; t < nthr; t++) if (thr_nan[t]) any_nan = true;
    if (!any_nan) {
      long long nA = 0;
      double* meanA = NULL;
      double* M2A = NULL;
      for (int t = 0; t < nthr; t++) {
        if (thr_cnt[t] == 0) continue;
        if (nA == 0) {
          nA = thr_cnt[t];
          meanA = thr_mean[t].data();
          M2A = thr_M2[t].data();
        } else {
          const double nB = (double) thr_cnt[t];
          const double n_tot = (double) nA + nB;
          const double fracB = nB / n_tot;
          const double coef = (double) nA * fracB;
          const double* meanB = thr_mean[t].data();
          const double* M2B = thr_M2[t].data();
          for (size_t v = 0; v < n_valid; v++) {
            const double d = meanB[v] - meanA[v];
            meanA[v] += d * fracB;
            M2A[v] += M2B[v] + d * d * coef;
          }
          nA += thr_cnt[t];
        }
      }
      if (nA > 0) {
        double* mp_col = mean_pi.colptr(k);
        double* m2_col = M2_pi.colptr(k);
        for (size_t v = 0; v < n_valid; v++) {
          const int r = valid_idx[v];
          mp_col[r] = meanA[v];
          m2_col[r] = M2A[v];
        }
      }
    }
  }

  if (show_progress) Rprintf("\n");

  return Rcpp::List::create(
    Rcpp::Named("mean_pi") = mean_pi,
    Rcpp::Named("M2_pi") = M2_pi
  );
}
