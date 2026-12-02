#include <cmath>
#include <string>
#include <vector>
#include <algorithm>

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using namespace arma;

#define IS_RCPP_BUILD
#include "TMB/include/raster_helpers.hpp"

// Closed-form 2x2 lower Cholesky factor L of symmetric [[s00, s01], [s01, s11]],
// with symmetric 2x2 eigendecomposition fallback when floating-point truncation makes
// the matrix slightly non-positive-definite (produces exact L*z or V*sqrt(D)*z).
struct BivFactor {
  double a00, a01, a10, a11;
};

static inline BivFactor factor_2x2(double s00, double s01, double s11) {
  BivFactor F;
  if (s00 > 0.0) {
    double l00 = std::sqrt(s00);
    double l10 = s01 / l00;
    double rem = s11 - l10 * l10;
    if (rem >= 0.0) {
      F.a00 = l00; F.a01 = 0.0;
      F.a10 = l10; F.a11 = std::sqrt(rem);
      return F;
    }
    if (rem > -1e-12 * std::max(s11, 1.0)) {
      F.a00 = l00; F.a01 = 0.0;
      F.a10 = l10; F.a11 = 0.0;
      return F;
    }
  }
  // Symmetric 2x2 eigendecomposition fallback
  double tr = s00 + s11;
  double diff = s00 - s11;
  double disc = std::sqrt(diff * diff + 4.0 * s01 * s01);
  double lam1 = 0.5 * (tr - disc);
  double lam2 = 0.5 * (tr + disc);
  double sl1 = lam1 > 0.0 ? std::sqrt(lam1) : 0.0;
  double sl2 = lam2 > 0.0 ? std::sqrt(lam2) : 0.0;
  double c, s;
  if (std::fabs(s01) < 1e-15 * std::max(std::fabs(s00), std::fabs(s11))) {
    if (s00 <= s11) { c = 1.0; s = 0.0; }
    else { c = 0.0; s = 1.0; }
  } else {
    double v0 = lam1 - s11, v1 = s01;
    double norm = std::hypot(v0, v1);
    c = v0 / norm; s = v1 / norm;
  }
  // Eigenvectors: [c, -s; s, c] -> A = V * diag(sl1, sl2)
  F.a00 = c * sl1; F.a01 = -s * sl2;
  F.a10 = s * sl1; F.a11 =  c * sl2;
  return F;
}

// Stack-only bivariate draws preserving exact R RNG call order.
static inline void draw_biv_norm(double mx, double my, double s00, double s01, double s11,
                                 double& ox, double& oy) {
  const double z0 = R::rnorm(0.0, 1.0);
  const double z1 = R::rnorm(0.0, 1.0);
  const BivFactor F = factor_2x2(s00, s01, s11);
  ox = mx + F.a00 * z0 + F.a01 * z1;
  oy = my + F.a10 * z0 + F.a11 * z1;
}

static inline void draw_biv_t(double mx, double my, double s00, double s01, double s11, double df,
                              double& ox, double& oy) {
  double y0, y1;
  draw_biv_norm(0.0, 0.0, s00, s01, s11, y0, y1);
  const double u = R::rchisq(df);
  const double sc = std::sqrt(df / u);
  ox = mx + y0 * sc;
  oy = my + y1 * sc;
}

static inline void draw_biv_hyp(double mx, double my, double s00, double s01, double s11, double k,
                                double& ox, double& oy) {
  const double k2 = k * k;
  const double t = (R::unif_rand() < k2 / (k2 + 1.0)) ? R::rexp(1.0 / k2) : R::rgamma(2.0, 1.0 / k2);
  const double s = 1.0 + t;
  const double d = k * std::sqrt(s * s - 1.0);
  const double ph = R::runif(0.0, 2.0 * M_PI);
  const double z0 = d * std::cos(ph);
  const double z1 = d * std::sin(ph);
  const BivFactor F = factor_2x2(s00, s01, s11);
  ox = mx + F.a00 * z0 + F.a01 * z1;
  oy = my + F.a10 * z0 + F.a11 * z1;
}

// ---------------------------------------------------------------------------
// Track simulator.
//
// Animals are simulated independently, so with OpenMP (ncores > 1) they are distributed over threads.
// R's RNG is not thread safe, and the R API must not be called from a thread.  Therefore:
//   * all standard normal draws of an animal are made serially from R's RNG before the parallel loop,
//     in exactly the order of the serial algorithm (per animal: 2 initial-velocity draws, then 2
//     (overdamped) or 4 (underdamped) draws per step; animals in order).  The parallel loop only runs
//     the deterministic recursion, so the result is bit-identical for any ncores;
//   * the parallel loop works on plain C++ buffers (no Rcpp objects are created or modified), and an
//     error (position out of bounds, failed decomposition) is stored and re-thrown after the loop, for
//     the first failing animal.
// Animals are processed in batches of ncores, so at most ncores animals' draws are held at a time.
// ---------------------------------------------------------------------------
namespace {

struct SimTrack {
  const double* dt;    // time steps (length nsteps)
  int nsteps;
  const double* pen;   // barrier penalty: length 1 (all steps) or nsteps
  int npen;
  double x0, y0;       // initial position
  size_t start;        // first output row
};

struct SimOut {
  std::vector<double> id, time, dt, mux, muy, velx, vely;
  explicit SimOut(size_t n) : id(n), time(n), dt(n), mux(n), muy(n), velx(n), vely(n) {}
};

struct DynCovInfo {
  double beta;
  int dyn_offset;      // starting layer index in dyn_spline
  int z_offset;        // starting index in dyn_z_values
  int n_zvals;
};

struct SimEnv {
  int model;
  double gamma, sigma;
  // Static covariates are linearly pre-combined (weighted by beta) into a single spline layer.
  langevin_raster::SplinePtr static_spline;
  bool has_static = false;
  // Dynamic covariates (if any) are kept in dyn_spline with plain C++ metadata (thread safe).
  langevin_raster::SplinePtr dyn_spline;
  std::vector<DynCovInfo> dyn_covs;
  std::vector<double> dyn_z_values;
  langevin_raster::SplinePtr barrier_spline;
  double xmin, xmax, ymin, ymax;
};

inline int draws_per_step(int model) { return model == 1 ? 4 : 2; }

std::string bounds_message(double x, double y, int animal_id, double time, const SimEnv& E) {
  return "Position out of bounds for animal " + std::to_string(animal_id) +
    " at time " + std::to_string(time) +
    "\nPosition: (" + std::to_string(x) + ", " + std::to_string(y) + ")" +
    "\nBounds: x[" + std::to_string(E.xmin) + ", " + std::to_string(E.xmax) + "]" +
    " y[" + std::to_string(E.ymin) + ", " + std::to_string(E.ymax) + "]";
}
inline bool out_of_bounds(double x, double y, const SimEnv& E) {
  return x < E.xmin || x > E.xmax || y < E.ymin || y > E.ymax;
}

// Simulate one animal from its pre-drawn standard normals z.  Thread safe (no R API, no RNG, writes
// only rows [tr.start, tr.start + nsteps] of the output).  Returns "" or an error message.
std::string sim_one_track(int i, const SimTrack& tr, const double* z, const SimEnv& E, SimOut& O) {
  const size_t s0 = tr.start;
  const double sigma = E.sigma, gamma = E.gamma, s2 = sigma * sigma;
  const double sd_v0 = sigma / std::sqrt(2.0 * gamma);
  size_t iz = 0;

  // Initialize first observation (R::rnorm(mu, sd) is mu + sd * norm_rand())
  O.id[s0] = i + 1;
  O.time[s0] = 0;
  O.dt[s0] = 0;
  O.mux[s0] = tr.x0;
  O.muy[s0] = tr.y0;
  O.velx[s0] = 0.0 + sd_v0 * z[iz++];
  O.vely[s0] = 0.0 + sd_v0 * z[iz++];

  // Reusable scratch buffers for dynamic covariates (zero allocations inside time loop).
  const size_t n_dyn = E.dyn_covs.size();
  std::vector<int> dyn_lay;
  std::vector<double> dyn_w, dyn_out;
  if (n_dyn > 0) {
    dyn_lay.reserve(2 * n_dyn);
    dyn_w.reserve(2 * n_dyn);
    dyn_out.resize(4 * n_dyn);
  }
  const int zero_lay = 0;

  // Cached per-dt transition quantities (recomputed only when dt_step changes).
  double prev_dt = -1.0;
  double c_drift = 0.0, sd_od = 0.0;
  double exp_gdt = 0.0, term1 = 0.0, cB = 0.0, cV = 0.0;
  BivFactor F_ud{0.0, 0.0, 0.0, 0.0};

  for (int t = 1; t <= tr.nsteps; t++) {
    const size_t idx = s0 + t;
    const double dt_step = tr.dt[t - 1];
    const double x_prev = O.mux[idx - 1];
    const double y_prev = O.muy[idx - 1];
    const double t_prev = O.time[idx - 1];

    O.id[idx] = i + 1;
    O.time[idx] = t_prev + dt_step;
    O.dt[idx] = dt_step;

    // Force vector h = sum_c beta_c grad S_c - lambda grad B
    double h0 = 0.0, h1 = 0.0;
    if (E.has_static) {
      double gs[2];
      E.static_spline->eval_jet(&zero_lay, 1, x_prev, y_prev, 1, 1, gs);
      h0 = gs[0];
      h1 = gs[1];
    }
    if (n_dyn > 0) {
      dyn_lay.clear();
      dyn_w.clear();
      for (size_t d = 0; d < n_dyn; d++) {
        const DynCovInfo& dc = E.dyn_covs[d];
        const double* zv = E.dyn_z_values.data() + dc.z_offset;
        const int nz = dc.n_zvals;
        if (t_prev <= zv[0]) {
          dyn_lay.push_back(dc.dyn_offset);
          dyn_w.push_back(dc.beta);
        } else if (t_prev >= zv[nz - 1]) {
          dyn_lay.push_back(dc.dyn_offset + nz - 1);
          dyn_w.push_back(dc.beta);
        } else {
          int lo = 0, hi = nz - 1;
          while (hi - lo > 1) {
            int mid = lo + (hi - lo) / 2;
            if (zv[mid] <= t_prev) lo = mid; else hi = mid;
          }
          const double w = (t_prev - zv[lo]) / (zv[lo + 1] - zv[lo]);
          dyn_lay.push_back(dc.dyn_offset + lo);
          dyn_w.push_back(dc.beta * (1.0 - w));
          dyn_lay.push_back(dc.dyn_offset + lo + 1);
          dyn_w.push_back(dc.beta * w);
        }
      }
      const int nl = (int) dyn_lay.size();
      E.dyn_spline->eval_jet(dyn_lay.data(), nl, x_prev, y_prev, 1, 1, dyn_out.data());
      for (int l = 0; l < nl; l++) {
        h0 += dyn_w[l] * dyn_out[2 * l];
        h1 += dyn_w[l] * dyn_out[2 * l + 1];
      }
    }

    // --- BARRIER PENALTY FORCE ---
    const double lambda_t = tr.npen > 1 ? tr.pen[t - 1] : tr.pen[0];
    if (lambda_t > 0.0 && E.barrier_spline) {
      double gb[2];
      langevin_raster::barrier_potential_jet(*E.barrier_spline, x_prev, y_prev, 1, gb);
      h0 -= lambda_t * gb[0];
      h1 -= lambda_t * gb[1];
    }

    if (E.model == 0) {  // overdamped Langevin
      if (dt_step != prev_dt) {
        c_drift = 0.5 * s2 * dt_step;
        sd_od = sigma * std::sqrt(dt_step);
        prev_dt = dt_step;
      }
      const double nx = x_prev + c_drift * h0 + sd_od * z[iz++];
      const double ny = y_prev + c_drift * h1 + sd_od * z[iz++];
      if (out_of_bounds(nx, ny, E)) return bounds_message(nx, ny, i + 1, O.time[idx], E);
      O.mux[idx] = nx;
      O.muy[idx] = ny;

    } else {  // underdamped Langevin
      if (dt_step != prev_dt) {
        const double gdt = gamma * dt_step;
        const double em1_gdt = std::expm1(-gdt);
        exp_gdt = 1.0 + em1_gdt;
        const double em1_2gdt = em1_gdt * (2.0 + em1_gdt);
        term1 = -em1_gdt / gamma;
        cB = (s2 / gamma) * (dt_step - term1);
        cV = s2 * term1;
        const double var_x = (s2 / (gamma * gamma)) * (2.0 * gdt + 4.0 * em1_gdt - em1_2gdt);
        const double var_v = -s2 * em1_2gdt;
        const double cov_xv = (s2 / gamma) * (em1_gdt * em1_gdt);
        F_ud = factor_2x2(var_x, cov_xv, var_v);
        prev_dt = dt_step;
      }
      const double vx_prev = O.velx[idx - 1];
      const double vy_prev = O.vely[idx - 1];
      const double m0 = x_prev + vx_prev * term1 + h0 * cB;
      const double m1 = vx_prev * exp_gdt + h0 * cV;
      const double m2 = y_prev + vy_prev * term1 + h1 * cB;
      const double m3 = vy_prev * exp_gdt + h1 * cV;

      const double z0 = z[iz++], z1 = z[iz++], z2 = z[iz++], z3 = z[iz++];
      const double nx  = m0 + F_ud.a00 * z0 + F_ud.a01 * z1;
      const double nvx = m1 + F_ud.a10 * z0 + F_ud.a11 * z1;
      const double ny  = m2 + F_ud.a00 * z2 + F_ud.a01 * z3;
      const double nvy = m3 + F_ud.a10 * z2 + F_ud.a11 * z3;

      if (out_of_bounds(nx, ny, E)) return bounds_message(nx, ny, i + 1, O.time[idx], E);
      O.mux[idx] = nx;
      O.velx[idx] = nvx;
      O.muy[idx] = ny;
      O.vely[idx] = nvy;
    }
  }
  return std::string();
}

int sim_threads(int ncores) {
#ifdef _OPENMP
  return ncores > 1 ? ncores : 1;
#else
  (void) ncores;
  return 1;
#endif
}

void sim_all_tracks(const std::vector<SimTrack>& tracks, const SimEnv& E, int ncores, SimOut& O) {
  const int n = (int) tracks.size();
  const int nthr = sim_threads(ncores);
  const int k = draws_per_step(E.model);
  for (int b0 = 0; b0 < n; b0 += nthr) {
    const int b1 = std::min(n, b0 + nthr);
    // Serial draws from R's RNG, in animal order
    std::vector<size_t> zoff(b1 - b0 + 1, 0);
    for (int i = b0; i < b1; i++) zoff[i - b0 + 1] = zoff[i - b0] + 2 + (size_t) tracks[i].nsteps * k;
    std::vector<double> z(zoff.back());
    for (size_t j = 0; j < z.size(); j++) z[j] = norm_rand();
    std::vector<std::string> err(b1 - b0);
#ifdef _OPENMP
    const int nt = std::min(nthr, b1 - b0);
#pragma omp parallel for num_threads(nt) schedule(static)
#endif
    for (int i = b0; i < b1; i++) {
      try {
        err[i - b0] = sim_one_track(i, tracks[i], z.data() + zoff[i - b0], E, O);
      } catch (std::exception& e) {
        err[i - b0] = std::string("simulation failed for animal ") + std::to_string(i + 1) + ": " + e.what();
      } catch (...) {
        err[i - b0] = std::string("simulation failed for animal ") + std::to_string(i + 1);
      }
    }
    for (int i = b0; i < b1; i++) if (!err[i - b0].empty()) throw Rcpp::exception(err[i - b0].c_str());
  }
}

// Common set-up of simulate_langevin_cpp / simulate_langevin_tracks_cpp (serial; R API allowed).
// Pre-combines all static covariates into a single weighted spline layer before prefiltering,
// reducing both startup prefiltering and per-step spline evaluations from n_covs to 1.
void sim_setup(SimEnv& E, int model, double gamma, double sigma, const NumericVector& beta, const List& raster_data,
               const NumericMatrix& barrier_dist, bool any_barrier, int spline_degree, double barrier_onset) {
  NumericVector raster_extent = raster_data["raster_extent"];
  NumericVector raster_resolution = raster_data["raster_resolution"];
  NumericVector raster_vals = raster_data["raster_vals"];
  NumericVector all_z_values = raster_data["all_z_values"];
  IntegerVector n_zvals_cov = raster_data["n_zvals_cov"];
  IntegerVector cov_offset = raster_data["cov_offset"];
  const int n_covs = raster_data["n_covs"];

  E.model = model;
  E.gamma = gamma;
  E.sigma = sigma;
  E.xmin = raster_extent[0]; E.xmax = raster_extent[1];
  E.ymin = raster_extent[2]; E.ymax = raster_extent[3];
  if (beta.size() < n_covs) stop("beta must have one value per covariate.");
  if (spline_degree != 1 && spline_degree != 3 && spline_degree != 5) stop("spline_degree must be 1, 3 or 5.");

  const double resx = raster_resolution[0], resy = raster_resolution[1];
  const int ncol = static_cast<int>(std::round((E.xmax - E.xmin) / resx));
  const int nrow = static_cast<int>(std::round((E.ymax - E.ymin) / resy));
  const size_t lsz = (size_t) nrow * ncol;
  const double* rv_ptr = REAL(raster_vals);

  // Partition covariates into static (pre-combined into 1 layer) vs dynamic.
  E.has_static = false;
  std::vector<double> static_comb;
  int dyn_layers_total = 0;
  for (int c = 0; c < n_covs; c++) {
    if (n_zvals_cov[c] <= 1) {
      const double bc = beta[c];
      if (!E.has_static) {
        static_comb.assign(lsz, 0.0);
        E.has_static = true;
      }
      if (bc != 0.0) {
        const double* src = rv_ptr + (size_t) cov_offset[c] * lsz;
        for (size_t k = 0; k < lsz; k++) static_comb[k] += bc * src[k];
      }
    } else {
      dyn_layers_total += n_zvals_cov[c];
    }
  }

  if (E.has_static) {
    auto tab = std::make_shared<langevin_raster::SplineTable>();
    tab->degree = spline_degree;
    tab->resx = resx; tab->resy = resy;
    tab->xmin = E.xmin; tab->ymax = E.ymax;
    tab->ncol = ncol; tab->nrow = nrow;
    tab->nlayer = 1;
    tab->clamp = false;
    tab->onset = 0.0;
    tab->init_scales();
    tab->coef.swap(static_comb);
    tab->prefilter();
    E.static_spline = tab;
  }

  if (dyn_layers_total > 0) {
    auto dtab = std::make_shared<langevin_raster::SplineTable>();
    dtab->degree = spline_degree;
    dtab->resx = resx; dtab->resy = resy;
    dtab->xmin = E.xmin; dtab->ymax = E.ymax;
    dtab->ncol = ncol; dtab->nrow = nrow;
    dtab->nlayer = dyn_layers_total;
    dtab->clamp = false;
    dtab->onset = 0.0;
    dtab->init_scales();
    dtab->coef.resize((size_t) dyn_layers_total * lsz);

    E.dyn_covs.clear();
    E.dyn_z_values.clear();
    int cur_layer = 0;
    for (int c = 0; c < n_covs; c++) {
      const int nz = n_zvals_cov[c];
      if (nz <= 1) continue;
      const int off = cov_offset[c];
      DynCovInfo info;
      info.beta = beta[c];
      info.dyn_offset = cur_layer;
      info.z_offset = (int) E.dyn_z_values.size();
      info.n_zvals = nz;
      E.dyn_covs.push_back(info);
      for (int k = 0; k < nz; k++) E.dyn_z_values.push_back(all_z_values[off + k]);
      const double* src = rv_ptr + (size_t) off * lsz;
      std::memcpy(dtab->coef.data() + (size_t) cur_layer * lsz, src, (size_t) nz * lsz * sizeof(double));
      cur_layer += nz;
    }
    dtab->prefilter();
    E.dyn_spline = dtab;
  }

  if (any_barrier) {
    arma::mat barrier_dist_arma(const_cast<double*>(REAL(barrier_dist)),
                                barrier_dist.nrow(), barrier_dist.ncol(), false);
    E.barrier_spline = build_barrier_spline(barrier_dist_arma, raster_resolution, raster_extent,
                                            spline_degree, barrier_onset);
  }
}

DataFrame sim_output(int model, SimOut& O) {
  NumericVector ID(O.id.begin(), O.id.end()), time(O.time.begin(), O.time.end()), dt(O.dt.begin(), O.dt.end()),
    mu_x(O.mux.begin(), O.mux.end()), mu_y(O.muy.begin(), O.muy.end());
  if (model == 0) {
    return DataFrame::create(Named("id") = ID, Named("date") = time, Named("dt") = dt,
                             Named("mu.x") = mu_x, Named("mu.y") = mu_y);
  }
  NumericVector velx(O.velx.begin(), O.velx.end()), vely(O.vely.begin(), O.vely.end());
  return DataFrame::create(Named("id") = ID, Named("date") = time, Named("dt") = dt,
                           Named("mu.x") = mu_x, Named("mu.y") = mu_y,
                           Named("vel.x") = velx, Named("vel.y") = vely);
}

} // namespace

// [[Rcpp::export]]
DataFrame simulate_langevin_cpp(int model,
                                int nbAnimals,
                                int obsPerAnimal,
                                NumericVector dt_vec,
                                double gamma,
                                double sigma,
                                NumericVector beta,
                                List raster_data,
                                NumericMatrix initialPosition,
                                NumericMatrix barrier_dist,
                                NumericVector barrier_penalty,
                                int spline_degree = 5,
                                double barrier_onset = 0.0,
                                int ncores = 1) {
  // barrier_penalty: length 1 (same lambda on every step) or length(dt_vec) (lambda for each step,
  // e.g. the stability limit at that step's dt for lambda = "tied")
  // ncores: number of OpenMP threads (animals are simulated in parallel); 1 if compiled without OpenMP.
  if (obsPerAnimal != dt_vec.size()) stop("obsPerAnimal must equal length(dt_vec).");
  if (initialPosition.nrow() < nbAnimals) stop("initialPosition must have nbAnimals rows.");
  if (barrier_penalty.size() < 1) stop("barrier_penalty must have length 1 or length(dt_vec).");
  bool any_barrier = false;
  for (int k = 0; k < barrier_penalty.size(); k++) if (barrier_penalty[k] > 0.0) any_barrier = true;
  const bool per_step_penalty = barrier_penalty.size() > 1;
  if (per_step_penalty && barrier_penalty.size() != dt_vec.size()) stop("barrier_penalty must have length 1 or length(dt_vec).");

  SimEnv E;
  NumericVector raster_extent = raster_data["raster_extent"];
  E.xmin = raster_extent[0]; E.xmax = raster_extent[1]; E.ymin = raster_extent[2]; E.ymax = raster_extent[3];
  // Check initial positions
  for (int i = 0; i < nbAnimals; i++)
    if (out_of_bounds(initialPosition(i,0), initialPosition(i,1), E))
      throw Rcpp::exception(bounds_message(initialPosition(i,0), initialPosition(i,1), i + 1, 0.0, E).c_str());

  sim_setup(E, model, gamma, sigma, beta, raster_data, barrier_dist, any_barrier, spline_degree, barrier_onset);

  const int n_points = obsPerAnimal + 1;
  std::vector<SimTrack> tracks(nbAnimals);
  for (int i = 0; i < nbAnimals; i++) {
    SimTrack& tr = tracks[i];
    tr.dt = dt_vec.begin(); tr.nsteps = obsPerAnimal;
    tr.pen = barrier_penalty.begin(); tr.npen = barrier_penalty.size();
    tr.x0 = initialPosition(i,0); tr.y0 = initialPosition(i,1);
    tr.start = (size_t) i * n_points;
  }
  SimOut O((size_t) nbAnimals * n_points);
  sim_all_tracks(tracks, E, ncores, O);
  return sim_output(model, O);
}

// Several tracks with their own time steps and barrier penalties (used by simLangevin.fitLangevin).
// Equivalent to calling simulate_langevin_cpp(nbAnimals = 1) for each track in turn (same draws in the
// same order), but the tracks can be simulated in parallel.  Track i has id i + 1.
// [[Rcpp::export]]
DataFrame simulate_langevin_tracks_cpp(int model,
                                       List dt_list,
                                       List penalty_list,
                                       double gamma,
                                       double sigma,
                                       NumericVector beta,
                                       List raster_data,
                                       NumericMatrix initialPosition,
                                       NumericMatrix barrier_dist,
                                       int spline_degree = 5,
                                       double barrier_onset = 0.0,
                                       int ncores = 1) {
  const int n = dt_list.size();
  if (penalty_list.size() != n) stop("dt_list and penalty_list must have the same length.");
  if (initialPosition.nrow() < n) stop("initialPosition must have one row per track.");
  std::vector<NumericVector> dts(n), pens(n);
  bool any_barrier = false;
  for (int i = 0; i < n; i++) {
    dts[i] = as<NumericVector>(dt_list[i]);
    pens[i] = as<NumericVector>(penalty_list[i]);
    if (pens[i].size() < 1 || (pens[i].size() > 1 && pens[i].size() != dts[i].size()))
      stop("each barrier penalty must have length 1 or the length of its time steps.");
    for (int k = 0; k < pens[i].size(); k++) if (pens[i][k] > 0.0) any_barrier = true;
  }
  SimEnv E;
  NumericVector raster_extent = raster_data["raster_extent"];
  E.xmin = raster_extent[0]; E.xmax = raster_extent[1]; E.ymin = raster_extent[2]; E.ymax = raster_extent[3];
  for (int i = 0; i < n; i++)
    if (out_of_bounds(initialPosition(i,0), initialPosition(i,1), E))
      throw Rcpp::exception(bounds_message(initialPosition(i,0), initialPosition(i,1), i + 1, 0.0, E).c_str());

  sim_setup(E, model, gamma, sigma, beta, raster_data, barrier_dist, any_barrier, spline_degree, barrier_onset);

  std::vector<SimTrack> tracks(n);
  size_t start = 0;
  for (int i = 0; i < n; i++) {
    SimTrack& tr = tracks[i];
    tr.dt = dts[i].begin(); tr.nsteps = dts[i].size();
    tr.pen = pens[i].begin(); tr.npen = pens[i].size();
    tr.x0 = initialPosition(i,0); tr.y0 = initialPosition(i,1);
    tr.start = start;
    start += (size_t) tr.nsteps + 1;
  }
  SimOut O(start);
  sim_all_tracks(tracks, E, ncores, O);
  return sim_output(model, O);
}

// Number of processors available to OpenMP (0 if the package was compiled without OpenMP).
// [[Rcpp::export]]
int lssm_omp_num_procs() {
#ifdef _OPENMP
  return omp_get_num_procs();
#else
  return 0;
#endif
}

// [[Rcpp::export]]
List measurementError_rcpp(DataFrame data,
                           double smaj_sd,
                           double smin_sd,
                           NumericVector eor,
                           double psi,
                           IntegerVector obs_dist,
                           NumericVector df,
                           bool knownError = false,
                           bool ell_power = false,
                           double psi_maj = 1.0,
                           double b_maj = 1.0,
                           double b_min = 1.0,
                           double ref_maj = 0.0,
                           double ref_min = 0.0) {
  // obs_dist: distribution of each observation (0 Gaussian, 1 t, 2 Huber; length n, or 1 = shared)
  // df: shape parameter (df or k) of each observation (length n, or 1 = shared)
  // ell_power: effective axes psi_maj * ref_maj * (smaj / ref_maj)^b_maj and psi * ref_min * (smin / ref_min)^b_min;
  // reference lengths <= 0 are replaced by the geometric means of the axes

  int n = data.nrows();
  NumericVector M_rand(n);
  NumericVector m_rand(n);
  NumericVector c_rand(n);

  NumericVector mux = data["mu.x"];
  NumericVector muy = data["mu.y"];

  // Initialize new positions. If knownError=true and an earlier step already
  // generated x/y, preserve them. Otherwise start from true locations.
  NumericVector new_mux;
  NumericVector new_muy;
  if (data.containsElementNamed("x")) {
    new_mux = clone(as<NumericVector>(data["x"]));
    new_muy = clone(as<NumericVector>(data["y"]));
  } else {
    new_mux = clone(mux);
    new_muy = clone(muy);
  }

  if (knownError) {
    NumericVector orig_smaj = data["smaj"];
    NumericVector orig_smin = data["smin"];
    NumericVector orig_eor = data["eor"];

    for(int i = 0; i < n; i++) {
      M_rand[i] = orig_smaj[i];
      m_rand[i] = orig_smin[i];
      c_rand[i] = NumericVector::is_na(orig_eor[i]) ? NA_REAL : orig_eor[i];
    }
  } else {
    const double deg2rad = M_PI / 180.0;
    for(int i = 0; i < n; i++) {
      M_rand[i] = std::abs(R::rnorm(0.0, smaj_sd));
      m_rand[i] = std::abs(R::rnorm(0.0, smin_sd));
      if(M_rand[i] < m_rand[i]){
        double tmp = M_rand[i];
        M_rand[i] = m_rand[i];
        m_rand[i] = tmp;
      }
      c_rand[i] = R::runif(eor[0], eor[1]) * deg2rad;
    }
  }

  if (ell_power && (ref_maj <= 0.0 || ref_min <= 0.0)) {
    double lM = 0.0, lm = 0.0;
    int nk = 0;
    for(int i = 0; i < n; i++) {
      if (NumericVector::is_na(M_rand[i]) || NumericVector::is_na(m_rand[i])) continue;
      lM += std::log(M_rand[i]); lm += std::log(m_rand[i]); nk++;
    }
    if (nk > 0) {
      if (ref_maj <= 0.0) ref_maj = std::exp(lM / nk);
      if (ref_min <= 0.0) ref_min = std::exp(lm / nk);
    }
  }

  const bool single_df = (df.size() == 1);
  const bool single_dist = (obs_dist.size() == 1);

  // Apply measurement error (stack-only closed-form 2x2 Cholesky, single sin/cos per row)
  for(int i = 0; i < n; i++) {
    if (NumericVector::is_na(M_rand[i])) continue;

    double Ma = M_rand[i];
    double ma = m_rand[i] * psi;
    if (ell_power) {
      Ma = psi_maj * ref_maj * std::pow(M_rand[i] / ref_maj, b_maj);
      ma = psi * ref_min * std::pow(m_rand[i] / ref_min, b_min);
    }
    const double sc_sin = std::sin(c_rand[i]);
    const double sc_cos = std::cos(c_rand[i]);
    const double s2c = sc_sin * sc_sin;
    const double c2c = sc_cos * sc_cos;
    const double M2 = 0.5 * Ma * Ma;
    const double m2 = 0.5 * ma * ma;

    const double s00 = M2 * s2c + m2 * c2c;
    const double s11 = M2 * c2c + m2 * s2c;
    const double s01 = (M2 - m2) * sc_cos * sc_sin;

    const double df_i = single_df ? df[0] : df[i];
    const int dist_i = single_dist ? obs_dist[0] : obs_dist[i];
    double ox, oy;
    if(dist_i == 1) draw_biv_t(mux[i], muy[i], s00, s01, s11, df_i, ox, oy);
    else if(dist_i == 2) draw_biv_hyp(mux[i], muy[i], s00, s01, s11, df_i, ox, oy);
    else draw_biv_norm(mux[i], muy[i], s00, s01, s11, ox, oy);

    new_mux[i] = ox;
    new_muy[i] = oy;
  }

  if (knownError) {
    return List::create(Named("x") = new_mux, Named("y") = new_muy);
  } else {
    return List::create(Named("x") = new_mux, Named("y") = new_muy,
                        Named("smaj") = M_rand, Named("smin") = m_rand, Named("eor") = c_rand);
  }
}

// [[Rcpp::export]]
List measurementError_LS_rcpp(DataFrame data,
                              double x_sd,
                              double y_sd,
                              NumericVector tau_x,
                              NumericVector tau_y,
                              double rho_o,
                              IntegerVector obs_dist,
                              NumericVector df,
                              bool knownError = false) {
  // tau_x, tau_y, obs_dist, df: values for each observation (length n, or 1 = shared)

  int n = data.nrows();
  NumericVector mux = data["mu.x"];
  NumericVector muy = data["mu.y"];

  NumericVector obs_x;
  NumericVector obs_y;
  if (data.containsElementNamed("x")) {
    obs_x = clone(as<NumericVector>(data["x"]));
    obs_y = clone(as<NumericVector>(data["y"]));
  } else {
    obs_x = clone(mux);
    obs_y = clone(muy);
  }

  NumericVector x_err_vec(n);
  NumericVector y_err_vec(n);

  if (knownError) {
    x_err_vec = data["x.err"];
    y_err_vec = data["y.err"];
  } else {
    for(int i = 0; i < n; i++) {
      x_err_vec[i] = std::abs(R::rnorm(0.0, x_sd));
      y_err_vec[i] = std::abs(R::rnorm(0.0, y_sd));
    }
  }

  const bool single_tx = (tau_x.size() == 1);
  const bool single_ty = (tau_y.size() == 1);
  const bool single_df = (df.size() == 1);
  const bool single_dist = (obs_dist.size() == 1);

  for(int i = 0; i < n; i++) {
    if (NumericVector::is_na(x_err_vec[i])) continue;

    const double s = (single_tx ? tau_x[0] : tau_x[i]) * x_err_vec[i];
    const double q = (single_ty ? tau_y[0] : tau_y[i]) * y_err_vec[i];
    const double df_i = single_df ? df[0] : df[i];
    const int dist_i = single_dist ? obs_dist[0] : obs_dist[i];

    const double s00 = s * s;
    const double s11 = q * q;
    const double s01 = s * q * rho_o;

    double ox, oy;
    if(dist_i == 1) draw_biv_t(mux[i], muy[i], s00, s01, s11, df_i, ox, oy);
    else if(dist_i == 2) draw_biv_hyp(mux[i], muy[i], s00, s01, s11, df_i, ox, oy);
    else draw_biv_norm(mux[i], muy[i], s00, s01, s11, ox, oy);

    obs_x[i] = ox;
    obs_y[i] = oy;
  }

  if (knownError) {
    return List::create(Named("x") = obs_x, Named("y") = obs_y);
  } else {
    return List::create(Named("x") = obs_x, Named("y") = obs_y,
                        Named("x.err") = x_err_vec, Named("y.err") = y_err_vec);
  }
}

// [[Rcpp::export]]
NumericVector extract_sdf_rcpp(NumericMatrix pts,
                               NumericMatrix barrier_dist,
                               NumericVector raster_extent,
                               NumericVector raster_resolution) {
  int n = pts.nrow();
  NumericVector out(n);
  // Zero-copy Armadillo view over R's column-major NumericMatrix
  const arma::mat grid(const_cast<double*>(REAL(barrier_dist)),
                       barrier_dist.nrow(), barrier_dist.ncol(), false);
  for(int i = 0; i < n; i++) {
    out[i] = get_bilinear_val(pts(i,0), pts(i,1), grid, raster_extent, raster_resolution);
  }
  return out;
}
