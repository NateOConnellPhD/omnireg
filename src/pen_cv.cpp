// R interface of repeated cross-validation on the penalized engine: fold assignment, curves and
// slopes over many partitions, and the status knots of a path (see pen_cv.h).
#include "pen_cv.h"
#include <memory>
#include <functional>
#include <mutex>
#include <thread>
#include <atomic>

using namespace Rcpp;
using namespace penr;

// Balanced random partitions into K folds, R columns, drawn with R's random number generator. With
// strata, observations are ordered by stratum (in random order) and randomly within stratum, and
// fold labels are dealt in a random cyclic order.
// [[Rcpp::export]]
IntegerMatrix pen_folds_cpp(int n, int K, int R, IntegerVector strata) {
  RNGScope scope;
  IntegerMatrix f(n, R);
  std::vector<int> idx(n), lab(K);
  auto shuffle = [](std::vector<int>& v, int len) {
    for (int i = len - 1; i > 0; --i) {
      int j = static_cast<int>(unif_rand() * (i + 1));
      if (j > i) j = i;
      std::swap(v[i], v[j]);
    }
  };
  const bool strat = strata.size() == n;
  int ns = 0;
  if (strat) for (int i = 0; i < n; ++i) ns = std::max(ns, strata[i] + 1);
  for (int r = 0; r < R; ++r) {
    if (!strat) {
      for (int i = 0; i < n; ++i) idx[i] = i % K + 1;
      shuffle(idx, n);
      for (int i = 0; i < n; ++i) f(i, r) = idx[i];
    } else {
      std::vector<int> order_s(ns);
      for (int s = 0; s < ns; ++s) order_s[s] = s;
      shuffle(order_s, ns);
      std::vector<int> ord;
      ord.reserve(n);
      for (int s : order_s) {
        std::vector<int> mem;
        for (int i = 0; i < n; ++i) if (strata[i] == s) mem.push_back(i);
        shuffle(mem, static_cast<int>(mem.size()));
        ord.insert(ord.end(), mem.begin(), mem.end());
      }
      for (int k = 0; k < K; ++k) lab[k] = k + 1;
      shuffle(lab, K);
      for (int t = 0; t < n; ++t) f(ord[t], r) = lab[t % K];
    }
  }
  return f;
}

static List cv_result_list(const pencv::CVResult& res, int R, int Lfull, int rows, bool with_full) {
  NumericMatrix curves(R, res.L);
  for (int r = 0; r < R; ++r)
    for (int m = 0; m < res.L; ++m) curves(r, m) = res.cur[static_cast<size_t>(r) * Lfull + m];
  List out = List::create(_["curves"] = curves, _["short"] = wrap(res.short_paths), _["maxit"] = wrap(res.maxit_hits));
  const int NS = R > 0 ? static_cast<int>(res.slo.size() / R) : 0;
  NumericMatrix slopes(R, NS), sloss(R, NS);
  for (int r = 0; r < R; ++r)
    for (int q = 0; q < NS; ++q) {
      slopes(r, q) = res.slo[static_cast<size_t>(r) * NS + q];
      sloss(r, q) = res.sval[static_cast<size_t>(r) * NS + q];
    }
  out["slopes"] = slopes;
  out["slope.loss"] = sloss;
  // per fold: losses (each fold's sum over its observations) and weights, partition by partition
  const int K = res.Kmax;
  NumericVector fl(static_cast<R_xlen_t>(R) * K * res.L);
  for (int r = 0; r < R; ++r) for (int k = 0; k < K; ++k) for (int m = 0; m < res.L; ++m)
    fl[(static_cast<R_xlen_t>(r) * K + k) * res.L + m] = res.fcur[(static_cast<size_t>(r) * K + k) * Lfull + m];
  fl.attr("dim") = IntegerVector::create(res.L, K, R);
  out["fold.loss"] = fl;
  out["fold.weight"] = NumericMatrix(K, R, res.fw.begin());
  if (with_full) out["full"] = path_list(res.full, rows, 1);
  return out;
}

static const double* offset_ptr(const NumericVector& o, int n) {
  if (o.size() == 0) return nullptr;
  if (o.size() != n) stop("offset has the wrong length");
  return o.begin();
}

// A cache for the fold-block sums of two-fold partitions, kept between the calls of one search
// [[Rcpp::export]]
SEXP pen_block_cache_new() { return XPtr<pencv::BlockCache>(new pencv::BlockCache(), true); }
// [[Rcpp::export]]
void pen_block_cache_keep(SEXP cache, bool keep) { XPtr<pencv::BlockCache> cp(cache); cp->keep_parts = keep; if (!keep) cp->parts.clear(); }

// Curves on a supplied grid (and exact right slopes at slope_pts); with full = true the full-data
// path on the grid is fitted too.
// [[Rcpp::export]]
List pen_cv_curves_cpp(SEXP x, NumericVector y, NumericVector w, List spec, IntegerMatrix foldid, NumericVector lambda,
                       int nthreads, bool full, NumericVector offset, NumericVector slope_pts, SEXP cache = R_NilValue) {
  const pen::Settings S = read_settings(spec);
  XIn in; read_x(x, in);
  const std::vector<double> ulam(lambda.begin(), lambda.end());
  std::vector<int> fold(foldid.begin(), foldid.end());
  pencv::CVResult res;
  pencv::BlockCache* bc = nullptr;
  if (!Rf_isNull(cache)) { XPtr<pencv::BlockCache> cp(cache); bc = cp.get(); }
  try {
    pencv::cv_run(in, y.begin(), w.begin(), offset_ptr(offset, in.n), S, fold, foldid.ncol(), ulam, nthreads, full ? 1 : 0,
                  0, 1.0, res, std::vector<double>(slope_pts.begin(), slope_pts.end()), bc);
  } catch (Rcpp::internal::InterruptedException&) {
    throw;
  } catch (std::exception& e) {
    stop(e.what());
  }
  return cv_result_list(res, foldid.ncol(), static_cast<int>(ulam.size()), in.p, full);
}

// Curves on the default sequence of the full data, with the full-data path fitted alongside.
// [[Rcpp::export]]
List pen_cv_default_cpp(SEXP x, NumericVector y, NumericVector w, List spec, IntegerMatrix foldid, int nlam, double ratio,
                        int nthreads, NumericVector offset) {
  const pen::Settings S = read_settings(spec);
  XIn in; read_x(x, in);
  std::vector<int> fold(foldid.begin(), foldid.end());
  pencv::CVResult res;
  std::vector<double> grid;
  try {
    const double* off = S.family == pen::GAUSS ? nullptr : offset_ptr(offset, in.n);
    pen::Prob P;
    std::vector<int> rows(in.n);
    std::iota(rows.begin(), rows.end(), 0);
    prepare_rows(in, y.begin(), 1, w.begin(), off, rows, S, P);
    pen::Path probe;
    run_path(P, S, std::vector<double>(), nlam, ratio, nullptr, false, probe,
             [](int, const std::vector<double>&, double) { return false; });
    const double scale = (S.family == pen::GAUSS) ? P.ys : 1.0;
    pen::Grid G = pen::make_grid(std::vector<double>(), nlam, ratio, probe.lmax / scale, 1.0);
    grid.resize(G.lam.size());
    for (size_t k = 0; k < G.lam.size(); ++k) grid[k] = G.lam[k] * scale;
    pencv::cv_run(in, y.begin(), w.begin(), off, S, fold, foldid.ncol(), grid, nthreads, 2, nlam, ratio, res);
  } catch (Rcpp::internal::InterruptedException&) {
    throw;
  } catch (std::exception& e) {
    stop(e.what());
  }
  List out = cv_result_list(res, foldid.ncol(), static_cast<int>(grid.size()), in.p, true);
  out["grid"] = wrap(std::vector<double>(grid.begin(), grid.begin() + res.L));
  return out;
}

// Status knots of the full-data path. scan holds decreasing penalties. Dense problems without
// limits are followed exactly from the first scan penalty to the last: the squared-error lasso by
// its affine pieces (LassoPath), other losses and the elastic net by Newton's method on each smooth
// piece (GlmFollow); the scan points then serve only as restart points if a stretch cannot be
// followed. Otherwise (and on such a stretch), between consecutive scan penalties whose solutions
// differ in configuration (which coefficients are zero, their signs, which sit at a limit) the
// interval is halved, geometrically, until it is shorter than tol times its upper end; every
// coefficient whose zero/nonzero status differs across that short interval is recorded there. The
// scan runs in fixed chunks and the intervals are divided in parallel, so the knots do not depend on
// the number of threads.
// [[Rcpp::export]]
List pen_knots_cpp(SEXP x, NumericVector y, NumericVector w, List spec, NumericVector offset, NumericVector scan,
                   double tol, int maxdepth, int nthreads) {
  const pen::Settings S = read_settings(spec);
  XIn in; read_x(x, in);
  std::vector<int> kvar, kabove, kbelow;
  std::vector<double> klam;
  std::atomic<int> nsolve(0);
  int nhom_out = 0, nfall_out = 0;
  try {
    pen::Prob P;
    std::vector<int> rows(in.n);
    std::iota(rows.begin(), rows.end(), 0);
    prepare_rows(in, y.begin(), 1, w.begin(), S.family == pen::GAUSS ? nullptr : offset_ptr(offset, in.n), rows, S, P);
    const int p = in.p;
    const double ysc = S.family == pen::GAUSS ? P.ys : 1.0;
    std::vector<double> lo, hi;
    pen::std_limits(P, S, lo, hi, ysc);
    struct Sol {
      std::vector<double> b;
      double b0 = 0.0, lam = 0.0;
      std::vector<signed char> cfg;
    };
    typedef std::vector<std::vector<double>> Memo;   // squared error: cross-products kept across the solves
    auto solve = [&](double lam, const Sol* from, Memo& memo) {
      Sol s;
      s.lam = lam;
      pen::Path pth;
      auto cb = [&](int, const std::vector<double>& b, double b0) { s.b = b; s.b0 = b0; return true; };
      const std::vector<double> ul(1, lam);
      if (from) {
        pen::Start st;
        st.b = from->b; st.b0.assign(1, from->b0); st.lam = from->lam / ysc;
        run_path(P, S, ul, 1, 1.0, &st, false, pth, cb, nullptr, &memo);
      } else {
        run_path(P, S, ul, 1, 1.0, nullptr, false, pth, cb, nullptr, &memo);
      }
      ++nsolve;
      if (pth.nfit < 1 || static_cast<int>(s.b.size()) < p)
        throw std::runtime_error("a fit did not converge while locating the status boundaries; increase maxit");
      s.cfg.resize(p);
      for (int q = 0; q < p; ++q) {
        const double v = s.b[q];
        s.cfg[q] = v == 0.0 ? 0 : (v == hi[q] ? 3 : (v == lo[q] ? -3 : (v > 0.0 ? 1 : -1)));
      }
      return s;
    };
    typedef std::vector<pencv::Knot> Knots;
    std::function<void(const Sol&, const Sol&, int, Memo&, Knots&)> split = [&](const Sol& a, const Sol& b, int depth, Memo& memo, Knots& out) {
      if (a.cfg == b.cfg) return;
      if (a.lam - b.lam <= tol * a.lam || depth >= maxdepth) {
        const double at = b.lam > 0.0 ? std::sqrt(a.lam * b.lam) : 0.5 * (a.lam + b.lam);
        for (int q = 0; q < p; ++q)
          if ((a.cfg[q] != 0) != (b.cfg[q] != 0)) out.push_back({q, at, a.cfg[q] != 0, b.cfg[q] != 0});
        return;
      }
      const double mid = b.lam > 0.0 ? std::sqrt(a.lam * b.lam) : 0.5 * (a.lam + b.lam);
      const Sol m = solve(mid, &a, memo);
      split(a, m, depth + 1, memo, out);
      split(m, b, depth + 1, memo, out);
    };
    // tasks t = 0..ntask-1 on nthreads threads (the calling thread watches for interrupts); every
    // task writes only its own outputs, so the results do not depend on the number of threads
    auto parallel = [&](int ntask, const std::function<void(int)>& fn) {
      std::atomic<int> next(0);
      std::atomic<bool> abort(false);
      std::mutex mu;
      std::string err;
      auto attempt = [&](int t) {
        try { fn(t); }
        catch (std::exception& e) { std::lock_guard<std::mutex> lock(mu); if (err.empty()) err = e.what(); abort.store(true); }
      };
      auto worker = [&]() { while (!abort.load()) { const int t = next.fetch_add(1); if (t >= ntask) break; attempt(t); } };
      const int nt = std::max(1, std::min(nthreads, ntask));
      std::vector<std::thread> pool;
      for (int t = 1; t < nt; ++t) pool.emplace_back(worker);
      bool user_stop = false;
      while (!abort.load()) {
        const int t = next.fetch_add(1);
        if (t >= ntask) break;
        attempt(t);
        if (pencv::interrupted()) { user_stop = true; abort.store(true); }
      }
      for (auto& th : pool) th.join();
      if (user_stop) throw Rcpp::internal::InterruptedException();
      if (!err.empty()) throw std::runtime_error(err);
    };
    auto emit = [&](const Knots& ks) {
      for (const pencv::Knot& k : ks) { kvar.push_back(k.var); klam.push_back(k.lam); kabove.push_back(k.above); kbelow.push_back(k.below); }
    };
    // the squared-error lasso (dense, no limits): exact knots by following the affine path, which
    // is re-solved exactly (and its optimality conditions checked) at every scan point; other
    // problems, or a stretch the homotopy cannot follow, by bisection between converged fits
    bool affine = S.family == pen::GAUSS && S.penalty == pen::ENET && S.alpha == 1.0 && !P.sparse;
    for (int q = 0; q < p && affine; ++q) affine = std::isinf(lo[q]) && std::isinf(hi[q]);
    // other dense problems without limits (GLM families, the squared-error elastic net): path following
    bool smooth = !affine && !P.sparse && S.penalty == pen::ENET &&
                  (S.family == pen::GAUSS || S.family == pen::BINOM || S.family == pen::POIS || S.family == pen::GLM);
    for (int q = 0; q < p && smooth; ++q) smooth = std::isinf(lo[q]) && std::isinf(hi[q]);
    int nhom = 0, nfall = 0;
    const int ns = scan.size();
    if (ns > 0 && affine) {
      Memo memo;
      Sol prev = solve(scan[0], nullptr, memo);
      pencv::LassoPath H(P, S);
      if (P.n >= P.nusable && static_cast<double>(p) * p <= 1e7) H.use_gram();
      bool live = H.start(prev.b, prev.lam / ysc);   // H holds the exact solution at prev.lam
      Knots hk;
      for (int i = 1; i < ns; ++i) {
        Rcpp::checkUserInterrupt();
        if (live) {
          hk.clear();
          const double l1 = scan[i] / ysc;
          if (H.follow(l1, ysc, hk) && (H.lam = l1, H.polish())) {
            emit(hk);
            Sol cur;
            cur.lam = scan[i]; cur.b = H.b; cur.b0 = 0.0; cur.cfg.resize(p);
            for (int q = 0; q < p; ++q) cur.cfg[q] = cur.b[q] == 0.0 ? 0 : (cur.b[q] > 0.0 ? 1 : -1);
            prev = std::move(cur);
            ++nhom;
            continue;
          }
          ++nfall;
        }
        Sol cur = solve(scan[i], &prev, memo);
        hk.clear();
        split(prev, cur, 0, memo, hk);
        emit(hk);
        prev = std::move(cur);
        live = H.start(prev.b, prev.lam / ysc);
      }
    } else if (ns > 0 && smooth) {
      // path following from the first scan point; a stretch it cannot follow is divided by
      // bisection between converged fits (in parallel, at the end)
      Memo memo;
      Sol prev = solve(scan[0], nullptr, memo);
      pencv::GlmFollow Fw(P, S);
      bool live = Fw.start(prev.b, prev.b0, prev.lam / ysc);
      std::vector<std::pair<Sol, Sol>> br;
      std::vector<Knots> found;
      auto make_sol = [&](const std::vector<double>& b, double b0, double lam) {
        Sol s;
        s.lam = lam; s.b = b; s.b0 = b0; s.cfg.resize(p);
        for (int q = 0; q < p; ++q) s.cfg[q] = b[q] == 0.0 ? 0 : (b[q] > 0.0 ? 1 : -1);
        return s;
      };
      int i = 1;
      while (i < ns) {
        Rcpp::checkUserInterrupt();
        if (live) {
          // one stretch to the end; scan points serve only to restart after a failure
          Knots hk;
          const bool ok = Fw.follow(scan[ns - 1] / ysc, ysc, hk);
          found.push_back(hk);
          if (ok) { ++nhom; break; }
          ++nfall;
          const double lg = Fw.good.lam * ysc;
          while (i < ns && scan[i] >= lg * (1.0 - 1e-12)) ++i;
          if (i >= ns) break;
          Sol g = make_sol(Fw.good.b, Fw.good.b0, lg);
          Sol cur = solve(scan[i], &g, memo);
          if (cur.cfg != g.cfg) br.push_back({g, cur});
          prev = cur;
        } else {
          Sol cur = solve(scan[i], &prev, memo);
          if (cur.cfg != prev.cfg) br.push_back({prev, cur});
          prev = cur;
        }
        live = Fw.start(prev.b, prev.b0, prev.lam / ysc);
        ++i;
      }
      std::vector<Knots> fb(br.size());
      parallel(static_cast<int>(br.size()), [&](int t) { Memo mm; split(br[t].first, br[t].second, 0, mm, fb[t]); });
      for (const Knots& ks : found) emit(ks);
      for (const Knots& ks : fb) emit(ks);
    } else if (ns > 0) {
      // the scan in fixed chunks (each starting from its own fit), then every interval whose ends
      // differ divided in parallel
      const int CH = 24;
      const int nch = (ns - 1 + CH - 1) / CH;
      std::vector<std::vector<Sol>> fits(nch);
      parallel(nch, [&](int c) {
        Memo memo;
        const int i0 = c * CH, i1 = std::min(ns - 1, (c + 1) * CH);
        std::vector<Sol>& f = fits[c];
        f.push_back(solve(scan[i0], nullptr, memo));
        for (int i = i0 + 1; i <= i1; ++i) f.push_back(solve(scan[i], &f.back(), memo));
      });
      std::vector<std::pair<const Sol*, const Sol*>> br;
      for (int c = 0; c < nch; ++c)
        for (size_t t = 0; t + 1 < fits[c].size(); ++t)
          if (fits[c][t].cfg != fits[c][t + 1].cfg) br.push_back({&fits[c][t], &fits[c][t + 1]});
      std::vector<Knots> found(br.size());
      parallel(static_cast<int>(br.size()), [&](int t) { Memo memo; split(*br[t].first, *br[t].second, 0, memo, found[t]); });
      for (const Knots& ks : found) emit(ks);
    }
    nhom_out = nhom; nfall_out = nfall;
  } catch (Rcpp::internal::InterruptedException&) {
    throw;
  } catch (std::exception& e) {
    stop(e.what());
  }
  return List::create(_["var"] = wrap(kvar), _["lambda"] = wrap(klam), _["above"] = wrap(kabove), _["below"] = wrap(kbelow),
                      _["nsolve"] = nsolve.load(), _["nfollowed"] = nhom_out, _["nbisected"] = nfall_out);
}

// Cox log partial likelihood (Breslow or Efron) at each column of eta, with the observation weights
// as given (for cross-validated partial-likelihood deviances).
// [[Rcpp::export]]
NumericVector pen_cox_loglik_cpp(NumericVector time, NumericVector status, NumericVector start, IntegerVector strata,
                                 NumericVector w, int ties, NumericMatrix eta) {
  const int n = time.size();
  pen::Prob P;
  P.n = n; P.p = 0;
  P.y.assign(time.begin(), time.end());
  P.w.assign(w.begin(), w.end());
  P.tstop = P.y;
  P.status.assign(status.begin(), status.end());
  P.counting = start.size() == n;
  if (P.counting) P.tstart.assign(start.begin(), start.end());
  if (strata.size() == n) P.strata.assign(strata.begin(), strata.end()); else P.strata.assign(n, 0);
  P.ties = ties;
  pen::Settings S;
  S.family = pen::COX;
  NumericVector out(eta.ncol());
  try {
    pen::CoxLik L(P, S);
    for (int k = 0; k < eta.ncol(); ++k) out[k] = L.sat - 0.5 * L.eval(&eta(0, k), false, nullptr, nullptr);
  } catch (std::exception& e) {
    stop(e.what());
  }
  return out;
}
