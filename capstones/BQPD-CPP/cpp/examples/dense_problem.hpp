// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../NOTICE.
//
// dense_problem.hpp — shared helper to load a dense problem file (avgas.d
// format) and run one solve. Used by the driver and the tests so the parsing /
// workspace setup lives in one place. Each DenseProblem::solve() owns all its
// mutable buffers and a fresh SolverContext, so distinct DenseProblem instances
// can be solved concurrently with no shared state (the thread-safety property).

#ifndef BQPD_DENSE_PROBLEM_HPP
#define BQPD_DENSE_PROBLEM_HPP

#include "bqpd/bqpd.hpp"

#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace bqpd {

// Fortran list-directed reader: whitespace/comma tokens, `k*value` repeats,
// and `: comment` trailers.
class FortranReader {
 public:
  explicit FortranReader(std::istream& is) : is_(is) {}
  double real() { return next(); }
  long integer() { return static_cast<long>(std::llround(next())); }

 private:
  double next() {
    if (repeat_ > 0) {
      --repeat_;
      return repeat_val_;
    }
    std::string tok = token();
    auto star = tok.find('*');
    if (star != std::string::npos) {
      long cnt = std::stol(tok.substr(0, star));
      double val = std::stod(tok.substr(star + 1));
      repeat_val_ = val;
      repeat_ = cnt - 1;
      return val;
    }
    return std::stod(tok);
  }
  std::string token() {
    std::string tok;
    while (true) {
      int c = is_.peek();
      if (c == EOF) {
        if (tok.empty()) throw std::runtime_error("unexpected EOF in data file");
        return tok;
      }
      if (c == ':') {
        std::string dummy;
        std::getline(is_, dummy);
        if (!tok.empty()) return tok;
        continue;
      }
      if (c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == ',') {
        is_.get();
        if (!tok.empty()) return tok;
        continue;
      }
      tok.push_back(static_cast<char>(is_.get()));
    }
  }
  std::istream& is_;
  long repeat_ = 0;
  double repeat_val_ = 0;
};

struct DenseResult {
  int ifail = 0;
  long k = 0;
  long pivots = 0;
  bqpd_real f = 0;
  std::vector<bqpd_real> x;      // 1-based (index 0 unused)
  std::vector<int> ls;           // 1-based
  std::vector<bqpd_real> r;      // 1-based (multipliers/residuals)
};

// A dense problem loaded from <base>.d, self-contained and independently
// solvable. All buffers are members; solve() mutates only *this.
class DenseProblem {
 public:
  DenseProblem(const std::string& base, bqpd_real gdiag, bqpd_real goff)
      : gdiag_(gdiag), goff_(goff) {
    std::ifstream fin(base + ".d");
    if (!fin) throw std::runtime_error("cannot open " + base + ".d");
    FortranReader rd(fin);
    n_ = rd.integer();
    m_ = rd.integer();
    ng_ = rd.integer();
    long acols = m_ + 1;
    a_.assign(static_cast<size_t>(n_) * acols, 0);
    x0_.assign(n_ + 1, 0);
    for (long i = 1; i <= n_; ++i) x0_[i] = rd.real();
    for (long idx = 0; idx < n_ * acols; ++idx) a_[idx] = rd.real();
    nm_ = n_ + m_;
    bl_.assign(nm_ + 1, 0);
    bu_.assign(nm_ + 1, 0);
    for (long i = 1; i <= n_; ++i) bl_[i] = rd.real();
    for (long i = 1; i <= m_; ++i) bl_[n_ + i] = rd.real();
    for (long i = 1; i <= n_; ++i) bu_[i] = rd.real();
    for (long i = 1; i <= m_; ++i) bu_[n_ + i] = rd.real();
    if (ng_ == 0) {
      kk_ = 2;
    } else {
      kk_ = ng_;
      gi_.resize(ng_ + 1);
      gj_.resize(ng_ + 1);
      gval_.resize(ng_ + 1);
      for (long t = 1; t <= ng_; ++t) {
        gi_[t] = static_cast<int>(rd.integer());
        gj_[t] = static_cast<int>(rd.integer());
        gval_[t] = rd.real();
      }
    }
    ll_user_ = 1 + 2 * ng_;
    mode0_ = static_cast<int>(rd.integer());
    nk0_ = n_;
    ls0_.assign(nm_ + 1, 0);
    if (mode0_ == 2) {
      nk0_ = rd.integer();
      for (long i = 1; i <= nk0_; ++i) ls0_[i] = static_cast<int>(rd.integer());
    }
  }

  long n() const { return n_; }

  // Optionally perturb the lower bounds of the general constraints (used by the
  // thread-safety test to prove contexts don't cross-contaminate).
  void perturb_general_lower(bqpd_real delta) {
    for (long i = 1; i <= m_; ++i) bl_[n_ + i] += delta;
  }

  DenseResult solve() {
    long kmx = n_;
    if (ng_ == 0 && gdiag_ == bqpd_real(0) && goff_ == bqpd_real(0)) kmx = 0;
    long mxm1 = std::min(m_ + 1, n_);
    long kmax = kmx;
    long mxws = kk_ + (kmax * (kmax + 9) / 2 + nm_ + n_) +
                (mxm1 * (mxm1 + 1) / 2 + 3 * n_ + mxm1) + 16;
    long mxlws = ll_user_ + kmax + (n_ + mxm1 + nm_) + 16;

    std::vector<bqpd_real> ws(mxws + 1, 0);
    std::vector<int> lws(mxlws + 1, 0);
    long ng = ng_;
    if (ng_ > 0) {
      for (long t = 1; t <= ng_; ++t) {
        lws[t] = gi_[t];
        lws[ng_ + t] = gj_[t];
        ws[t] = gval_[t];
      }
    }

    SolverContext ctx;
    ctx.reset();
    ctx.nout = nullptr;  // silent
    ctx.iprint = 0;
    ctx.emin = bqpd_real(0);
    ctx.kk = kk_;
    ctx.ll = ll_user_;
    ctx.mxws = mxws;
    ctx.mxlws = mxlws;
    ctx.mxm1 = mxm1;
    bqpd_real gdiag = gdiag_, goff = goff_;
    ctx.gdotx = [ng, gdiag, goff](long nn, RView xx, RView wsu, IView lwsu,
                                  RView v) {
      if (ng == 0) {
        bqpd_real aa = gdiag, bb = goff;
        v(1) = aa * xx(1) + bb * xx(2);
        for (long i = 2; i <= nn - 1; ++i)
          v(i) = aa * xx(i) + bb * (xx(i - 1) + xx(i + 1));
        v(nn) = bb * xx(nn - 1) + aa * xx(nn);
      } else {
        for (long i = 1; i <= nn; ++i) v(i) = bqpd_real(0);
        for (long t = 1; t <= ng; ++t) {
          long i = lwsu(t);
          long j = lwsu(ng + t);
          v(i) = v(i) + wsu(t) * xx(j);
          if (i != j) v(j) = v(j) + wsu(t) * xx(i);
        }
      }
    };

    // per-solve mutable copies of the problem data
    std::vector<bqpd_real> a = a_;  // A gets scaled/updated in place? (not here)
    DenseA A(a.data(), n_);
    DenseL F;

    std::vector<bqpd_real> xv = x0_;
    std::vector<bqpd_real> bl = bl_, bu = bu_;
    std::vector<int> ls = ls0_;
    std::vector<bqpd_real> gvec(n_ + 1), rvec(nm_ + 1), wvec(nm_ + 1),
        evec(nm_ + 1);
    long mlp = 20;
    std::vector<bqpd_real> alp(mlp + 1);
    std::vector<int> lp(mlp + 1, 0);
    std::vector<int> infovec(2, 0);
    bqpd_real f = 0, fmin = bqpd_real(-1e10);
    long peq = 0, k = n_ - nk0_;
    int mode = mode0_, ifail = 0;

    bqpd::bqpd(ctx, A, F, n_, m_, k, kmax, RView{xv.data() + 1},
               RView{bl.data() + 1}, RView{bu.data() + 1}, f, fmin,
               RView{gvec.data() + 1}, RView{rvec.data() + 1},
               RView{wvec.data() + 1}, RView{evec.data() + 1},
               IView{ls.data() + 1}, RView{alp.data() + 1}, IView{lp.data() + 1},
               mlp, peq, RView{ws.data() + 1}, IView{lws.data() + 1}, mode,
               ifail, IView{infovec.data() + 1});

    DenseResult res;
    res.ifail = ifail;
    res.k = k;
    res.pivots = infovec[1];
    res.f = f;
    res.x = xv;
    res.ls = ls;
    res.r = rvec;
    return res;
  }

 private:
  long n_ = 0, m_ = 0, ng_ = 0, nm_ = 0, nk0_ = 0;
  long kk_ = 0, ll_user_ = 0;
  int mode0_ = 0;
  bqpd_real gdiag_, goff_;
  std::vector<bqpd_real> a_, x0_, bl_, bu_, gval_;
  std::vector<int> gi_, gj_, ls0_;
};

} // namespace bqpd

#endif // BQPD_DENSE_PROBLEM_HPP
