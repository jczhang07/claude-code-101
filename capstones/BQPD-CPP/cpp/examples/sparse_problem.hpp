// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), January 1998.
// This file is an AI-assisted translation / derivative work. See ../../NOTICE.
//
// sparse_problem.hpp — load a sparse problem file (avgas.s format) and run one
// solve. Mirrors dense_problem.hpp but builds the sparse (a, la) compressed-
// column structure per QPdrivers.f. Each SparseProblem::solve() owns all its
// buffers and a fresh SolverContext, so distinct instances solve concurrently.

#ifndef BQPD_SPARSE_PROBLEM_HPP
#define BQPD_SPARSE_PROBLEM_HPP

#include "bqpd/bqpd.hpp"
#include "dense_problem.hpp"  // reuses FortranReader and DenseResult

#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace bqpd {

class SparseProblem {
 public:
  SparseProblem(const std::string& base, bqpd_real gdiag, bqpd_real goff)
      : gdiag_(gdiag), goff_(goff) {
    std::ifstream fin(base + ".s");
    if (!fin) throw std::runtime_error("cannot open " + base + ".s");
    FortranReader rd(fin);
    // read n,m,nnza,ng  (QPdrivers.f:85)
    n_ = rd.integer();
    m_ = rd.integer();
    nnza_ = rd.integer();
    ng_ = rd.integer();

    // la is 0-based: la(0:lamax). lamax >= nnza+m+2. We size generously.
    long lamax = nnza_ + m_ + 3;
    la_.assign(lamax + 1, 0);   // index 0..lamax
    a_.assign(nnza_ + 1, 0);    // a(1..nnza), index 0 unused
    la_[0] = static_cast<int>(nnza_ + 1);  // la(0)=nnza+1

    x0_.assign(n_ + 1, 0);
    for (long i = 1; i <= n_; ++i) x0_[i] = rd.real();

    // column lengths -> pointers (QPdrivers.f:92-96)
    // read la(nnza+i) for i=2..m+2, then la(nnza+1)=1, cumulate.
    for (long i = 2; i <= m_ + 2; ++i)
      la_[nnza_ + i] = static_cast<int>(rd.integer());
    la_[nnza_ + 1] = 1;
    for (long i = nnza_ + 2; i <= nnza_ + m_ + 2; ++i)
      la_[i] = la_[i] + la_[i - 1];
    if (la_[nnza_ + m_ + 2] != nnza_ + 1)
      throw std::runtime_error("inconsistent element count in " + base + ".s");

    // nonzeros: (row-index, value) pairs  (QPdrivers.f:101)
    for (long i = 1; i <= nnza_; ++i) {
      la_[i] = static_cast<int>(rd.integer());
      a_[i] = rd.real();
    }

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

  DenseResult solve() {
    long kmx = n_;
    if (ng_ == 0 && gdiag_ == bqpd_real(0) && goff_ == bqpd_real(0)) kmx = 0;
    long kmax = kmx;
    // sparse workspace: bqpd needs kmax*(kmax+9)/2+2n+m reals + kmax ints;
    // sparseL needs 5n+nprof reals and 9n+m ints. Give nprof generous slack.
    long nprof = 20000 + 200 * n_;  // plenty for avgas-scale problems
    long mxws = kk_ + (kmax * (kmax + 9) / 2 + nm_ + n_) + (5 * n_) + nprof + 16;
    long mxlws = ll_user_ + kmax + (9 * n_ + nm_) + 16;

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
    ctx.nout = nullptr;
    ctx.iprint = 0;
    ctx.emin = bqpd_real(0);
    ctx.kk = kk_;
    ctx.ll = ll_user_;
    ctx.mxws = mxws;
    ctx.mxlws = mxlws;
    ctx.mxm1 = std::min(m_ + 1, n_);  // unused by sparse but harmless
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

    // per-solve copies of mutable problem data
    std::vector<bqpd_real> a = a_;
    std::vector<int> la = la_;
    // SparseA wants a pointer to a(1) (1-based) and la(0) (0-based).
    SparseA A(a.data() + 1, la.data());
    SparseL F;

    std::vector<bqpd_real> xv = x0_, bl = bl_, bu = bu_;
    std::vector<int> ls = ls0_;
    std::vector<bqpd_real> gvec(n_ + 1), rvec(nm_ + 1), wvec(nm_ + 1),
        evec(nm_ + 1);
    long mlp = 50;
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
  long n_ = 0, m_ = 0, nnza_ = 0, ng_ = 0, nm_ = 0, nk0_ = 0;
  long kk_ = 0, ll_user_ = 0;
  int mode0_ = 0;
  bqpd_real gdiag_, goff_;
  std::vector<bqpd_real> a_, x0_, bl_, bu_, gval_;
  std::vector<int> la_, gi_, gj_, ls0_;
};

} // namespace bqpd

#endif // BQPD_SPARSE_PROBLEM_HPP
