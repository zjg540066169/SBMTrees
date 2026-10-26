/*
 *  Gibbs update of the splitting rules of the BART trees (Gaussian leaves).
 *
 *  Target: the law the grow/prune step bd() keeps invariant (aug = false),
 *    pi(T) prop prod_{internal d} PG(d) s_{v_d} / N_d(v_d)  x  prod_{leaves l} (1 - PG(l))  x  prod_l m(r_l)  x  1{every leaf >= 5 obs},
 *  PG(node) = alpha (1+depth)^-beta if the node's region has an admissible cutpoint for some variable, else 0; N_d(v) = number of
 *  admissible cutpoints of v in d's region; s = split probabilities; m(r_l) = marginal likelihood of the partial residuals of leaf l
 *  with the leaf value mu_l ~ N(0, tau^2) integrated out.
 *
 *  After the grow/prune step of a tree, every internal node of the tree is visited once (pre-order) and its rule (v, c) is drawn from
 *  its full conditional given the topology, the other rules and sigma, with the leaf values integrated out (a Gibbs version of the
 *  CHANGE move of Chipman, George and McCulloch 1998). The leaf values are then drawn by drmu() as after bd(). No tuning constant.
 *  Called by bart::draw() for every tree in every sweep, between the grow/prune step bd() and the leaf draw drmu().
 */
#ifndef GUARD_bart_gibbs_h
#define GUARD_bart_gibbs_h

#include "tree.h"
#include "treefuns.h"
#include "info.h"
#include "rn.h"
#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>

namespace bmv {

// per-leaf part of the Gaussian leaf-integrated log likelihood that differs between trees with the same number of leaves
// (identical to lh_bd in bd.h; the +log(sigma) per leaf cancels because both moves keep the number of leaves).
// k = n tau^2 + sigma^2 and log(k) are tabulated for n = 0, ..., N once per sweep (sigma and tau are fixed within a sweep).
struct LhTab {
  double s2, t2; std::vector<double> k, lk;
  void set(size_t N, double sigma, double tau) {
    s2 = sigma*sigma; t2 = tau*tau; k.resize(N + 1); lk.resize(N + 1);
    for(size_t n = 0; n <= N; n++) { k[n] = n*t2 + s2; lk[n] = std::log(k[n]); }
  }
  double operator()(size_t n, double sy) const { return -.5*lk[n] + ((t2*sy*sy)/(2.0*s2*k[n])); }
};

// admissible cutpoint range [L,U] of variable v in node nd's region. rg() only TIGHTENS the interval it is given, so it is
// initialised to the full range every time (porting caution 3).
inline int ncut(tree::tree_p nd, size_t v, xinfo& xi, int* Lo = 0, int* Uo = 0)
{
  int L = 0, U = (int)xi[v].size() - 1;
  nd->rg(v, &L, &U);
  if(Lo) *Lo = L;
  if(Uo) *Uo = U;
  return U - L + 1;
}

// tighten [L,U] by a rule on v with cutpoint c for a node in the rule's left (left = true) or right subtree (as tree::rg)
inline void tighten(int& L, int& U, bool left, int c)
{
  if(left) { if(c <= U) U = c - 1; } else { if(c >= L) L = c + 1; }
}

// range [L,U] of variable v in node d's region from every rule above d except the rule of node skip (rg() without skip)
inline void rg_skip(tree::tree_p d, size_t v, tree::tree_p skip, xinfo& xi, int& L, int& U)
{
  L = 0; U = (int)xi[v].size() - 1;
  for(tree::tree_p nd = d; nd->getp(); nd = nd->getp()) { tree::tree_p P = nd->getp();
    if(P != skip && P->getv() == v) tighten(L, U, nd == P->getl(), (int)P->getc()); }
}

// one discrete draw from unnormalised weights w (one uniform; inverse cdf)
inline size_t draw_w(const std::vector<double>& w, rn& gen)
{
  double s = 0.0; for(size_t k = 0; k < w.size(); k++) s += w[k];
  double u = gen.uniform()*s, c = 0.0;
  for(size_t k = 0; k < w.size(); k++) { c += w[k]; if(u < c) return k; }
  size_t k = w.size() - 1; while(k > 0 && w[k] <= 0.0) k--; return k;
}

// observations of every bottom node of the current tree (kept up to date by the moves, so that a move at eta costs O(observations in
// eta's region) instead of O(n)). The moves keep the topology, so the bottom nodes keep their getbots() order and the bottom nodes
// below any node form a contiguous block of it: ob[st[g]], ..., ob[st[g+1]-1] are the observations of bots[g] and the region of a
// node is one contiguous block of ob.
struct Route {
  tree::npv bots; std::vector<size_t> ob, st, cnt, tmp, buf;
  size_t pos(tree::tree_p b, size_t from) const { while(bots[from] != b) from++; return from; }
  void build(tree& x, xinfo& xi, dinfo& di) {
    bots.clear(); x.getbots(bots); const size_t nL = bots.size();
    ob.resize(di.n); tmp.resize(di.n); buf.resize(di.n); cnt.assign(nL, 0); st.assign(nL + 1, 0);
    for(size_t i = 0; i < di.n; i++) { tmp[i] = pos(x.bn(di.x + i*di.p, xi), 0); cnt[tmp[i]]++; }
    for(size_t g = 0; g < nL; g++) { st[g + 1] = st[g] + cnt[g]; cnt[g] = st[g]; }
    for(size_t i = 0; i < di.n; i++) ob[cnt[tmp[i]]++] = i;
  }
  // regroup the block of the nb bottom nodes from g0 on; observation k of the block goes to bottom node g0 + tmp[k]
  void regroup(size_t g0, size_t nb) {
    const size_t s0 = st[g0], ne = st[g0 + nb] - s0;
    for(size_t k = 0; k < ne; k++) buf[k] = ob[s0 + k];
    for(size_t a = 0; a < nb; a++) cnt[a] = 0;
    for(size_t k = 0; k < ne; k++) cnt[tmp[k]]++;
    for(size_t a = 0; a < nb; a++) { st[g0 + a + 1] = st[g0 + a] + cnt[a]; cnt[a] = st[g0 + a]; }
    for(size_t k = 0; k < ne; k++) ob[cnt[tmp[k]]++] = buf[k];
  }
};

// working storage of the Gibbs update, kept across trees and sweeps
struct GibbsWork {
  LhTab lt; Route Rt;
  std::vector<int> la, ra; std::vector<double> H, S, lw, w, lq; std::vector<size_t> cv, cc; tree::npv all, bl, br;
};

// GIBBS UPDATE OF THE SPLIT RULE OF AN ARBITRARY INTERNAL NODE eta. Given the topology, every other rule, sigma and pv, with the leaf
// values of eta's subtree integrated out, the rule (v, c) of eta has the full conditional
//   P(v, c) prop s_v / N_eta(v) x prod_{internal d below eta} 1{c_d admissible} / N_d(v, c) x prod_{leaves l below eta} (1 - PG_l(v, c))
//            x exp{sum_l lh(n_l(v, c), sy_l(v, c))} x 1{n_l(v, c) >= 5 for every leaf l below eta}
// (the factors PG(d) s_{v_d} of the internal descendants do not depend on (v, c): an internal node with an admissible rule can split).
// The bottom nodes below eta are Rt.bots[g0 + a], a < nl in the left subtree and nl <= a < nb in the right subtree. Every observation
// of eta's region reaches leaf la(i) if it goes left at eta and ra(i) if it goes right (the rules below eta are fixed), and it goes
// left under (v, c) iff kidx[i p + v] <= c. The leaf statistics of all cutpoints of every v follow from prefix sums of one histogram
// pass over the region. Only the rules on v of the nodes below eta depend on eta's rule, so the other admissibility checks, the N_d of
// the descendants that do not split on v and the (1 - PG_l) factors are computed once per node. lq[g] = log(1 - PG(Rt.bots[g])).
inline void rule_weights(tree::tree_p eta, size_t g0, size_t nl, size_t nb, xinfo& xi, dinfo& di, std::vector<double>& pv,
                         const int* kidx, GibbsWork& gw)
{
  const size_t p = pv.size();
  tree::tree_p TL = eta->getl(), TR = eta->getr();
  Route& Rt = gw.Rt; std::vector<int>& la = gw.la; std::vector<int>& ra = gw.ra; const std::vector<double>& lq = gw.lq;
  const bool nog = (nb == 2 && nl == 1);   // both children are bottom nodes: la = 0 and ra = 1 for all, one histogram serves both
  // region (in getbots order); an observation in a left (right) leaf is in that leaf when it goes left (right) at eta
  const size_t* R = Rt.ob.data() + Rt.st[g0]; const size_t ne = Rt.st[g0 + nb] - Rt.st[g0];
  la.resize(ne); ra.resize(ne);
  for(size_t a = 0; a < nb; a++) for(size_t q = Rt.st[g0 + a]; q < Rt.st[g0 + a + 1]; q++) { const size_t k = q - Rt.st[g0];
    double* xx = di.x + R[k]*di.p;
    if(a < nl) { la[k] = (int)a; ra[k] = (int)(Rt.pos(TR->bn(xx, xi), g0 + nl) - g0); }
    else { la[k] = (int)(Rt.pos(TL->bn(xx, xi), g0) - g0); ra[k] = (int)a; } }
  // internal descendants: their range on their own variable without eta's rule, its log size, and their side of eta
  std::vector<tree::tree_p> desc; std::vector<int> dL, dU; std::vector<char> dleft, dok; std::vector<double> dln;
  { tree::npv sub; eta->getnodes(sub);
    for(size_t a = 0; a < sub.size(); a++) { tree::tree_p d = sub[a]; if(d == eta || d->getl() == 0) continue;
      int Ls, Us; rg_skip(d, d->getv(), eta, xi, Ls, Us);
      tree::tree_p up = d; while(up->getp() != eta) up = up->getp();
      desc.push_back(d); dL.push_back(Ls); dU.push_back(Us); dleft.push_back(up == TL);
      dok.push_back((int)d->getc() >= Ls && (int)d->getc() <= Us); dln.push_back(dok.back() ? std::log((double)(Us - Ls + 1)) : 0.0); } }
  // leaves: the first two variables with a nonempty range without eta's rule (a witness u != v for 1 - PG_l when eta splits on v)
  std::vector<size_t> w1(nb, p), w2(nb, p);
  for(size_t a = 0; a < nb; a++) for(size_t u = 0; u < p && w2[a] == p; u++) { int Ls, Us; rg_skip(Rt.bots[g0 + a], u, eta, xi, Ls, Us);
    if(Us >= Ls) { if(w1[a] == p) w1[a] = u; else w2[a] = u; } }
  std::vector<int> L(p), U(p); for(size_t u = 0; u < p; u++) ncut(eta, u, xi, &L[u], &U[u]);
  // the factors that do not depend on c, for every variable v that eta can split on (summed in the order of the c loop below)
  std::vector<size_t> av, nc1, dvi, dvo(1, 0), lna, lno(1, 0); std::vector<int> lnL, lnU; std::vector<double> acst; size_t ncmax = 0;
  for(size_t v = 0; v < p; v++) {
    if(U[v] < L[v]) continue;
    double cst = std::log(pv[v]) - std::log((double)(U[v] - L[v] + 1));
    bool okv = true; const size_t d0 = dvi.size();
    for(size_t a = 0; a < desc.size() && okv; a++) {
      if(desc[a]->getv() == v) { dvi.push_back(a); continue; }
      if(!dok[a]) okv = false; else cst -= dln[a];
    }
    if(!okv) { dvi.resize(d0); continue; }
    for(size_t a = 0; a < nb; a++) {
      if((w1[a] < p && w1[a] != v) || w2[a] < p) cst += lq[g0 + a];
      else { int Ls, Us; rg_skip(Rt.bots[g0 + a], v, eta, xi, Ls, Us); lna.push_back(a); lnL.push_back(Ls); lnU.push_back(Us); }
    }
    av.push_back(v); nc1.push_back(xi[v].size() + 1); acst.push_back(cst); dvo.push_back(dvi.size()); lno.push_back(lna.size());
    ncmax += U[v] - L[v] + 1;
  }
  // histograms of the routed observations over the cutpoint index of every such v: left leaves (prefix) and right leaves (suffix)
  const size_t na = av.size(), nr = nog ? 1 : nb;
  std::vector<size_t> off(na + 1, 0); for(size_t j = 0; j < na; j++) off[j + 1] = off[j] + nr*nc1[j];
  std::vector<double>& H = gw.H; std::vector<double>& S = gw.S; H.assign(off[na], 0.0); S.assign(off[na], 0.0);
  for(size_t k = 0; k < ne; k++) { const int* kr = kidx + R[k]*p; const double y = di.y[R[k]];
    if(nog) { for(size_t j = 0; j < na; j++) { size_t h = off[j] + kr[av[j]]; H[h] += 1.0; S[h] += y; } }
    else { const size_t l1 = la[k], r1 = ra[k];
      for(size_t j = 0; j < na; j++) { const size_t b = kr[av[j]];
        size_t h = off[j] + l1*nc1[j] + b; H[h] += 1.0; S[h] += y; h = off[j] + r1*nc1[j] + b; H[h] += 1.0; S[h] += y; } } }
  std::vector<double>& lw = gw.lw; std::vector<size_t>& cv = gw.cv; std::vector<size_t>& cc = gw.cc;
  lw.resize(ncmax); cv.resize(ncmax); cc.resize(ncmax); size_t nw = 0;
  std::vector<double> pn(nb), ps(nb), tn(nb), ts(nb);
  for(size_t j = 0; j < na; j++) {
    const size_t v = av[j], m = nc1[j]; const double* Hv = &H[off[j]]; const double* Sv = &S[off[j]];
    for(size_t a = 0; a < nb; a++) { const size_t o = (nog ? 0 : a)*m; pn[a] = 0.0; ps[a] = 0.0; tn[a] = 0.0; ts[a] = 0.0;
      for(size_t b = 0; b < m; b++) { tn[a] += Hv[o + b]; ts[a] += Sv[o + b]; }
      for(int b = 0; b < L[v]; b++) { pn[a] += Hv[o + b]; ps[a] += Sv[o + b]; } }
    for(int c = L[v]; c <= U[v]; c++) {
      bool ok = true;
      for(size_t a = 0; a < nb; a++) { const size_t o = (nog ? 0 : a)*m; pn[a] += Hv[o + c]; ps[a] += Sv[o + c]; }
      for(size_t a = 0; a < nb && ok; a++) { double n = (a < nl) ? pn[a] : tn[a] - pn[a]; if(n < 5.0) ok = false; }
      if(!ok) continue;
      double w = acst[j];
      for(size_t q = dvo[j]; q < dvo[j + 1] && ok; q++) { const size_t a = dvi[q]; int Ld = dL[a], Ud = dU[a]; tighten(Ld, Ud, dleft[a], c);
        if((int)desc[a]->getc() < Ld || (int)desc[a]->getc() > Ud) ok = false;
        else w -= std::log((double)(Ud - Ld + 1)); }
      if(!ok) continue;
      for(size_t q = lno[j]; q < lno[j + 1]; q++) { int Ll = lnL[q], Ul = lnU[q]; tighten(Ll, Ul, lna[q] < nl, c);
        if(Ul - Ll + 1 >= 1) w += lq[g0 + lna[q]]; }
      for(size_t a = 0; a < nb; a++) {
        if(a < nl) w += gw.lt((size_t)pn[a], ps[a]);
        else w += gw.lt((size_t)(tn[a] - pn[a]), ts[a] - ps[a]);
      }
      lw[nw] = w; cv[nw] = v; cc[nw] = (size_t)c; nw++;
    }
  }
  lw.resize(nw); cv.resize(nw); cc.resize(nw);
}

// Gibbs scan over every internal node of the tree (pre-order): each rule is drawn from rule_weights; the routing of eta's region is
// updated after each draw. The scan keeps the topology, so the set of internal nodes is the same throughout. No tuning constant.
// gw.lt must be set for the current sigma and tau. Counters: stat[6] draws, stat[7] draws that changed the rule.
inline void gibbs_all(tree& x, xinfo& xi, dinfo& di, pinfo& pi, std::vector<size_t>& nv, std::vector<double>& pv,
                      const int* kidx, GibbsWork& gw, rn& gen, long* stat)
{
  if(x.treesize() == 1) return;
  Route& Rt = gw.Rt; Rt.build(x, xi, di);
  gw.lq.resize(Rt.bots.size());
  for(size_t g = 0; g < gw.lq.size(); g++) { double pg = pi.alpha/std::pow(1.0 + Rt.bots[g]->depth(), pi.mybeta); gw.lq[g] = std::log1p(-pg); }
  gw.all.clear(); x.getnodes(gw.all);
  const size_t p = pv.size();
  for(size_t a = 0; a < gw.all.size(); a++) {
    tree::tree_p eta = gw.all[a];
    if(eta->getl() == 0) continue;
    gw.bl.clear(); gw.br.clear(); eta->getl()->getbots(gw.bl); eta->getr()->getbots(gw.br);
    const size_t nl = gw.bl.size(), nb = nl + gw.br.size(), g0 = Rt.pos(gw.bl[0], 0);
    rule_weights(eta, g0, nl, nb, xi, di, pv, kidx, gw);
    const std::vector<double>& lw = gw.lw;
    if(lw.empty()) continue;
    double mx = lw[0]; for(size_t k = 1; k < lw.size(); k++) if(lw[k] > mx) mx = lw[k];
    gw.w.resize(lw.size()); for(size_t k = 0; k < lw.size(); k++) gw.w[k] = std::exp(lw[k] - mx);
    size_t s = draw_w(gw.w, gen);
    if(stat) stat[6]++;
    const size_t vs = gw.cv[s], cs = gw.cc[s];
    if(vs == eta->getv() && cs == eta->getc()) continue;
    if(stat) stat[7]++;
    nv[eta->getv()]--; nv[vs]++; eta->setv(vs); eta->setc(cs);
    const size_t s0 = Rt.st[g0], ne = Rt.st[g0 + nb] - s0;
    for(size_t k = 0; k < ne; k++) Rt.tmp[k] = (kidx[Rt.ob[s0 + k]*p + vs] <= (int)cs) ? gw.la[k] : gw.ra[k];
    Rt.regroup(g0, nb);
  }
}

// kidx[i p + v] = number of cutpoints of v that are <= x_iv (observation i goes left under (v, c) iff kidx[i p + v] <= c)
inline void make_kidx(xinfo& xi, dinfo& di, std::vector<int>& kidx)
{
  kidx.resize(di.n*di.p);
  for(size_t i = 0; i < di.n; i++) for(size_t v = 0; v < di.p; v++)
    kidx[i*di.p + v] = (int)(std::upper_bound(xi[v].begin(), xi[v].end(), di.x[i*di.p + v]) - xi[v].begin());
}

} // namespace bmv
#endif
