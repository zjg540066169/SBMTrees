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
#include <map>
#include <cmath>
#include <limits>
#include <algorithm>

namespace bmv {

// per-leaf part of the Gaussian leaf-integrated log likelihood that differs between trees with the same number of leaves
// (identical to lh_bd in bd.h; the +log(sigma) per leaf cancels because both moves keep the number of leaves)
inline double lh(size_t n, double sy, double sigma, double tau)
{
  double s2 = sigma*sigma, t2 = tau*tau, k = n*t2 + s2;
  return -.5*std::log(k) + ((t2*sy*sy)/(2.0*s2*k));
}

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

// one discrete draw from unnormalised weights w (one uniform; inverse cdf)
inline size_t draw_w(const std::vector<double>& w, rn& gen)
{
  double s = 0.0; for(size_t k = 0; k < w.size(); k++) s += w[k];
  double u = gen.uniform()*s, c = 0.0;
  for(size_t k = 0; k < w.size(); k++) { c += w[k]; if(u < c) return k; }
  size_t k = w.size() - 1; while(k > 0 && w[k] <= 0.0) k--; return k;
}

// bottom node of every observation and the observations of every bottom node, for the current tree (kept up to date by the moves,
// so that a move at eta costs O(observations in eta's region) instead of O(n))
struct Route {
  std::vector<tree::tree_p> leaf;
  std::map<tree::tree_p, std::vector<size_t> > mem;
  void build(tree& x, xinfo& xi, dinfo& di) {
    leaf.resize(di.n); mem.clear();
    for(size_t i = 0; i < di.n; i++) { leaf[i] = x.bn(di.x + i*di.p, xi); mem[leaf[i]].push_back(i); }
  }
  // observations in the region of eta = union over eta's bottom nodes
  void region_of(tree::tree_p eta, std::vector<size_t>& reg) {
    std::vector<tree::tree_p> bots; eta->getbots(bots); reg.clear();
    for(size_t a = 0; a < bots.size(); a++) { std::map<tree::tree_p, std::vector<size_t> >::iterator it = mem.find(bots[a]);
      if(it != mem.end()) reg.insert(reg.end(), it->second.begin(), it->second.end()); }
  }
};

// GIBBS UPDATE OF THE SPLIT RULE OF AN ARBITRARY INTERNAL NODE eta. Given the topology, every other rule, sigma and pv, with the leaf
// values of eta's subtree integrated out, the rule (v, c) of eta has the full conditional
//   P(v, c) prop s_v / N_eta(v) x prod_{internal d below eta} 1{c_d admissible} / N_d(v, c) x prod_{leaves l below eta} (1 - PG_l(v, c))
//            x exp{sum_l lh(n_l(v, c), sy_l(v, c))} x 1{n_l(v, c) >= 5 for every leaf l below eta}
// (the factors PG(d) s_{v_d} of the internal descendants do not depend on (v, c): an internal node with an admissible rule can split).
// Every observation of eta's region is routed once through the left subtree and once through the right subtree (their rules are fixed):
// it reaches leaf la(i) if it goes left at eta, ra(i) if it goes right, and it goes left under (v, c) iff kidx[i p + v] <= c. The leaf
// statistics of all cutpoints of v then follow from prefix sums over the cutpoint index. For a nog node this is nog_rule_weights.
inline void rule_weights(tree::tree_p eta, const std::vector<size_t>& R, xinfo& xi, dinfo& di, pinfo& pi, double sigma,
                         std::vector<double>& pv, const int* kidx, std::vector<double>& lw, std::vector<size_t>& cv, std::vector<size_t>& cc,
                         std::vector<int>& la, std::vector<int>& ra, std::vector<tree::tree_p>& leaves)
{
  const size_t p = pv.size(), ne = R.size();
  const size_t v0 = eta->getv(), c0 = eta->getc();
  tree::tree_p TL = eta->getl(), TR = eta->getr();
  std::vector<tree::tree_p> bl, br; TL->getbots(bl); TR->getbots(br);
  const size_t nl = bl.size(), nb = nl + br.size();
  leaves.clear(); leaves.insert(leaves.end(), bl.begin(), bl.end()); leaves.insert(leaves.end(), br.begin(), br.end());
  std::map<tree::tree_p, int> id; for(size_t a = 0; a < nb; a++) id[leaves[a]] = (int)a;
  la.resize(ne); ra.resize(ne);
  for(size_t k = 0; k < ne; k++) { double* xx = di.x + R[k]*di.p; la[k] = id[TL->bn(xx, xi)]; ra[k] = id[TR->bn(xx, xi)]; }
  std::vector<tree::tree_p> desc; { tree::npv sub; eta->getnodes(sub); for(size_t a = 0; a < sub.size(); a++) if(sub[a] != eta && sub[a]->getl() != 0) desc.push_back(sub[a]); }
  std::vector<double> pg(nb); for(size_t a = 0; a < nb; a++) pg[a] = pi.alpha/std::pow(1.0 + leaves[a]->depth(), pi.mybeta);
  std::vector<int> L(p), U(p); for(size_t u = 0; u < p; u++) ncut(eta, u, xi, &L[u], &U[u]);
  lw.clear(); cv.clear(); cc.clear();
  std::vector<double> H, S, pn(nb), ps(nb), tn(nb), ts(nb);
  std::vector<tree::tree_p> dv; std::vector<size_t> lnw;
  for(size_t v = 0; v < p; v++) {
    if(U[v] < L[v]) continue;
    const size_t nc1 = xi[v].size() + 1;
    // eta splits on v: the ranges of the other variables below eta do not depend on c
    eta->setv(v); eta->setc((size_t)L[v]);
    double cst = std::log(pv[v]) - std::log((double)(U[v] - L[v] + 1));
    bool okv = true; dv.clear();
    for(size_t a = 0; a < desc.size() && okv; a++) {
      tree::tree_p d = desc[a];
      if(d->getv() == v) { dv.push_back(d); continue; }
      int Ld, Ud; ncut(d, d->getv(), xi, &Ld, &Ud);
      if((int)d->getc() < Ld || (int)d->getc() > Ud) okv = false;
      else cst -= std::log((double)(Ud - Ld + 1));
    }
    if(!okv) continue;
    lnw.clear();
    for(size_t a = 0; a < nb; a++) {
      bool wit = false;
      for(size_t u = 0; u < p && !wit; u++) if(u != v && ncut(leaves[a], u, xi) >= 1) wit = true;
      if(wit) cst += std::log1p(-pg[a]); else lnw.push_back(a);
    }
    // histograms of the routed observations over the cutpoint index: left leaves (prefix) and right leaves (suffix)
    H.assign(nb*nc1, 0.0); S.assign(nb*nc1, 0.0);
    for(size_t k = 0; k < ne; k++) { size_t i = R[k]; int b = kidx[i*p + v]; double y = di.y[i];
      H[la[k]*nc1 + b] += 1.0; S[la[k]*nc1 + b] += y; H[ra[k]*nc1 + b] += 1.0; S[ra[k]*nc1 + b] += y; }
    for(size_t a = 0; a < nb; a++) { pn[a] = 0.0; ps[a] = 0.0; tn[a] = 0.0; ts[a] = 0.0;
      for(size_t b = 0; b < nc1; b++) { tn[a] += H[a*nc1 + b]; ts[a] += S[a*nc1 + b]; }
      for(int b = 0; b < L[v]; b++) { pn[a] += H[a*nc1 + b]; ps[a] += S[a*nc1 + b]; } }
    for(int c = L[v]; c <= U[v]; c++) {
      bool ok = true;
      for(size_t a = 0; a < nb; a++) { pn[a] += H[a*nc1 + c]; ps[a] += S[a*nc1 + c]; }
      for(size_t a = 0; a < nb && ok; a++) { double n = (a < nl) ? pn[a] : tn[a] - pn[a]; if(n < 5.0) ok = false; }
      if(!ok) continue;
      eta->setc((size_t)c);
      double w = cst;
      for(size_t q = 0; q < dv.size() && ok; q++) { int Ld, Ud; ncut(dv[q], v, xi, &Ld, &Ud);
        if((int)dv[q]->getc() < Ld || (int)dv[q]->getc() > Ud) ok = false;
        else w -= std::log((double)(Ud - Ld + 1)); }
      if(!ok) continue;
      for(size_t q = 0; q < lnw.size(); q++) if(ncut(leaves[lnw[q]], v, xi) >= 1) w += std::log1p(-pg[lnw[q]]);
      for(size_t a = 0; a < nb; a++) {
        if(a < nl) w += lh((size_t)pn[a], ps[a], sigma, pi.tau);
        else w += lh((size_t)(tn[a] - pn[a]), ts[a] - ps[a], sigma, pi.tau);
      }
      lw.push_back(w); cv.push_back(v); cc.push_back((size_t)c);
    }
  }
  eta->setv(v0); eta->setc(c0);
}

// Gibbs scan over every internal node of the tree (pre-order): each rule is drawn from rule_weights; the routing of eta's region is
// updated after each draw. The scan keeps the topology, so the set of internal nodes is the same throughout. No tuning constant.
// Counters: stat[6] draws, stat[7] draws that changed the rule.
inline void gibbs_all(tree& x, xinfo& xi, dinfo& di, pinfo& pi, double sigma, std::vector<size_t>& nv, std::vector<double>& pv,
                      const int* kidx, rn& gen, long* stat)
{
  if(x.treesize() == 1) return;
  Route Rt; Rt.build(x, xi, di);
  tree::npv all; x.getnodes(all);
  std::vector<size_t> reg; std::vector<double> lw; std::vector<size_t> cv, cc; std::vector<int> la, ra; std::vector<tree::tree_p> leaves;
  for(size_t a = 0; a < all.size(); a++) {
    tree::tree_p eta = all[a];
    if(eta->getl() == 0) continue;
    Rt.region_of(eta, reg);
    rule_weights(eta, reg, xi, di, pi, sigma, pv, kidx, lw, cv, cc, la, ra, leaves);
    if(lw.empty()) continue;
    double mx = lw[0]; for(size_t k = 1; k < lw.size(); k++) if(lw[k] > mx) mx = lw[k];
    std::vector<double> w(lw.size()); for(size_t k = 0; k < lw.size(); k++) w[k] = std::exp(lw[k] - mx);
    size_t s = draw_w(w, gen);
    if(stat) stat[6]++;
    if(cv[s] == eta->getv() && cc[s] == eta->getc()) continue;
    if(stat) stat[7]++;
    nv[eta->getv()]--; nv[cv[s]]++; eta->setv(cv[s]); eta->setc(cc[s]);
    for(size_t b = 0; b < leaves.size(); b++) Rt.mem[leaves[b]].clear();
    const size_t p = pv.size();
    for(size_t k = 0; k < reg.size(); k++) { size_t i = reg[k]; tree::tree_p nb = leaves[(kidx[i*p + cv[s]] <= (int)cc[s]) ? la[k] : ra[k]];
      Rt.leaf[i] = nb; Rt.mem[nb].push_back(i); }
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
