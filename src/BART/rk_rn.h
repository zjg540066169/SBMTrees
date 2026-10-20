/*
 *  rk_rn: rn implementation backed by a private randomkit stream, so BART
 *  tree draws can run outside the R API (R's RNG and allocator are not
 *  thread-safe). Mirrors the algorithm structure of arn (rn.h) with
 *  R draws replaced by rk primitives. One instance per bart_model; seed
 *  from the R RNG in serial context before any parallel region.
 */

#ifndef GUARD_rk_rn_h
#define GUARD_rk_rn_h

#include <cmath>
#include <vector>
#include "randomkit.h"
#include "rn.h"

class rk_rn : public rn
{
 public:
  rk_rn() { rk_seed(4357UL, &st); }
  virtual ~rk_rn() {}

  void seed(unsigned long s) { rk_seed(s, &st); }

  virtual double normal() { return rk_gauss(&st); }
  virtual double uniform() { return rk_double(&st); }

  virtual double exp() {
    double u = this->uniform();
    while(u <= 0.) u = this->uniform();
    return -std::log(u);
  }

  virtual double chi_square(double df) { return this->gamma(df / 2., 0.5); }

  virtual double log_gamma(double shape) {
    double y = std::log(this->gamma(shape + 1., 1.)), z = std::log(this->uniform()) / shape;
    return y + z;
  }

  // Marsaglia-Tsang, with the shape<1 boost; shape<0.01 handled on the log
  // scale exactly as arn does.
  virtual double gamma(double shape, double rate) {
    if(shape < 0.01) return ::exp(this->log_gamma(shape)) / rate;
    if(shape < 1.) {
      double u = this->uniform();
      while(u <= 0.) u = this->uniform();
      return this->gamma(shape + 1., rate) * std::pow(u, 1. / shape);
    }
    double d = shape - 1. / 3., c = 1. / std::sqrt(9. * d);
    for(;;) {
      double x, v;
      do { x = this->normal(); v = 1. + c * x; } while(v <= 0.);
      v = v * v * v;
      double u = this->uniform();
      if(u < 1. - 0.0331 * x * x * x * x) return d * v / rate;
      if(std::log(u) < 0.5 * x * x + d * (1. - v + std::log(v))) return d * v / rate;
    }
  }

  virtual double beta(double a, double b) {
    double x1 = this->gamma(a, 1.), x2 = this->gamma(b, 1.);
    return x1 / (x1 + x2);
  }

  virtual size_t discrete() {
    size_t p = wts.size(), x = 0;
    double u = this->uniform(), cum = 0.;
    for(size_t j = 0; j < p; j++) {
      cum += wts[j];
      if(u <= cum) { x = j; break; }
      x = j;
    }
    return x;
  }

  virtual size_t geometric(double p) {
    double u = this->uniform();
    while(u <= 0.) u = this->uniform();
    return (size_t)std::floor(std::log(u) / std::log1p(-p));
  }

  virtual void set_wts(std::vector<double>& _wts) {
    double smw = 0.;
    wts.clear();
    for(size_t j = 0; j < _wts.size(); j++) smw += _wts[j];
    for(size_t j = 0; j < _wts.size(); j++) wts.push_back(_wts[j] / smw);
  }

  virtual std::vector<double> log_dirichlet(std::vector<double>& alpha) {
    size_t k = alpha.size();
    std::vector<double> draw(k);
    for(size_t j = 0; j < k; j++) draw[j] = this->log_gamma(alpha[j]);
    double mx = draw[0], sm = 0.;
    for(size_t i = 0; i < draw.size(); i++) if(draw[i] > mx) mx = draw[i];
    for(size_t i = 0; i < draw.size(); i++) sm += std::exp(draw[i] - mx);
    double lse = mx + std::log(sm);
    for(size_t j = 0; j < k; j++) draw[j] -= lse;
    return draw;
  }

 private:
  rk_state st;
  std::vector<double> wts;
};

#endif
