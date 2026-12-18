#pragma once
#include "physical.hpp"
// The square-waveguide survival function is tabulated in log optical distance.
// Hermite interpolation uses consistent derivatives in the backward pass.
struct Pair {
  double value, derivative;
};
Pair survival(double x) {
  if (x <= -32)
    return {1, 0};
  if (x >= 5) {
    double inv = std::exp(-x);
    return {(4 * inv - 2 * inv * inv) / pi, (-4 * inv + 4 * inv * inv) / pi};
  }
  constexpr double step = 37. / (TABLE - 1);
  double z = (x + 32) / step;
  int i = std::min(TABLE - 2, int(z));
  double u = z - i, y = data.survival[i], a = step * data.slope[i];
  double delta = data.survival[i + 1] - y;
  double b = 3 * delta - 2 * a - step * data.slope[i + 1];
  double d = a + step * data.slope[i + 1] - 2 * delta;
  return {y + u * (a + u * (b + u * d)), (a + u * (2 * b + 3 * d * u)) / step};
}
struct Slab {
  double depth, bulk, SWA, AVT, dS, dT;
};
Slab slab(double log_tau) {
  double t = log_tau > 6.61 ? 745 : std::exp(log_tau);
  double b = std::exp(-t), z = reflectance * reflectance * b * b;
  double T = (1 - reflectance) * (1 - reflectance) * b / (1 - z);
  return {t,
          b,
          (1 - reflectance) * (1 - b),
          T,
          (1 - reflectance) * b * t,
          -T * t * (1 + z) / (1 - z)};
}
// Solve the SWA or AVT equality by safeguarded Newton iteration.
// Retain the optical depth rather than alpha to avoid a thickness-dependent
// grid.
struct Layer {
  array<Slab, N> point;
  Grid constraint;
  double shift, ds;
  void match(const Grid &lf, const Case &c, double guess) {
    double lo = -std::numeric_limits<double>::infinity(), hi = -lo;
    shift = guess;
    for (int iter = 0; iter < 100; ++iter) {
      double val = 0;
      ds = 0;
      for (int i = 0; i < N; i++) {
        if (c.avt && !data.visible[i])
          continue;
        auto b = slab(lf[i] + shift);
        point[i] = b;
        val += c.avt ? data.visible[i] * b.AVT : data.solar[i] * b.SWA;
        ds += c.avt ? data.visible[i] * b.dT : data.solar[i] * b.dS;
      }
      double diff = val - c.target;
      if (std::abs(diff) < 1e-12 && std::abs(ds) >= 1e-14) {
        for (int i = 0; i < N; i++) {
          if (c.avt && !data.visible[i])
            point[i] = slab(lf[i] + shift);
          constraint[i] = c.avt ? data.visible[i] * point[i].dT
                                : data.solar[i] * point[i].dS;
        }
        return;
      }
      if ((c.avt ? -diff : diff) > 0)
        hi = shift;
      else
        lo = shift;
      double y = shift - diff / ds;
      if (!std::isfinite(hi))
        shift += std::clamp(y - shift, .0000000000001, std::ldexp(8., iter));
      else if (!std::isfinite(lo))
        shift -= std::clamp(shift - y, .0000000000001, std::ldexp(8., iter));
      else
        shift = (lo < y && y < hi) ? y : .5 * (lo + hi);
    }
    throw NumericalError{};
  }
};
struct Transport {
  double edge, reabs, de, dr;
};
Transport transport(double log_z, const Slab &b) {
  auto s = survival(log_z);
  double h = -std::log(.5 * (1 + b.bulk));
  double dh = b.depth * b.bulk / (1 + b.bulk);
  double up = std::exp(-kcone * h), dn = std::exp(-kcone * (b.depth - h));
  double loss = .5 * (1 - trap) * (up + dn);
  double dl = -.5 * (1 - trap) * kcone * (up * dh + dn * (b.depth - dh));
  return {trap * s.value, 1 - trap * s.value - loss, trap * s.derivative,
          -trap * s.derivative - dl};
}
