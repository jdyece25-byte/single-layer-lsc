#pragma once
#include "progression.hpp"
#include "diode.hpp"
#include "optics.hpp"

// Integrate the linear interpolant from Eg to Emax and differentiate its lower
// limit.
struct Window {
  int i;
  double a, left, right;
  explicit Window(double gap) {
    i = std::clamp(
        int(std::upper_bound(data.energy.begin(), data.energy.end(), gap) -
            data.energy.begin()) -
            1,
        0, N - 2);
    double h = data.energy[i + 1] - data.energy[i];
    a = (data.energy[i + 1] - gap) / h;
    left = .5 * h * a * a;
    right = data.weight[i + 1] - .5 * h + h * a - left;
  }
  double fraction(int j) const {
    if (j < i)
      return 0;
    if (j > i + 1)
      return 1;
    return (j == i ? left : right) / data.weight[j];
  }
};

struct Model {
  Case c;
  fc::Spectrum spectrum;
  Layer layer;
  Grid mass;
  array<Transport, N> path;
  double previous_shift = 0;
  double S, T, R, OI, H, mu, Tr, edge_energy;
  void prepare(const Vec &x) {
    spectrum.calculate(x);
    auto &lf = spectrum.logshape;
    layer.match(lf, c, previous_shift);
    previous_shift = layer.shift;
    double peak = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < N; i++) {
      mass[i] = lf[i] + data.ks[i];
      peak = std::max(peak, mass[i]);
    }
    double norm = 0;
    for (double &m : mass)
      norm += m = std::exp(m - peak);
    double log_distance = layer.shift + std::log(4 * kpath * c.G);
    S = T = R = OI = H = mu = Tr = edge_energy = 0;
    for (int i = 0; i < N; ++i) {
      double E = data.energy[i], p = (mass[i] /= norm);
      auto b = layer.point[i];
      auto v = path[i] = transport(lf[i] + log_distance, b);
      S += data.solar[i] * b.SWA;
      T += data.visible[i] * b.AVT;
      H += data.heat[i] * b.SWA;
      OI += p * b.SWA;
      R += p * v.reabs;
      mu += p * E;
      Tr += p * E * v.reabs;
      edge_energy += p * E * v.edge;
    }
  }
  Evaluation power(double gap) const {
    Window w(gap);
    double U = 0, one_sun = 0;
    for (int i = w.i; i < N; i++) {
      U += w.fraction(i) * mass[i] * path[i].edge;
      one_sun += w.fraction(i) * data.solar[i];
    }
    // Exactly five generations including the first emission.
    double z = c.Q * R, gain = 1 + z * (1 + z * (1 + z * (1 + z))),
           dg = c.Q * (1 + z * (2 + z * (3 + 4 * z)));
    double factor = data.current * c.G * c.Q;
    double jph = factor * S * U * gain;
    double j0 = radiative(gap) / c.ere();
    auto cell = mpp(c, gap, jph, j0);
    double opt = c.Q * S * gain * edge_energy * data.current / data.power;
    double heat = H - c.Q * S * mu + c.Q * S * (gain * Tr - (gain - 1) * mu);
    Evaluation e{cell.pce,
                 S,
                 T,
                 OI,
                 jph,
                 j0,
                 one_sun * data.current,
                 opt,
                 layer.shift - std::log(c.t),
                 heat,
                 mu,
                 R,
                 {}};
    // Reverse accumulation: include KS normalization, recycling, and amplitude
    // constraint.
    double common = cell.d_jph * factor;
    double dS = common * U * gain, dU = common * S * gain,
           dR = common * S * U * dg;
    Grid direct, shape;
    double dshift = 0;
    for (int i = 0; i < N; ++i) {
      double m = mass[i], weight = w.fraction(i);
      auto v = path[i];
      direct[i] = dS * data.solar[i] * layer.point[i].dS +
                  m * (dR * v.dr + dU * weight * v.de);
      dshift += direct[i];
      shape[i] = m * (dR * (v.reabs - R) + dU * (weight * v.edge - U));
    }
    for (int i = 0; i < N; ++i) {
      double adj =
          shape[i] + direct[i] - (dshift / layer.ds) * layer.constraint[i];
      for (int k = 0; k < D - 1; ++k)
        e.gradient[k] += adj * spectrum.jac[i][k];
    }
    auto density = [&](int j) {
      return mass[j] * path[j].edge / data.weight[j];
    };
    e.gradient.back() =
        cell.d_gap - dU * (w.a * density(w.i) + (1 - w.a) * density(w.i + 1));
    if (!std::isfinite(e.pce))
      throw NumericalError{};
    for (double g : e.gradient)
      if (!std::isfinite(g))
        throw NumericalError{};
    return e;
  }
  Evaluation evaluate(const Vec &x) {
    prepare(x);
    return power(x.back());
  }
};
