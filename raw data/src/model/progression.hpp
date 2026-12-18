#pragma once
#include "physical.hpp"
// FC3 is a weighted mixture of three Gaussian-broadened Poisson progressions.
// Sum each progression outwards from its largest term to retain small KS tails.
namespace fc {
constexpr int capacity = 4096;
const auto log_integer = [] {
  array<double, capacity + 2> a{};
  for (int n = 1; n <= capacity + 1; n++)
    a[n] = std::log(double(n));
  return a;
}();
const auto log_factorial = [] {
  array<double, capacity + 1> a{};
  for (int n = 1; n <= capacity; n++)
    a[n] = a[n - 1] + log_integer[n];
  return a;
}();

struct Sample {
  double value, dc, dd, ds, dwidth;
};
struct Progression {
  double c, d, s, width, step, log_s, spacing, decay, offset;
  int last;
  Progression(const double *x, double log_mix) {
    c = std::exp(x[0]);
    d = std::exp(x[1]);
    s = std::exp(x[2]);
    width = std::exp(x[3]);
    if (!(c > 0 && d > 0 && s > 0 && width > 0 &&
          std::isfinite(c + d + s + width)))
      throw NumericalError{};
    log_s = x[2];
    step = d / width;
    spacing = step * step;
    decay = std::exp(-spacing);
    offset = log_mix - s - x[3] - .5 * std::log(2 * pi);
    // w[n+1]/w[n] decreases with n and increases with photon energy.
    // If the bound at m is r, the tail past 2m is <= w[m]*r^(m+1)/(1-r).
    // This remains useful even when d is too small for a geometric cutoff.
    last = 40;
    while (true) {
      int m = last / 2;
      double log_ratio = log_s - log_integer[m + 1] +
                         step * ((data.energy.back() - c) / width - (m + .5) * step);
      if (log_ratio <= -.7 && m * log_ratio <= -58) break;
      if (last == capacity) throw NumericalError{};
      last = std::min(2 * last, capacity);
    }
  }
  Sample at(double energy) const {
    // log(w[n+1]/w[n]) decreases monotonically in n.
    double r = (energy - c) / width, a = log_s + step * (r - .5 * step);
    int m = 0;
    if (a > 0) {
      int upper = last;
      while (m < upper) {
        int mid = (m + upper) / 2;
        if (a > spacing * mid + log_integer[mid + 1])
          m = mid + 1;
        else
          upper = mid;
      }
    }
    r = (energy - c - m * d) / width;
    double sum = 1, first = 0, second = 0;
    if (m < last) {
      double ratio = std::exp(a - spacing * m), term = 1;
      for (int h = 1; h <= last - m; ++h) {
        term *= ratio / (m + h);
        ratio *= decay;
        if (term < 1e-22)
          break;
        sum += term;
        first += h * term;
        second += double(h) * h * term;
      }
    }
    if (m > 0) {
      double ratio = std::exp(spacing * (m - 1) - a), term = 1;
      for (int h = 1; h <= m; ++h) {
        term *= ratio * (m - h + 1);
        ratio *= decay;
        if (term < 1e-22)
          break;
        sum += term;
        first -= h * term;
        second += double(h) * h * term;
      }
    }
    first /= sum;
    second /= sum;
    double center = r - first * step;
    return {offset + m * log_s - log_factorial[m] - .5 * r * r + std::log(sum),
            c * center / width, step * (m * center + r * first - step * second),
            m + first - s, r * r - 2 * r * step * first + spacing * second - 1};
  }
};
struct Spectrum {
  Grid logshape;
  array<array<double, 14>, N> jac;
  void calculate(const Vec &x) {
    double mix[3] = {x[12], x[13], 0};
    double m = std::max({mix[0], mix[1], 0.});
    double norm = m + std::log(std::exp(mix[0] - m) + std::exp(mix[1] - m) +
                               std::exp(-m));
    Progression p[3] = {
        {&x[0], mix[0] - norm}, {&x[4], mix[1] - norm}, {&x[8], -norm}};
    double probabilities[2] = {std::exp(x[12] - norm), std::exp(x[13] - norm)};
    for (int i = 0; i < N; ++i) {
      double E = data.energy[i];
      Sample v[3] = {p[0].at(E), p[1].at(E), p[2].at(E)};
      double peak = std::max({v[0].value, v[1].value, v[2].value});
      double weights[3], total = 0;
      for (int j = 0; j < 3; ++j)
        total += weights[j] = std::exp(v[j].value - peak);
      logshape[i] = peak + std::log(total * E);
      if (!std::isfinite(logshape[i]))
        throw NumericalError{};
      for (int j = 0; j < 3; ++j) {
        double w = weights[j] / total;
        jac[i][4 * j] = w * v[j].dc;
        jac[i][4 * j + 1] = w * v[j].dd;
        jac[i][4 * j + 2] = w * v[j].ds;
        jac[i][4 * j + 3] = w * v[j].dwidth;
        if (j < 2)
          jac[i][12 + j] = w - probabilities[j];
      }
    }
  }
};
} // namespace fc
