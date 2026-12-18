#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
using std::array;
constexpr int N = 416, D = 15, TABLE = 8193;
using Grid = array<double, N>;
using Vec = array<double, D>;
using Matrix = array<Vec, D>;
constexpr double pi = 3.141592653589793, electron = 1.602176634e-19;
constexpr double VT = 300 * 1.380649e-23 / electron;
constexpr double indexPMMA = 1.50, reflectance = 0.04;
const double trap = std::sqrt(1 - 1 / (indexPMMA * indexPMMA));
double correction(double n) { return std::acosh(n) / std::acos(1 / n); }
const double kpath = correction(indexPMMA), kcone = correction(1 / trap);

struct Data {
  Grid energy, weight, solar, visible, heat, ks;
  array<double, TABLE> survival, slope;
  double power, current;
} data;

struct Case {
  double G, t, Q, target;
  int mask;  // bits 0, 1, 2 select 1% ERE, series resistance and shunt conductance
  double ere() const { return (mask & 1) ? 0.01 : 1.0; }
  bool avt;
};
struct Evaluation {
  double pce, solar_abs, avt, overlap, photocurrent, j0, j1sun, eta_opt,
      log_amplitude, heat, mean_emission, reabs;
  Vec gradient;
};
struct NumericalError {};
double dot(const Vec &x, const Vec &y) {
  double s = 0;
  for (int i = 0; i < D; ++i)
    s += x[i] * y[i];
  return s;
}
double maximum(const Vec &x) {
  double m = 0;
  for (double v : x)
    m = std::max(m, std::abs(v));
  return m;
}
