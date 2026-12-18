#pragma once
#include "physical.hpp"
// Hemispherical Planck flux above the tunable step EQE threshold (A/m²).
// Expansion of 1/(exp(E/VT)-1) integrated analytically, Eg >= 0.30 eV.
double radiative(double gap) {
  constexpr double h = 6.62607015e-34, c = 299792458.;
  constexpr double scale =
      2 * pi * electron * electron * electron * electron / (h * h * h * c * c);
  double sum = 0;
  for (int m = 1; m <= 5; m++) {
    double v = VT / m;
    sum += v * std::exp(-gap / v) * (gap * gap + 2 * v * (gap + v));
  }
  return scale * sum;
}
double dj0(double gap) {
  constexpr double h = 6.62607015e-34, c = 299792458.;
  constexpr double scale =
      2 * pi * electron * electron * electron * electron / (h * h * h * c * c);
  return -scale * gap * gap / std::expm1(gap / VT);
}
