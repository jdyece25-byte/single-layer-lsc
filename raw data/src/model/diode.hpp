#pragma once
#include "radiative.hpp"
// J is per cell area. U is internal voltage, V=U-Rs*J. Report power per top
// area.
struct Power {
  double pce, d_jph, d_gap;
};
Power mpp(const Case &c, double gap, double jph, double j0) {
  if (jph <= 0)
    return {};

  double rs = (c.mask & 2) ? 1.0590689429943045e-4 : 0;
  double sh = (c.mask & 4) ? 1e4 / 1915.5083744666904 : 0;
  constexpr double v = VT;
  double left = 0, right = v * std::log1p(jph / j0);
  if (sh > 0)
    right = std::min(right, jph / sh);
  double u = right - v * std::log1p(right / v);
  if (u <= 0 || u >= right)
    u = right / 2;
  for (int n = 0; n < 75; n++) {
    double a = j0 * std::exp(u / v);
    double j = jph - j0 * std::expm1(u / v) - sh * u;
    double dj = -a / v - sh;
    double d = u - 2 * rs * j;
    double f = j + d * dj;
    if (f > 0)
      left = u;
    else
      right = u;
    if (right - left < 2e-15 || std::abs(f) < 1e-13 * jph)
      break;
    double df = 2 * dj * (1 - rs * dj) - d * a / (v * v);
    double y = u - f / df;
    u = (y > left && y < right && d >= 0) ? y : .5 * (left + right);
  }
  double mult = std::expm1(u / v);
  double j = jph - j0 * mult - sh * u;
  double scale = 100 / (data.power * c.G);
  double d = scale * (u - 2 * rs * j);
  return {scale * j * (u - rs * j), d, -d * mult * (dj0(gap) / c.ere())};
}
