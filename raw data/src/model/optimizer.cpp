#include "forward.hpp"
#include <cstring>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif

API void initialize(const double *solar, const double *lookup, double power,
                    double current) {
  for (int i = 0; i < N; i++) {
    data.energy[i] = solar[5 * i];
    data.weight[i] = solar[5 * i + 1];
    data.solar[i] = solar[5 * i + 2];
    data.visible[i] = solar[5 * i + 3];
    data.heat[i] = solar[5 * i + 4];
    data.ks[i] = std::log(data.weight[i] * data.energy[i] * data.energy[i]) -
                 data.energy[i] / VT;
  }
  for (int i = 0; i < TABLE; i++) {
    data.survival[i] = lookup[3 * i + 1];
    data.slope[i] = lookup[3 * i + 2];
  }
  data.power = power;
  data.current = current;
}
Matrix identity() {
  Matrix h{};
  for (int i = 0; i < D; i++)
    h[i][i] = 1;
  return h;
}
Vec product(const Matrix &h, const Vec &v) {
  Vec z;
  for (int i = 0; i < D; i++)
    z[i] = dot(h[i], v);
  return z;
}
void update(Matrix &h, const Vec &step, const Vec &delta) {
  double curv = dot(step, delta);
  if (curv <= 1e-12 * std::sqrt(dot(step, step) * dot(delta, delta))) {
    h = identity();
    return;
  }
  Vec z = product(h, delta);
  double a = (1 + dot(z, delta) / curv) / curv;
  for (int i = 0; i < D; i++)
    for (int j = 0; j < D; j++)
      h[i][j] +=
          a * step[i] * step[j] - (z[i] * step[j] + step[i] * z[j]) / curv;
}
void project(Vec &ascent, double gap) {
  if (gap <= data.energy.front() + 1e-8)
    ascent.back() = std::max(0., ascent.back());
  if (gap >= data.energy.back() - 1e-8)
    ascent.back() = std::min(0., ascent.back());
}
// If the initial EQE gate passes essentially no photons, adjust only Eg.
void recover(Model &model, Vec &x, Evaluation &e) {
  double lo = data.energy.front(), hi = data.energy.back();
  auto visit = [&](double gap) {
    auto y = model.power(gap);
    if (y.pce > e.pce) {
      e = y;
      x.back() = gap;
    }
    return y.pce;
  };
  for (int i = 0; i < N; i += 32)
    visit(data.energy[i]);
  visit(lo + .001);
  visit(hi - .001);
  int j =
      int(std::lower_bound(data.energy.begin(), data.energy.end(), x.back()) -
          data.energy.begin());
  lo = data.energy[std::max(0, j - 32)];
  hi = data.energy[std::min(N - 1, j + 32)];
  while (hi - lo > 1e-5) {
    double left = lo + (hi - lo) / 3, right = hi - (hi - lo) / 3;
    if (visit(left) < visit(right))
      lo = left;
    else
      hi = right;
  }
}
API int solve(const double *args, double *parameters, double *out,
              double *spectra, int limit) {
  try {
    Model model{};
    model.c = {args[0], args[1], args[2], args[3], int(args[4]), bool(args[5])};
    Vec x;
    std::copy_n(parameters, D, x.begin());
    auto e = model.evaluate(x);
    bool rescue = limit > 0 && e.pce <= 1e-10;
    if (rescue)
      recover(model, x, e);
    Matrix h = identity();
    int it = 0, calls = 1, stop = 0;
    for (; it < limit; it++) {
      Vec g = e.gradient;
      project(g, x.back());
      if (e.pce <= 1e-10) {
        stop = 3;
        break;
      }
      if (maximum(g) <= 1e-4) {
        stop = 1;
        break;
      }
      Vec direction = product(h, g);
      if (dot(direction, e.gradient) <= 0) {
        h = identity();
        direction = g;
      }
      project(direction, x.back());
      double step = 1 / std::max(1., maximum(direction));
      bool accepted = false;
      for (int k = 0; k < 32; k++, step *= .5) {
        Vec y, delta, change;
        for (int j = 0; j < D; j++)
          y[j] = x[j] + step * direction[j];
        y.back() =
            std::clamp(y.back(), data.energy.front(), data.energy.back());
        for (int j = 0; j < D; j++)
          delta[j] = y[j] - x[j];
        double slope = dot(e.gradient, delta);
        if (slope <= 0)
          continue;
        try {
          ++calls;
          model.previous_shift = e.log_amplitude + std::log(model.c.t);
          auto next = model.evaluate(y);
          if (next.pce < e.pce + 1e-4 * slope)
            continue;
          for (int j = 0; j < D; j++)
            change[j] = e.gradient[j] - next.gradient[j];
          update(h, delta, change);
          x = y;
          e = next;
          accepted = true;
          break;
        } catch (const NumericalError &) {
        }
      }
      if (!accepted) {
        stop = 2;
        break;
      }
    }
    if (spectra) {
      model.previous_shift = e.log_amplitude + std::log(model.c.t);
      e = model.evaluate(x);
      for (int i = 0; i < N; i++) {
        spectra[i] = model.spectrum.logshape[i] + e.log_amplitude;
        spectra[N + i] = model.mass[i] / data.weight[i];
        spectra[2 * N + i] = model.path[i].edge;
        spectra[3 * N + i] = model.path[i].reabs;
      }
    }
    auto pg = e.gradient;
    project(pg, x.back());
    double values[] = {e.pce,        e.solar_abs,     e.avt,
                       e.overlap,    e.photocurrent,  e.j0,
                       e.j1sun,      e.eta_opt,       e.log_amplitude,
                       e.heat,       e.mean_emission, e.reabs,
                       maximum(pg),  double(it),      double(calls),
                       double(stop), double(rescue)};
    std::copy_n(values, 17, out);
    std::copy_n(e.gradient.data(), D, out + 17);
    std::copy_n(x.data(), D, parameters);
    return 0;
  } catch (...) {
    return 1;
  }
}
