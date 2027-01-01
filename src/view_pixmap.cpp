// Moves, zooms and rotates images.

#include "view_pixmap.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <future>
#include <limits>
#include <thread>
#include <vector>

constexpr fractals::error_value<double> missing_value{
    std::numeric_limits<double>::quiet_NaN(), 127};

namespace fractals {
template <typename ErrorFn>
void interpolate_values(const view_pixmap &src, view_pixmap &dest, double dx,
                        double dy, double r, ErrorFn fn) {

  for (int j = 0; j < dest.height(); ++j)
    for (int i = 0; i < dest.width(); ++i) {
      double rx = r * i + dx, ry = r * j + dy;
      int i2 = rx;
      int j2 = ry;
      auto &to_pixel = dest(i, j);
      if (i2 >= 0 && i2 < dest.width() && j2 >= 0 && j2 < dest.height()) {
        rx -= i2;
        ry -= j2;
        auto &from_pixel_00 = src(i2, j2);
        auto &from_pixel_10 = src(i2 + 1 < dest.width() ? i2 + 1 : i2, j2);
        auto &from_pixel_01 = src(i2, j2 + 1 < dest.height() ? j2 + 1 : j2);
        auto &from_pixel_11 = src(i2 + 1 < dest.width() ? i2 + 1 : i2,
                                  j2 + 1 < dest.height() ? j2 + 1 : j2);

        auto to_error =
            std::max(std::max(from_pixel_00.error, from_pixel_10.error),
                     std::max(from_pixel_01.error, from_pixel_11.error));
        to_pixel = interpolate(from_pixel_00, from_pixel_10, from_pixel_01,
                               from_pixel_11, rx, ry, fn(to_error));
        to_pixel.dx *= float(r);
        to_pixel.dy *= float(r);
      } else {
        to_pixel = missing_value;
      }
    }
}
} // namespace fractals

void fractals::interpolate_values(const view_pixmap &src, view_pixmap &dest,
                                  double dx, double dy, double r) {
  interpolate_values(src, dest, dx, dy, r, [&](int e) { return e; });
}

void fractals::map_values(const view_pixmap &src, view_pixmap &dest, double dx,
                          double dy, double r) {
  bool zoom_eq = r == 1.0;
  bool zoom_out = r > 1.0;

  interpolate_values(src, dest, dx, dy, r, [&](int e) {
    return zoom_eq ? e : zoom_out ? 20 : e > 20 ? e : e + 1;
  });
}

void fractals::invalidate_values(view_pixmap &pm) {
  for (auto &p : pm)
    p.error = 127;
}

double fractals::pixel_transform::scale() const {
  return std::sqrt(std::abs(a * d - b * c));
}

fractals::pixel_transform
fractals::pixel_transform::after(const pixel_transform &t) const {
  return {a * t.a + b * t.c,        a * t.b + b * t.d,
          c * t.a + d * t.c,        c * t.b + d * t.d,
          a * t.dx + b * t.dy + dx, c * t.dx + d * t.dy + dy};
}

fractals::pixel_transform
fractals::pixel_transform::zoom_and_rotate(double ratio, double angle, double x,
                                           double y, double pixel_aspect) {
  // Rows are numbered downwards, but the imaginary axis points up
  const double u = ratio * std::cos(angle), v = ratio * std::sin(angle);
  pixel_transform t{u, v * pixel_aspect, -v / pixel_aspect, u};
  t.dx = x - (t.a * x + t.b * y);
  t.dy = y - (t.c * x + t.d * y);
  return t;
}

namespace {
class pixel_sampler {
public:
  pixel_sampler(const fractals::pixel_source &source, bool keep_inside)
      : src(source.values), t(source.transform), scale(t.scale()),
        keep_inside(keep_inside) {}

  fractals::error_value<double> operator()(int i, int j) const {
    // Closer than this is the same place
    constexpr double epsilon = 1e-4;
    double x = t.a * i + t.b * j + t.dx, y = t.c * i + t.d * j + t.dy;
    // This also excludes NaN
    if (!(x > -epsilon && x < src.width() && y > -epsilon && y < src.height()))
      return missing_value;
    const int x0 = std::min(int(x + epsilon), src.width() - 1);
    const int y0 = std::min(int(y + epsilon), src.height() - 1);
    x -= x0;
    y -= y0;
    const bool on_column = x < epsilon, on_row = y < epsilon;
    const auto &p00 = src(x0, y0);
    if (on_column && on_row)
      return with_slope(p00, to_error(p00.error, 0));

    const int x1 = on_column ? x0 : std::min(x0 + 1, src.width() - 1);
    const int y1 = on_row ? y0 : std::min(y0 + 1, src.height() - 1);
    const auto &p10 = src(x1, y0), &p01 = src(x0, y1), &p11 = src(x1, y1);

    const int error =
        std::max({p00.error, p10.error, p01.error, p11.error});
    const int inside =
        (p00.value == 0) + (p10.value == 0) + (p01.value == 0) + (p11.value == 0);
    if (inside == 4)
      return {0, to_error(error, keep_inside && error == 0 ? 0 : 1), 0, 0};
    if (inside > 0) {
      // 0 isn't really a depth, so don't mix it with the others
      const auto &nearest = y < 0.5 ? (x < 0.5 ? p00 : p10) : (x < 0.5 ? p01 : p11);
      return with_slope(nearest, to_error(error, 1));
    }
    return with_slope(fractals::interpolate(p00, p10, p01, p11, x, y, error),
                      to_error(error, 1));
  }

private:
  const fractals::view_pixmap &src;
  const fractals::pixel_transform t;
  const double scale;
  const bool keep_inside;

  // Converts the slope to the new size and direction of a pixel
  fractals::error_value<double> with_slope(fractals::error_value<double> p,
                                           int error) const {
    return {p.value, error, float(t.a * p.dx + t.c * p.dy),
            float(t.b * p.dx + t.d * p.dy)};
  }

  // Converts the distance to the new size of a pixel
  int to_error(int error, int extra) const {
    if (error >= missing_value.error)
      return missing_value.error;
    return std::min<double>(std::ceil(error / scale) + extra,
                            missing_value.error - 1);
  }
};
} // namespace

int fractals::transform_values(const pixel_source &source1,
                               const pixel_source &source2, view_pixmap &dest,
                               bool keep_inside, int threads) {
  const pixel_sampler sample1(source1, keep_inside),
      sample2(source2, keep_inside);
  constexpr int band = 32;
  std::atomic<int> next = 0, accurate = 0;
  auto work = [&] {
    for (int begin; (begin = next.fetch_add(band)) < dest.height();) {
      int count = 0;
      for (int j = begin; j < std::min(begin + band, dest.height()); ++j)
        for (int i = 0; i < dest.width(); ++i) {
          auto p = sample1(i, j);
          if (p.error > 0) {
            auto p2 = sample2(i, j);
            if (p2.error < p.error)
              p = p2;
          }
          count += p.error == 0;
          dest(i, j) = p;
        }
      accurate += count;
    }
  };
  std::vector<std::future<void>> workers;
  for (int i = 1; i < threads; ++i)
    workers.push_back(std::async(std::launch::async, work));
  work();
  for (auto &w : workers)
    w.get();
  return accurate;
}
