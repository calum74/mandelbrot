// Calculates or fills in every pixel of an image.

#include "calculation_pixmap.hpp"
#include "fractal_calculation.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <mutex>

namespace {
// The slope is about 3 when the boundary of the set is a pixel away, but it's
// astronomical for the few points that are practically on the boundary. They
// would then hide the slopes of all other points when they are interpolated. This
// doesn't change the direction. A much lower limit makes chaotic areas look flat,
// so they flash when zooming if the colour gradient is large.
void limit_slope(fractals::sloping_value &p) {
  constexpr double max_slope = 100;
  const double slope = std::hypot(double(p.dx), double(p.dy));
  if (slope > max_slope) {
    p.dx = float(p.dx * (max_slope / slope));
    p.dy = float(p.dy * (max_slope / slope));
  }
}
} // namespace

fractals::calculation_pixmap::calculation_pixmap(
    view_pixmap &pm, int stride, fractal_calculation &calculation)
    : pixels(pm), async_rendering_sequence(pm.width(), pm.height(), stride),
      calculation(calculation) {

  min_depth = 0;
  max_depth = 0;
  points_calculated = 0;
}

void fractals::calculation_pixmap::calculate_point(int x, int y, int stride) {

  sloping_value point;
  if (const auto &p = pixels(x, y); p.error == 0) {
    point = {p.value, p.dx, p.dy};
  } else {
    ++points_calculated;
    point = calculation.calculate_slope(x, y);
    limit_slope(point);
    pixels(x, y) = {point.value, 0, point.dx, point.dy};
  }
  const double depth = point.value;

  update_depths(depth);

  if (stride > 1 && x > 0 && y > 0) {
    maybe_fill_region(x - stride, y - stride, x, y);
    interpolate_region_smooth(x - stride, y - stride, x, y);
  }
}

void fractals::calculation_pixmap::update_depths(double depth) {
  if (depth > 0) {
    // Technically this is a race condition
    // but we want to capture this here (and not in layer_complete())
    // because we need this in case we abort computation before the first
    // layer is complete.
    if (depth < min_depth || min_depth == 0)
      min_depth = depth;
    if (depth > max_depth)
      max_depth = depth;
  }
}

bool fractals::calculation_pixmap::calculate_tiles(int threads,
                                                   std::atomic<bool> &stop) {
  const int w = pixels.width(), h = pixels.height();

  std::vector<char> needed(pixels.size());
  int known = 0;
  for (int y = 0; y < h; ++y)
    for (int x = 0; x < w; ++x) {
      if (pixels(x, y).error == 0) {
        ++known;
        continue;
      }
      needed[x + y * w] = true;
    }

  std::mutex depths_mutex;
  const bool supported = calculation.calculate_tiles(
      needed, threads, stop, [&](std::span<const calculated_point> points) {
        double min = 0, max = 0;
        for (auto p : points) {
          limit_slope(p.value);
          const auto &v = p.value;
          pixels(p.x, p.y) = {v.value, 0, v.dx, v.dy};
          if (v.value > 0) {
            min = min == 0 ? v.value : std::min(min, v.value);
            max = std::max(max, v.value);
          }
        }
        {
          std::lock_guard<std::mutex> lock(depths_mutex);
          update_depths(min);
          update_depths(max);
        }
        const int count = int(points.size());
        points_calculated += count;
        tile_complete(count);
      });
  if (!supported)
    return false;
  tile_complete(known);
  if (!stop)
    image_updated(1);
  return true;
}

bool fractals::calculation_pixmap::maybe_fill_region(int x0, int y0, int x1,
                                                     int y1) {
  if (x1 - x0 > 2)
    return false;
  auto c00 = pixels(x0, y0);
  auto c10 = pixels(x1, y0);
  auto c01 = pixels(x0, y1);
  auto c11 = pixels(x1, y1);

  // Another thread could still be calculating a corner. Filling the region with
  // an estimated value would mark the finished pixels as unfinished.
  if (c00.error > 0 || c10.error > 0 || c01.error > 0 || c11.error > 0)
    return false;

  // Keep the error of 0, so that the rest of the square isn't calculated. This is
  // much faster inside the set, but can miss a very thin part of its outside.
  if (c00.value == c10.value && c00.value == c11.value &&
      c00.value == c01.value) {
    for (int j = y0; j <= y1; ++j)
      for (int i = x0; i <= x1; ++i)
        pixels(i, j) = c00;
    return true;
  }
  return false;
}

void fractals::calculation_pixmap::interpolate_region_smooth(int x0, int y0,
                                                             int x1, int y1) {
  auto c00 = pixels(x0, y0);
  auto c10 = pixels(x1, y0);
  auto c01 = pixels(x0, y1);
  auto c11 = pixels(x1, y1);

  if (c00.error > 0)
    c00 = c11;
  if (c01.error > 0)
    c01 = c11;
  if (c10.error > 0)
    c10 = c11;

  for (int j = y0; j <= y1; ++j) {
    for (int i = x0; i <= x1; ++i) {
      auto &p = pixels(i, j);
      int new_error = std::min(i - x0, x1 - i) + std::min(j - y0, y1 - j);

      if (new_error > 0 && new_error < p.error) {
        double px = (i - x0) / (double)(x1 - x0);
        double py = (j - y0) / (double)(y1 - y0);
        p = interpolate(c00, c10, c01, c11, px, py, new_error);
      }
    }
  }
}

double fractals::fractal_calculation::average_iterations() const { return 0; }

double fractals::fractal_calculation::average_skipped() const { return 0; }

void fractals::calculation_pixmap::layer_complete(int stride,
                                                  std::atomic<bool> &stop) {
  image_updated(stride);
}
