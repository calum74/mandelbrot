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
    view_pixmap &pm, int stride, fractal_calculation &calculation,
    std::optional<pixel_symmetry> sym)
    : pixels(pm), async_rendering_sequence(pm.width(), pm.height(), stride),
      calculation(calculation), symmetry(std::move(sym)) {

  min_depth = 0;
  max_depth = 0;
  points_calculated = 0;
  points_copied = 0;

  if (symmetry) {
    copies = std::vector<copied_value>(pm.size());
    for (auto &c : copies)
      c.value.store(std::numeric_limits<double>::quiet_NaN(),
                    std::memory_order_relaxed);
  }
}

void fractals::calculation_pixmap::calculate_point(int x, int y, int stride) {

  sloping_value point;
  bool copied = false;
  if (const auto &p = pixels(x, y); p.error == 0) {
    point = {p.value, p.dx, p.dy};
  } else {
    ++points_calculated;
    if (symmetry) {
      const auto &copy = copies[x + y * pixels.width()];
      point.value = copy.value.load(std::memory_order_acquire);
      copied = !std::isnan(point.value);
      if (copied) {
        point.dx = copy.dx.load(std::memory_order_relaxed);
        point.dy = copy.dy.load(std::memory_order_relaxed);
        ++points_copied;
      }
    }
    if (!copied) {
      point = calculation.calculate_slope(x, y);
      limit_slope(point);
    }
    pixels(x, y) = {point.value, 0, point.dx, point.dy};
  }
  const double depth = point.value;

  // If this was copied then so were the others
  if (symmetry && !copied)
    symmetry->for_each_copy(x, y, [&](int x2, int y2, const auto &turn) {
      auto &copy = copies[x2 + y2 * pixels.width()];
      copy.dx.store(turn.cos * point.dx - turn.sin * point.dy,
                    std::memory_order_relaxed);
      copy.dy.store(turn.sin * point.dx + turn.cos * point.dy,
                    std::memory_order_relaxed);
      copy.value.store(depth, std::memory_order_release);
    });

  update_depths(depth);

#if 1
  if (stride > 1 && x > 0 && y > 0) {
    maybe_fill_region(x - stride, y - stride, x, y);
    interpolate_region_smooth(x - stride, y - stride, x, y);
  }
#endif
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

  // Only calculate the first of each set of symmetrical pixels
  std::vector<char> needed(pixels.size());
  int known = 0;
  for (int y = 0; y < h; ++y)
    for (int x = 0; x < w; ++x) {
      if (pixels(x, y).error == 0) {
        ++known;
        continue;
      }
      bool first = true;
      if (symmetry)
        symmetry->for_each_copy(x, y, [&](int x2, int y2, const auto &) {
          if (needed[x2 + y2 * w])
            first = false;
        });
      needed[x + y * w] = first;
    }

  std::mutex depths_mutex;
  const bool supported = calculation.calculate_tiles(
      needed, threads, stop, [&](std::span<const calculated_point> points) {
        int copied = 0;
        double min = 0, max = 0;
        for (auto p : points) {
          limit_slope(p.value);
          const auto &v = p.value;
          pixels(p.x, p.y) = {v.value, 0, v.dx, v.dy};
          if (symmetry)
            symmetry->for_each_copy(
                p.x, p.y, [&](int x, int y, const auto &turn) {
                  auto &copy = pixels(x, y);
                  if (copy.error == 0)
                    return;
                  copy = {v.value, 0, turn.cos * v.dx - turn.sin * v.dy,
                          turn.sin * v.dx + turn.cos * v.dy};
                  ++copied;
                });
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
        const int count = int(points.size()) + copied;
        points_calculated += count;
        points_copied += copied;
        tile_complete(count);
      });
  if (!supported)
    return false;
  tile_complete(known);
  if (!stop)
    layer_complete2(1);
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

  // If all 4 corners have the same colour, claim that the filled in colour is
  // accurate and does not need to be recalculated 1 means more speed 0 means
  // more accuracy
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

void fractals::calculation_pixmap::interpolate_region(int cx, int cy, int x0,
                                                      int y0, int x1, int y1) {
  // This function isn't used

  auto &c = pixels(cx, cy);
  assert(x0 >= 0);
  assert(x1 < pixels.width());
  assert(y0 >= 0);
  assert(y0 < pixels.height());

  // Solid colour
  for (int j = y0; j <= y1; ++j) {
    int dy = j - cy;
    int ey = dy < 0 ? -dy : dy;
    for (int i = x0; i <= x1; ++i) {
      int dx = i - cx;
      int ex = dx < 0 ? -dx : dx;
      int error = ex + ey; // Manhattan distance
      auto &p = pixels(i, j);
      // This gives the artistic effects on the zoom
      if (error < p.error) {
        p = c;
        p.error = error;
      }
    }
  }
}

double fractals::fractal_calculation::average_iterations() const { return 0; }

double fractals::fractal_calculation::average_skipped() const { return 0; }

void fractals::fractal_calculation::initialize(const view_coords &c, int x,
                                               int y, std::atomic<bool> &stop) {
}

void fractals::calculation_pixmap::layer_complete(int stride,
                                                  std::atomic<bool> &stop) {

#if 0
  // Problem is that this is single-threaded
  // We can disable this but it leaves bad blocks in the image
  if (stride > 1) {
    rendering_sequence tmp_seq(width, height, stride);
    int x, y, s;
    bool c;
    while (tmp_seq.next(x, y, s, c) && !stop)
      if (x > 0 && y > 0) {
        maybe_fill_region(x - stride, y - stride, x, y);
        interpolate_region_smooth(x - stride, y - stride, x, y);
      }
  }
#endif

  layer_complete2(stride);
}
