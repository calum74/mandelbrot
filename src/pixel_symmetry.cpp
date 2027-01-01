// Finds which parts of a view are symmetrical. See doc/symmetry.md.

#include "pixel_symmetry.hpp"
#include "fractal_calculation.hpp"

#include <algorithm>
#include <cmath>
#include <future>
#include <numbers>

namespace {
// The maximum distance (in pixels) between a pixel and the point that really has
// the same value. A larger distance doesn't save much more time.
constexpr double max_error = 0.1;

constexpr int num_rings = 18;
constexpr double first_radius = 3;

// How many points to test in each half of a ring
constexpr int test_angles = 16;

// How far the center can be from a pixel or a corner if the grid can't move
constexpr double max_misalignment = 0.01;
} // namespace

double fractals::pixel_symmetry::distance_squared(double x, double y) const {
  // This is exactly the same for all rotations of a pixel
  double dx = 2 * x - center_x2, dy = (2 * y - center_y2) * aspect;
  return 0.25 * (dx * dx + dy * dy);
}

int fractals::pixel_symmetry::order(int x, int y) const {
  auto d = distance_squared(x, y);
  auto r = std::upper_bound(
      rings.begin(), rings.end(), d,
      [](double d, const ring &r) { return d < r.outer_radius_squared; });
  return r == rings.end() ? 1 : r->order;
}

double fractals::pixel_symmetry::saving() const {
  // A sample is good enough
  constexpr int step = 8;
  double calculated = 0;
  int total = 0;
  for (int y = step / 2; y < height; y += step)
    for (int x = step / 2; x < width; x += step) {
      int same = 1;
      for_each_copy(x, y, [&](int, int, auto) { ++same; });
      calculated += 1.0 / same;
      ++total;
    }
  return total ? 1 - calculated / total : 0;
}

std::optional<fractals::pixel_symmetry> fractals::pixel_symmetry::find(
    const fractal_calculation &calculation, int w, int h, double center_x,
    double center_y, int power, double pixel_aspect,
    std::optional<grid_shift> shift, int threads, std::atomic<bool> &stop) {

  // Far away centers aren't useful, and could overflow
  if (!possible(power) || !(std::abs(center_x) < 10.0 * w) ||
      !(std::abs(center_y) < 10.0 * h))
    return std::nullopt;

  pixel_symmetry result;
  result.width = w;
  result.height = h;
  result.aspect = pixel_aspect;

  // For a quarter turn, the center must be on a pixel or on a corner, but not on
  // an edge. So the sum of center_x2 and center_y2 must be even.
  const bool quarter_turns = pixel_aspect == 1;

  double x2 = 2 * (center_x - (shift ? shift->x : 0));
  double y2 = 2 * (center_y - (shift ? shift->y : 0));
  result.center_x2 = static_cast<int>(std::lround(x2));
  result.center_y2 = static_cast<int>(std::lround(y2));
  if (quarter_turns && (result.center_x2 + result.center_y2) % 2 != 0) {
    // Move whichever coordinate is closer to the next position
    double ex = x2 - result.center_x2, ey = y2 - result.center_y2;
    if (std::abs(ex) > std::abs(ey))
      result.center_x2 += ex < 0 ? -1 : 1;
    else
      result.center_y2 += ey < 0 ? -1 : 1;
  }
  if (shift) {
    if (std::hypot(x2 - result.center_x2, y2 - result.center_y2) >
        2 * max_misalignment)
      return std::nullopt;
    result.offset = *shift;
  } else {
    result.offset = {center_x - 0.5 * result.center_x2,
                     center_y - 0.5 * result.center_y2};
  }

  double last_radius = 0;
  for (int x : {0, w})
    for (int y : {0, h})
      last_radius = std::max(last_radius,
                             std::sqrt(result.distance_squared(x, y)) + 1);
  auto radius = [&](double ring) {
    return first_radius *
           std::pow(last_radius / first_radius, ring / num_rings);
  };

  // Whether a rotation by 1/order works, everywhere in a ring where it's visible
  auto test = [&](int ring, int order) {
    bool visible = false;
    for (int i = 0; i < test_angles && !stop; ++i) {
      double angle = std::numbers::pi * (i + 0.31) / test_angles;
      double r = radius(ring + 0.5 * (i % 3));
      double u = r * std::cos(angle), v = r * std::sin(angle);
      // Rotated by a half or a quarter turn
      double u2 = order == 2 ? -u : -v, v2 = order == 2 ? -v : u;

      // The opposite points are just as good
      auto is_visible = [&](double u, double v) {
        double x = center_x + u, y = center_y + v / pixel_aspect;
        return x > -1 && x < w && y > -1 && y < h;
      };
      if (!(is_visible(u, v) && is_visible(u2, v2)) &&
          !(is_visible(-u, -v) && is_visible(-u2, -v2)))
        continue;

      visible = true;
      if (!(calculation.distance_between_matches(
                center_x + u, center_y + v / pixel_aspect, center_x + u2,
                center_y + v2 / pixel_aspect, stop) <= max_error))
        return false;
    }
    return visible && !stop;
  };

  result.rings.resize(num_rings);
  std::atomic<int> next = 0;
  auto test_rings = [&] {
    for (int i; (i = next++) < num_rings;) {
      auto outer = radius(i + 1);
      result.rings[i] = {outer * outer, 1};
      if (test(i, 2))
        result.rings[i].order = quarter_turns && test(i, 4) ? 4 : 2;
    }
  };
  std::vector<std::future<void>> workers;
  for (int i = 1; i < std::min(threads, num_rings); ++i)
    workers.push_back(std::async(std::launch::async, test_rings));
  test_rings();
  for (auto &w : workers)
    w.get();

  if (stop || std::ranges::all_of(result.rings,
                                  [](auto &r) { return r.order == 1; }))
    return std::nullopt;
  return result;
}
