// Tests views that are rotated

#include "displayed_orbit.hpp"
#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "plane.hpp"
#include "view.hpp"
#include "view_listener.hpp"
#include "view_parameters.hpp"

#undef NDEBUG
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <numbers>
#include <sstream>
#include <thread>

using namespace std::literals::chrono_literals;

namespace {
using fractals::view_coords;
constexpr double right_angle = std::numbers::pi / 2;

bool near(double a, double b, double e = 1e-9) { return std::abs(a - b) < e; }

view_coords deep_view() {
  fractals::view_parameters params;
  params.x =
      "-1.7685349126552966812766707704232787739755234828804185844454478507";
  params.y =
      "0.0032386122989633924064054922316886604894171641045772280014581968";
  params.r = "3.02e-61";
  params.max_iterations = 4038;
  return params;
}

void test_coords() {
  constexpr int w = 80, h = 50;
  for (double aspect : {1.0, 2.0})
    for (double rotation : {0.0, 0.3, right_angle, 2.5, -1.0}) {
      view_coords c{-0.5, 0.25, 1.5, 500};
      c.pixel_aspect = aspect;
      c.rotation = rotation;
      fractals::plane<double, double> p(c, w, h);

      for (int x : {0, 7, w - 1})
        for (int y : {0, 5, h - 1}) {
          // Everything agrees about the position of a pixel
          auto [cx, cy] = c.map_point(w, h, x, y);
          auto q = p(x, y);
          assert(near(cx.to_double(), q.x) && near(cy.to_double(), q.y));
          auto m = c.map_point(w, h, view_coords{cx, cy, 0.1, 500});
          assert(near(m.x, x) && near(m.y, y));

          auto middle = p.get_delta(0.5, 0.5);
          auto pixel = p.to_pixel(q.x + middle.x, q.y + middle.y);
          assert(pixel && pixel->x == x && pixel->y == y);

          auto b = p.bounds();
          assert(std::abs(q.x + 0.5) <= b.x / 2 + 1e-9);
          assert(std::abs(q.y - 0.25) <= b.y / 2 + 1e-9);

          // The point under the cursor doesn't move when zooming
          auto zoomed = c.zoom(0.5, w, h, x, y);
          assert(zoomed.rotation == rotation);
          auto after = zoomed.map_point(w, h, x, y);
          assert(near((after.first - cx).to_double(), 0));
          assert(near((after.second - cy).to_double(), 0));

          // Nor when rotating
          auto turned = c.zoom_and_rotate(0.8, 0.4, w, h, x, y);
          assert(near(std::remainder(turned.rotation - rotation - 0.4,
                                     2 * std::numbers::pi), 0));
          after = turned.map_point(w, h, x, y);
          assert(near((after.first - cx).to_double(), 0));
          assert(near((after.second - cy).to_double(), 0));

          // Pixels are mapped in the same way as coordinates
          auto t = fractals::pixel_transform::zoom_and_rotate(0.8, 0.4, x, y,
                                                              aspect);
          auto n = turned.map_point(w, h, 11, 23);
          auto o = c.map_point(w, h, t.a * 11 + t.b * 23 + t.dx,
                               t.c * 11 + t.d * 23 + t.dy);
          assert(near((n.first - o.first).to_double(), 0));
          assert(near((n.second - o.second).to_double(), 0));

          // Scrolling moves the image by a number of pixels
          auto scrolled = c.scroll(w, h, 3, -2);
          assert(scrolled.rotation == rotation);
          auto moved = scrolled.map_point(w, h, x - 3, y + 2);
          assert(near((moved.first - cx).to_double(), 0));
          assert(near((moved.second - cy).to_double(), 0));
        }
      auto outside = p(-3, 5);
      assert(!p.to_pixel(outside.x, outside.y));
    }

  // The direction: moving right in the display moves up in the fractal
  view_coords c{0, 0, 1, 500};
  c.rotation = right_angle;
  auto [x, y] = c.map_point(100, 100, 100, 50);
  assert(near(x.to_double(), 0) && near(y.to_double(), 1));
}

// A quarter turn maps pixels onto pixels
void test_quarter_turn(const char *name, const fractals::fractal &fractal,
                       view_coords coords) {
  constexpr int size = 80;
  std::atomic<bool> stop = false;
  auto original = fractal.create()->create(coords, size, size, stop);
  coords.rotation = right_angle;
  auto rotated = fractal.create()->create(coords, size, size, stop);

  int different = 0, total = 0;
  for (int y = 1; y < size; ++y)
    for (int x = 1; x < size; ++x) {
      // (u,v) -> (-v,u), with the imaginary axis pointing up
      double a = original->calculate(y, size - x);
      double b = rotated->calculate(x, y);
      ++total;
      if (std::abs(a - b) > 0.01)
        ++different;
    }
  std::cout << name << ": " << different << "/" << total << " different\n";
  assert(different < 0.01 * total);
}

void test_transform_values() {
  constexpr int size = 101;
  using fractals::pixel_transform;
  fractals::view_pixmap ramp(size, size, {}), dest(size, size, {});
  auto depth = [](double x, double y) { return 100 + 2 * x + 3 * y; };
  for (int y = 0; y < size; ++y)
    for (int x = 0; x < size; ++x)
      ramp(x, y) = {depth(x, y), 0};
  auto map = [&](const pixel_transform &t, bool keep = true) {
    return fractals::transform_values({ramp, t}, {ramp, t}, dest, keep, 3);
  };

  // Pixels that are in the same place are still accurate
  int kept = map(pixel_transform::zoom_and_rotate(1, right_angle, 50, 50, 1));
  assert(kept == size * size);
  assert(near(dest(60, 50).value, depth(50, 40)));

  // Otherwise the pixels are between the old ones. Interpolating a ramp is
  // exact, but in general it isn't.
  auto t = pixel_transform::zoom_and_rotate(1, 0.3, 50, 50, 1);
  kept = map(t);
  assert(kept == 1); // The center
  int missing = 0;
  for (int y = 0; y < size; ++y)
    for (int x = 0; x < size; ++x) {
      auto p = dest(x, y);
      if (p.error == 127) {
        ++missing;
        assert(std::isnan(p.value));
      } else if (x != 50 || y != 50) {
        double u = t.a * x + t.b * y + t.dx, v = t.c * x + t.d * y + t.dy;
        assert(p.error == 1);
        if (u < size - 1 && v < size - 1)
          assert(near(p.value, depth(u, v), 1e-2));
      }
    }
  assert(missing > 100 && missing < size * size / 4); // The corners

  // Errors are distances, so depend on the zoom
  for (auto &p : ramp)
    p.error = 4;
  map(pixel_transform::zoom_and_rotate(0.5, 0.1, 50, 50, 1));
  assert(dest(40, 40).error == 9);
  map(pixel_transform::zoom_and_rotate(2, 0.1, 50, 50, 1));
  assert(dest(40, 40).error == 3);

  // The inside of the set is accurate, but not its edge
  for (int y = 0; y < size; ++y)
    for (int x = 0; x < size; ++x)
      ramp(x, y) = {x < 50 ? 0.0 : 500.0, 0};
  map(pixel_transform::zoom_and_rotate(1, 0.01, 50, 50, 1));
  for (int x = 0; x < size; ++x) {
    auto p = dest(x, 40);
    assert(p.error == 127 || p.value == 0 || p.value == 500); // Not mixed
    if (p.error != 127)
      assert(p.error == (x < 50 ? 0 : 1)); // Moved by -0.1 pixels
  }
  map(pixel_transform::zoom_and_rotate(1, 0.01, 50, 50, 1), false);
  assert(dest(10, 40).error == 1);

  // Uses the most accurate source
  fractals::view_pixmap bad(size, size, {7, 3});
  fractals::transform_values({bad, {}}, {ramp, {}}, dest, true, 1);
  assert(dest(10, 10).value == 0 && dest(10, 10).error == 0);
}

class test_listener : public fractals::view_listener {
public:
  std::atomic<int> finished = 0;
  std::atomic<std::uint64_t> points = 0;
  void calculation_started(numbers::radius, int) override {}
  void values_changed() override {}
  void
  calculation_finished(const fractals::calculation_metrics &m) override {
    points = m.points_calculated;
    ++finished;
  }
  void animation_finished(const fractals::calculation_metrics &) override {}
};

// Navigating a rotated view reuses pixels, which must be in the right place
void test_view() {
  constexpr int w = 120, h = 80;
  test_listener listener;
  fractals::view view;
  view.set_listener(&listener);
  view.set_fractal(mandelbrot_fractal, true, false);
  view.set_size(w, h);

  int expected = 0;
  double rotation = 0.7;
  auto check = [&](const char *name) {
    ++expected;
    auto deadline = std::chrono::steady_clock::now() + 20s;
    while (listener.finished < expected) {
      assert(std::chrono::steady_clock::now() < deadline);
      std::this_thread::sleep_for(2ms);
    }
    std::atomic<bool> stop = false;
    auto c = mandelbrot_fractal.create()->create(view.get_coords(), w, h, stop);
    auto shift = view.get_grid_shift();
    c->set_grid_shift(shift.x, shift.y);
    int different = 0;
    for (int y = 0; y < h; ++y)
      for (int x = 0; x < w; ++x)
        // Symmetrical pixels are only approximately the same
        if (!(std::abs(c->calculate(x, y) - view.values(x, y).value) < 2))
          ++different;
    std::cout << name << ": " << different << " different\n";
    assert(different < 0.01 * w * h);
    assert(near(view.get_coords().rotation, rotation));
  };

  auto coords = deep_view();
  coords.rotation = 0.7;
  view.set_coords(coords, true);
  check("Rotated");
  view.scroll(7, -5);
  check("Scrolled");
  view.zoom(20, 30, 0.5);
  check("Zoomed in");
  view.zoom(90, 10, 2);
  check("Zoomed out");
  view.zoom_and_rotate(0.9, 0.4, 30, 20);
  rotation = 1.1;
  check("Rotated again");

  // A gesture, where most of the calculations are interrupted
  for (int i = 0; i < 60; ++i) {
    view.zoom_and_rotate(i % 2 ? 0.98 : 1.01, -0.02, 50 + i % 7, 40);
    view.scroll(i % 3 - 1, 1);
    std::this_thread::sleep_for(1ms);
  }
  rotation -= 60 * 0.02;
  expected += 119;
  check("Gesture");

  // The inside of the set is slow, so must not be calculated again. Many of
  // these points are always filled in, so the difference isn't that large.
  view.set_coords({-0.2, 0.0, 0.9, 5000}, true);
  rotation = 0;
  check("Inside");
  auto all = listener.points.load();
  view.zoom_and_rotate(1, 0.5, 60, 40);
  rotation = 0.5;
  check("Inside, rotated");
  std::cout << listener.points << "/" << all << " points calculated\n";
  assert(listener.points < 0.92 * all);
}

// The orbit starts at the cursor, once the first point z=0 is excluded
void test_orbit() {
  std::atomic<bool> stop = false;
  auto coords = deep_view();
  coords.rotation = 2;
  auto orbit = fractals::calculate_orbit(coords, 2, 100, 100, 30, 60, stop);
  assert(!orbit.empty());
  assert(std::abs(orbit[0].x - 30) <= 1 && std::abs(orbit[0].y - 60) <= 1);
}

void test_parameters() {
  auto coords = deep_view();
  coords.rotation = -2;
  coords.depth_offset = 7;
  fractals::view_parameters params;
  coords.write(params);
  assert(near(params.rotation, -360 / std::numbers::pi));
  assert(near(view_coords(params).rotation, -2));

  params.algorithm = "Mandelbrot set";
  std::stringstream ss;
  ss << params;
  fractals::view_parameters copy;
  ss >> copy;
  assert(near(copy.rotation, params.rotation, 1e-2));
  assert(copy.depth_offset == 7 && view_coords(copy).depth_offset == 7);
  assert(coords.zoom(0.5, 10, 10, 1, 1).depth_offset == 7);
  assert(coords.scroll(10, 10, 1, 1).depth_offset == 7);

  auto rotated = coords;
  assert(rotated.same_view(coords));
  rotated.rotation = 1;
  assert(!rotated.same_view(coords));
}
} // namespace

int main() {
  test_coords();
  test_transform_values();
  test_parameters();
  test_orbit();
  view_coords seahorse{-0.75, 0.1, 0.05, 1000};
  test_quarter_turn("Mandelbrot", mandelbrot_fractal, seahorse);
  test_quarter_turn("Deep", mandelbrot_fractal, deep_view());
  test_quarter_turn("Cubic", mandelbrot3_fractal, {0.4, 0.6, 0.3, 500});
  test_quarter_turn("Mandeldrop", mandeldrop_fractal, {0, 1, 1, 500});
  test_quarter_turn("Experimental", experimental_fractal, seahorse);
  test_view();
  return 0;
}
