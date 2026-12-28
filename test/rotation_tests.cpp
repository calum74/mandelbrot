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

class test_listener : public fractals::view_listener {
public:
  std::atomic<int> finished = 0;
  void calculation_started(numbers::radius, int) override {}
  void values_changed() override {}
  void calculation_finished(const fractals::calculation_metrics &) override {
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
    assert(near(view.get_coords().rotation, 0.7));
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
