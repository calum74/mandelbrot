// Tests that reference orbits are reused correctly between views.

#include "bookmarks.hpp"
#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "orbit_manager.hpp"
#include "rendering_sequence.hpp"

#undef NDEBUG
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <thread>

using namespace std::literals::chrono_literals;

namespace {
using C = std::complex<double>;
using Orbit =
    mandelbrot::basic_orbit<C, mandelbrot::mandelbrot_calculation<2>>;
using Manager = mandelbrot::orbit_manager<C, C, Orbit>;

// Checks orbits throughout a view against a simple calculation
void check(const Manager &manager, C center, double radius,
           int max_iterations) {
  for (double y = -0.9; y < 1; y += 0.3)
    for (double x = -0.9; x < 1; x += 0.3) {
      C delta{x * radius, y * radius};
      Orbit expected{center + delta};
      auto actual = manager.lookup(delta);
      for (int i = 0; i < actual.iteration(); ++i)
        ++expected;
      for (int i = 0; i < 50 && actual.iteration() < max_iterations; ++i) {
        assert(std::abs(*actual - *expected) < 1e-6);
        ++actual;
        ++expected;
        if (mandelbrot::escaped(*expected))
          break;
      }
    }
}

// Changes the view, optionally cancelling it, and optionally waiting for the
// background thread.
void test_views(bool wait) {
  constexpr double radius = 1e-3;
  constexpr int max_iterations = 500;
  Manager manager;
  std::atomic<bool> stop = false;
  C center{};

  auto view = [&](C delta, int iterations) {
    center += delta;
    manager.new_view(delta, {radius, radius}, Orbit{center}, iterations,
                     stop);
    if (stop)
      return;
    check(manager, center, radius, iterations);
    if (wait) {
      std::this_thread::sleep_for(20ms);
      check(manager, center, radius, iterations);
    }
  };

  view({-0.1, 0.1}, max_iterations);
  view({radius / 2, 0}, max_iterations);        // Reuses the orbit
  view({0, radius / 4}, max_iterations * 3 / 2); // Reuses the spare iterations
  view({0, radius / 4}, max_iterations * 10);   // Too long to be reused
  view({radius * 10, 0}, max_iterations * 10);  // Too far to be reused

  // The orbit can't be reused, but we are cancelled before replacing it.
  // Afterwards, it must not be used as if it was still at the center.
  stop = true;
  view({radius * 10, 0}, max_iterations * 10);
  stop = false;
  view({radius / 2, 0}, max_iterations * 10);
}

// The reference orbit stops at its period, which depends on the radius
void test_period() {
  std::atomic<bool> stop = false;
  // Close to the nucleus of the minibrot of period 3
  const Orbit init{C{-1.7548776662466927 + 1e-6, 0}};
  mandelbrot::stored_bilinear_orbit<C, Orbit> orbit(init, 1000, 1e-4, stop);
  assert(orbit.size() == 4);
  assert(orbit.is_period(1e-4));
  assert(orbit.is_period(1e-5));
  assert(!orbit.is_period(1e-8));

  // At this radius, it's inside the minibrot so never comes close enough to 0.
  // The result is the same as calculating it from the beginning.
  orbit.extend(1000, 1e-8, stop);
  mandelbrot::stored_bilinear_orbit<C, Orbit> expected(init, 1000, stop);
  assert(orbit.size() == 1001);
  assert(orbit.size() == expected.size());
  for (int i = 0; i < orbit.size(); ++i)
    assert(orbit[i] == expected[i]);
}

// Zooms in and out, and compares each view with a new calculation. The period
// is different each time, and so is the precision in deep views.
void test_zoom(bool wait, const char *re, const char *im, const char *iterations,
               std::initializer_list<const char *> radii) {
  constexpr int width = 40, height = 30;
  bookmark b = {
      {"Re", re}, {"Im", im}, {"Radius", "1"}, {"Iterations", iterations}};
  std::atomic<bool> stop = false;
  auto factory = mandelbrot_fractal.create();
  int wrong = 0, total = 0;
  for (const char *radius : radii) {
    b["Radius"] = radius;
    const auto coords = get_coords(b);
    auto expected = mandelbrot_fractal.create()->create(coords, width, height,
                                                        stop);
    auto actual = factory->create(coords, width, height, stop);
    if (wait)
      std::this_thread::sleep_for(20ms);
    for (int y = 0; y < height; ++y)
      for (int x = 0; x < width; ++x) {
        const double a = actual->calculate(x, y), e = expected->calculate(x, y);
        wrong += !(std::abs(a - e) < 0.01);
        ++total;
      }
  }
  std::cout << "Zooming: " << wrong << " of " << total << " are different\n";
  // A few points are sensitive to rounding
  assert(wrong < total / 1000);
}

void test_zooms() {
  for (bool wait : {true, false}) {
    test_zoom(wait, "-0.6548304298114485", "-0.4475114080765616", "9904",
              {"1e-2", "5e-3", "2e-3", "1e-4", "3e-5", "2e-5", "1e-8", "5e-9",
               "1e-12", "3e-13", "2e-13", "4e-13", "1e-6", "1e-1", "2e-13"});
    test_zoom(wait,
              "-1.245143131329696599259544624206476577329575419746507238970"
             "591624862959572575650689115248762591762024199270456769960577"
             "697270072013869398316213560319781924817479491530706971756361"
             "760852707285072708416076180250574818690265686419900253961794"
             "5659707437",
              "0.1129464004197518541367550032226550694977975346933988199521"
             "598713058541973777668228286532272837734048322153526980300455"
             "893618060035258134054618777734585815998551253164356648501435"
             "374955980721073644058570062329246582145844800427365081863202"
             "251125455",
              "20000",
              {"1e-60", "3e-61", "1e-62", "1e-70", "2e-75", "1e-79", "9e-80",
               "1e-100", "1e-130", "1e-159", "1e-165", "1e-166", "1e-200",
               "1e-230", "1e-240", "6e-244", "1e-243", "1e-239", "1e-170",
               "1e-90"});
  }
}

// The same, for the entire calculation
void test_cancelled_calculation() {
  constexpr int size = 20, max_iterations = 50000;
  constexpr double r = 1e-5;
  // Points here take a long time to escape, so the background thread won't
  // replace the orbit before we have used it.
  fractals::view_coords a{-0.75, 1e-4, r, max_iterations},
      b{-0.75, 1e-4 + 10 * r, r, max_iterations},
      c{-0.75, 1e-4 + 10.5 * r, r, max_iterations};
  std::atomic<bool> stop = false;

  auto expected = mandelbrot_fractal.create()->create(c, size, size, stop);

  auto factory = mandelbrot_fractal.create();
  factory->create(a, size, size, stop);
  stop = true;
  factory->create(b, size, size, stop);
  stop = false;
  auto actual = factory->create(c, size, size, stop);
  // Different reference orbits can differ by a fraction of an iteration, but
  // using the wrong position gives errors of thousands of iterations.
  for (int y = 0; y < size; ++y)
    for (int x = 0; x < size; ++x)
      assert(std::abs(actual->calculate(x, y) - expected->calculate(x, y)) <
             10);
}

// In this view, the reference orbit never escapes. Points that do escape must
// not skip to the end of it.
void test_converging_orbits() {
  constexpr int width = 240, height = 180, max_iterations = 4893;
  constexpr double x0 = -0.43260, y0 = -0.01727, r = 1.058e-2;
  fractals::view_coords coords{x0, y0, r, max_iterations};
  std::atomic<bool> stop = false;
  auto factory = mandelbrot3_fractal.create();
  auto calculation = factory->create(coords, width, height, stop);
  fractals::rendering_sequence sequence(width, height, 16);
  int x, y, stride;
  bool stride_changed;
  int missing = 0;
  while (sequence.next(x, y, stride, stride_changed)) {
    if (calculation->calculate(x, y) > 0)
      continue;
    auto [cx, cy] = coords.map_point(width, height, x, y);
    mandelbrot::basic_orbit<C, mandelbrot::mandelbrot_calculation<3>> z{
        C{cx.to_double(), cy.to_double()}};
    int i = 0;
    while (i < max_iterations && !mandelbrot::escaped(*z)) {
      ++z;
      ++i;
    }
    if (i < max_iterations)
      ++missing;
  }

  std::cout << missing << " points incorrectly didn't escape\n";
  // A few points are so close to the edge that they are sensitive to rounding
  assert(missing < width * height / 500);
}

// The initial view of each fractal. If the size is even, then the reference
// orbit is exactly 0, so can't be used to skip any iterations.
template <int Power>
void test_initial_view(const fractals::fractal &fractal, int width,
                       int height) {
  std::atomic<bool> stop = false;
  auto factory = fractal.create();
  auto coords = factory->initial_coords();
  auto calculation = factory->create(coords, width, height, stop);

  int wrong = 0;
  for (int y = 0; y < height; ++y)
    for (int x = 0; x < width; ++x) {
      auto [cx, cy] = coords.map_point(width, height, x, y);
      mandelbrot::basic_orbit<C, mandelbrot::mandelbrot_calculation<Power>> z{
          C{cx.to_double(), cy.to_double()}};
      int i = 0;
      while (i < coords.max_iterations && !mandelbrot::escaped(*z)) {
        ++z;
        ++i;
      }
      // Only 0 means inside. Points far from the set can be negative.
      bool escapes = i < coords.max_iterations;
      if (escapes != (calculation->calculate(x, y) != 0))
        ++wrong;
    }

  std::cout << "Power " << Power << ", " << width << "x" << height << ": "
            << wrong << " points are wrong\n";
  // A few points are so close to the edge that they are sensitive to rounding
  assert(wrong <= width * height / 500);
}

void test_initial_views() {
  // Even, odd, and portrait
  for (auto [w, h] : {std::pair{200, 150}, {201, 151}, {150, 300}}) {
    test_initial_view<2>(mandelbrot_fractal, w, h);
    test_initial_view<3>(mandelbrot3_fractal, w, h);
    test_initial_view<4>(mandelbrot4_fractal, w, h);
    test_initial_view<5>(mandelbrot5_fractal, w, h);
    test_initial_view<6>(mandelbrot6_fractal, w, h);
    test_initial_view<7>(mandelbrot7_fractal, w, h);
  }
}
} // namespace

int main() {
  test_views(true);
  test_views(false);
  test_period();
  test_zooms();
  test_cancelled_calculation();
  test_converging_orbits();
  test_initial_views();
  return 0;
}
