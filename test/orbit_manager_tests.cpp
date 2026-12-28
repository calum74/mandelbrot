// Tests that reference orbits are reused correctly between views.

#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "orbit_manager.hpp"

#undef NDEBUG
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <thread>

using namespace std::literals::chrono_literals;

namespace {
using C = std::complex<double>;
using Term = std::complex<numbers::high_exponent_double>;
using Orbit =
    mandelbrot::basic_orbit<C, mandelbrot::mandelbrot_calculation<2>>;
using Manager = mandelbrot::orbit_manager<C, C, Term, 4, 25, 100, Orbit>;

// Checks orbits throughout a view against a simple calculation
void check(const Manager &manager, C center, double radius,
           int max_iterations) {
  for (double y = -0.9; y < 1; y += 0.3)
    for (double x = -0.9; x < 1; x += 0.3) {
      C delta{x * radius, y * radius};
      Orbit expected{center + delta};
      auto actual = manager.lookup(delta, max_iterations, true);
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
    manager.new_view(delta, {radius, radius}, 3, Orbit{center}, iterations,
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
// Some of the reference orbits in this view never escape, and their Taylor
// series converge. Points that do escape must not skip to the end of them.
void test_converging_orbits() {
  constexpr int width = 240, height = 180, max_iterations = 4893;
  constexpr double x0 = -0.43260, y0 = -0.01727, r = 1.058e-2;
  fractals::view_coords coords{x0, y0, r, max_iterations};
  std::atomic<bool> stop = false;
  auto factory = mandelbrot3_fractal.create();
  auto calculation = factory->create(coords, width, height, stop);
  std::this_thread::sleep_for(500ms); // Wait for the secondary orbits

  // Use the same order as when rendering, because the search for the number of
  // iterations to skip starts from the result of the previous point.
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
// orbit is exactly 0. For powers above 4, all of the Taylor series terms except
// the first are then 0, which says nothing about how accurate they are.
template <int Power>
void test_initial_view(const fractals::fractal &fractal, int width,
                       int height) {
  std::atomic<bool> stop = false;
  auto factory = fractal.create();
  auto coords = factory->initial_coords();
  auto calculation = factory->create(coords, width, height, stop);
  std::this_thread::sleep_for(100ms); // Wait for the secondary orbits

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
  test_cancelled_calculation();
  test_converging_orbits();
  test_initial_views();
  return 0;
}
