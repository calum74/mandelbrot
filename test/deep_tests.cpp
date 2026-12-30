// Tests the deepest view, at view_coords::min_radius().

#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "orbit.hpp"
#include "rotational_center.hpp"
#include "view_parameters.hpp"

#undef NDEBUG
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <future>
#include <iostream>
#include <sstream>
#include <thread>
#include <vector>

namespace {
using fractals::view_coords;
using Real = view_coords::value_type;
using Complex = std::complex<Real>;
using clock_type = std::chrono::steady_clock;

double seconds_since(clock_type::time_point start) {
  return std::chrono::duration<double>(clock_type::now() - start).count();
}

std::complex<double> to_double(const Complex &z) {
  return {z.real().to_double(), z.imag().to_double()};
}

// Finds a point near c where z_5 = z_4, so there is detail at every scale.
// All of the digits of the result are needed to display it.
Complex find_misiurewicz_point(std::complex<double> guess) {
  Complex c{Real{guess.real()}, Real{guess.imag()}};
  // The derivative is only a double, so each step adds about 50 bits
  for (int step = 0; step < 800; ++step) {
    Complex z{}, previous{};
    std::complex<double> dz = 0, previous_dz = 0;
    for (int i = 0; i < 5; ++i) {
      previous = z;
      previous_dz = dz;
      dz = 2.0 * to_double(z) * dz + 1.0;
      z = numbers::square(z) + c;
    }
    const auto f = z - previous;
    if (is_zero(f.real()) && is_zero(f.imag()))
      break;
    const auto inverse = 1.0 / (dz - previous_dz);
    c = c - f * Complex{Real{inverse.real()}, Real{inverse.imag()}};
  }
  return c;
}

// Calculates the depth without any approximations
double exact_depth(const view_coords &coords, int size, int x, int y) {
  auto [cx, cy] = coords.map_point(size, size, x, y);
  auto orbit =
      mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
          Complex{cx, cy});
  for (int i = 0; i < coords.max_iterations; ++i, ++orbit) {
    const double norm = numbers::norm(to_double(*orbit));
    if (norm > 65536)
      return i + 1 - std::log2(std::log2(norm));
  }
  return 0;
}

void test_text(const view_coords &coords) {
  auto start = clock_type::now();
  fractals::view_parameters params;
  coords.write(params);
  assert(params.x.size() > 10000);
  assert(params.r == "1e-10000");
  view_coords copy = params;
  std::cout << "Text: " << seconds_since(start) << " seconds" << std::endl;
  assert(copy.r == coords.r);
  // The text is accurate to better than a pixel
  auto p = coords.map_point(1000, 1000, copy);
  assert(std::abs(p.x - 500) < 1 && std::abs(p.y - 500) < 1);
}

void test_accuracy(const view_coords &coords) {
  constexpr int size = 100;
  std::atomic<bool> stop = false;
  auto factory = mandelbrot_fractal.create();
  assert(factory->valid_for(coords));

  auto start = clock_type::now();
  auto calculation = factory->create(coords, size, size, stop);
  std::cout << "Reference orbit: " << seconds_since(start) << " seconds"
            << std::endl;

  // The exact values are slow, so only use a few points
  constexpr int points = 4;
  std::vector<double> expected(points), actual(points);
  std::vector<std::thread> threads;
  start = clock_type::now();
  for (int i = 0; i < points; ++i)
    threads.emplace_back([&, i] {
      const int x = 7 + 25 * i, y = (13 + 37 * i) % size;
      expected[i] = exact_depth(coords, size, x, y);
      actual[i] = calculation->calculate(x, y);
    });
  for (auto &t : threads)
    t.join();
  std::cout << "Exact points: " << seconds_since(start) << " seconds"
            << std::endl;

  double min = INFINITY, max = 0;
  for (int i = 0; i < points; ++i) {
    std::cout << "  " << expected[i] << " " << actual[i] << std::endl;
    assert(expected[i] > 0);
    assert(std::abs(expected[i] - actual[i]) < 0.01);
    min = std::min(min, expected[i]);
    max = std::max(max, expected[i]);
  }
  assert(max > min + 1); // This isn't a blank image
}

void test_center(const view_coords &coords) {
  std::atomic<bool> stop = false;
  auto start = clock_type::now();
  auto center = fractals::find_rotational_center(coords, 2, stop);
  std::cout << "Center: " << seconds_since(start) << " seconds" << std::endl;
  assert(center);
  auto p = coords.map_point(100, 100, *center);
  std::cout << "  at " << p.x << "," << p.y << std::endl;
  assert(p.x >= 0 && p.x <= 100 && p.y >= 0 && p.y <= 100);
  assert(p.x != 50 || p.y != 50);
}
} // namespace

int main() {
  auto c = find_misiurewicz_point({-0.10109636384562, 0.95628651080914});
  std::cout << "c = " << to_double(c) << std::endl;
  const view_coords coords{c.real(), c.imag(), view_coords::min_radius(),
                           200000};
  test_text(coords);

  // One for each of the largest precisions
  for (const char *r : {"1e-2000", "1e-4000"}) {
    auto shallower = coords;
    std::stringstream(r) >> shallower.r;
    std::cout << r << std::endl;
    test_accuracy(shallower);
  }

  // These are slow, so do them at the same time
  auto center = std::async(std::launch::async, [&] { test_center(coords); });
  test_accuracy(coords);
  center.get();
}
