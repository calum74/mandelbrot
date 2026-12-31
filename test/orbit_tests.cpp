// Tests calculating the orbits that are displayed.

#include "displayed_orbit.hpp"
#include "orbit.hpp"
#include "view_parameters.hpp"

#undef NDEBUG
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <thread>

using namespace std::literals::chrono_literals;

namespace {
constexpr int width = 300, height = 200;

fractals::displayed_orbit orbit(const fractals::view_coords &c, int power,
                                int x, int y) {
  std::atomic<bool> stop = false;
  return fractals::calculate_orbit(c, power, width, height, x, y, stop);
}

fractals::view_coords get_coords(const char *x, const char *y, const char *r,
                                 int max_iterations) {
  fractals::view_parameters params;
  params.x = x;
  params.y = y;
  params.r = r;
  params.max_iterations = max_iterations;
  return params;
}

const auto hairball = get_coords("-1.40457941630922535178",
                                 "-0.00066024881388888169", "7.126e-18", 3259);
const auto myosis = get_coords(
    "-1.7685349126552966812766707704232787739755234828804185844454478507",
    "0.0032386122989633924064054922316886604894171641045772280014581968",
    "3.02e-61", 4038);

// Compares an orbit to a simple calculation at the full precision
void compare(const char *name, const fractals::view_coords &coords, int power,
             int x, int y, int min_points) {
  auto actual = orbit(coords, power, x, y);
  auto next = actual.begin();

  auto [cx, cy] = coords.map_point(width, height, x, y);
  auto zx = cx, zy = cy;
  int max_iterations = coords.max_iterations;
  for (int i = 0; i < max_iterations; ++i) {
    if (i > 0) {
      auto px = zx, py = zy;
      for (int n = 1; n < power; ++n) {
        auto t = px * zx - py * zy;
        py = px * zy + py * zx;
        px = t;
      }
      zx = px + cx;
      zy = py + cy;
    }
    if (std::hypot(zx.to_double(), zy.to_double()) > 1000)
      break;

    auto p = coords.map_point(width, height, {zx, zy, coords.r, 0});
    bool found = next != actual.end() && next->iteration == i;
    if (found) {
      assert(std::abs(next->x - p.x) <= 1.01);
      assert(std::abs(next->y - p.y) <= 1.01);
      ++next;
    } else {
      // Can only be missing if it's outside, up to rounding. Distant points are
      // also skipped when they are more than sqrt(width*height) from the start.
      bool inside = p.x > 1 && p.x < width - 1 && p.y > 1 && p.y < height - 1;
      bool distant = std::hypot(p.x - x, p.y - y) >=
                     std::sqrt(double(width) * height) - 1;
      assert(!inside || distant);
    }
  }
  assert(next == actual.end());
  std::cout << name << ": " << actual.size() << " points\n";
  assert(actual.size() >= min_points);
}

// Checks that iterate_until_escaped() gives the same result as iterating
// entirely using a high exponent.
void test_iterate(double c, int epsilon_exponent, int delta_exponent,
                  bool expect_escape) {
  using C = std::complex<double>;
  using Real = numbers::high_exponent_double;
  using Delta = std::complex<Real>;
  constexpr int max_iterations = 20000;
  constexpr double max_norm = 1 << 16;

  std::atomic<bool> stop = false;
  auto reference = mandelbrot::make_stored_orbit<C>(
      mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(C{c}),
      2 * max_iterations, stop);
  mandelbrot::perturbation_orbit<C, Delta, decltype(reference)> expected{
      reference, Delta{Real{0.7, delta_exponent}, Real{0.6, delta_exponent}}, 0,
      0, Delta{Real{0.7, epsilon_exponent}, Real{0.6, epsilon_exponent}}};
  auto actual = expected;

  while (expected.iteration() < max_iterations &&
         numbers::norm(*expected) <= max_norm)
    ++expected;

  bool escaped =
      mandelbrot::iterate_until_escaped(actual, max_iterations, max_norm);
  assert(escaped == expect_escape);
  assert(escaped == (numbers::norm(*expected) > max_norm));
  if (escaped) {
    assert(actual.iteration() == expected.iteration());
    assert(std::abs(*actual - *expected) <= 1e-6 * std::abs(*expected));
  } else {
    // Epsilon is still tiny, and must not have lost any precision
    assert(actual.iteration() == expected.iteration());
    auto difference = numbers::norm(actual.epsilon - expected.epsilon);
    assert(difference <= Real(1e-20) * numbers::norm(expected.epsilon));
  }
}

// Checks that a point inside the set is detected long before max_iterations
template <int Power>
void test_interior(std::complex<double> c, bool expect_interior) {
  using C = std::complex<double>;
  constexpr int max_iterations = 2000000000;
  std::atomic<bool> stop = false;
  // A reference orbit for a nearby point
  const C delta{1e-5, 2e-5};
  auto reference = mandelbrot::make_stored_orbit<C>(
      mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<Power>>(
          c - delta),
      1000, stop);
  auto z = mandelbrot::make_perturbation_orbit<C>(reference, delta);

  auto start = std::chrono::steady_clock::now();
  bool escaped = mandelbrot::iterate_until_escaped(z, max_iterations, 65536.0);
  assert(escaped != expect_interior);
  // Iterating all the way would take several seconds
  assert(std::chrono::steady_clock::now() - start < 1s);
}

// Counts how often the search for cycles interrupts the calculation of a point
// that lingers near a repelling cycle before it escapes
void test_lingering(std::complex<double> c) {
  using C = std::complex<double>;
  auto z = mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(c);
  constexpr int max_iterations = 1000000;
  mandelbrot::interior_detector<2> detector(0, max_iterations);
  std::atomic<bool> stop = false;
  const C delta{};
  auto reference = mandelbrot::make_stored_orbit<C>(z, max_iterations, stop);
  auto orbit = mandelbrot::make_perturbation_orbit<C>(reference, delta);
  int interruptions = 0;
  for (; !mandelbrot::escaped(*orbit); ++orbit) {
    if (orbit.iteration() >= detector.window_end()) {
      ++interruptions;
      assert(detector.next_window(orbit.iteration()));
    }
    const double norm = numbers::norm(*orbit);
    interruptions += detector.is_candidate(norm);
    assert(!detector.is_interior(orbit, norm));
  }
  std::cout << "Interrupted " << interruptions << " times in "
            << orbit.iteration() << " iterations\n";
  assert(orbit.iteration() > 1000);
  assert(interruptions < orbit.iteration() / 20);
}

void test_interiors() {
  test_lingering({-0.75, 0.001});
  test_lingering({0.250001, 0});

  test_interior<2>({0, 0}, true);
  test_interior<2>({-1, 0}, true);
  test_interior<2>({-0.1225611668766536, 0.7448617666197442}, true);
  // The seahorse valley, where orbits converge very slowly
  test_interior<2>({-0.7499, 0.0001}, true);
  test_interior<2>({-0.7501, 0.0001}, true);
  // Inside a minibrot
  test_interior<2>({-1.7548776662466927, 0.001}, true);
  test_interior<3>({0.3, 0.1}, true);
  test_interior<7>({0.3, 0.1}, true);

  // Just outside. These linger near a cycle for about pi/y iterations.
  test_interior<2>({-0.75, 0.0001}, false);
  test_interior<2>({0.25001, 0}, false);
  test_interior<2>({0.2500001, 0}, false);
  test_interior<3>({0.3850, 0}, false);
}

void test_stop() {
  // The center of the main cardioid never escapes
  fractals::view_coords coords{0.0, 0.0, 1e-3, 2000000000};
  std::atomic<bool> stop = true;
  assert(
      fractals::calculate_orbit(coords, 2, width, height, 150, 100, stop).empty());

  stop = false;
  std::thread stopper([&] {
    std::this_thread::sleep_for(20ms);
    stop = true;
  });
  auto start = std::chrono::steady_clock::now();
  fractals::calculate_orbit(coords, 2, width, height, 150, 100, stop);
  stopper.join();
  assert(std::chrono::steady_clock::now() - start < 5s);
}
} // namespace

int main() {
  compare("Escapes", {-0.5, 0.0, 2.0, 500}, 2, 10, 20, 1);
  compare("Fixed point", {-0.5, 0.0, 2.0, 100}, 2, 160, 110, 100);
  compare("Cubic", {0.0, 0.0, 2.0, 100}, 3, 160, 110, 100);
  compare("Power 7", {0.0, 0.0, 2.0, 100}, 7, 160, 110, 100);
  compare("Hairball", hairball, 2, width / 2, height / 2, 2);
  compare("Hairball edge", hairball, 2, 20, 30, 1);
  compare("Myosis 2", myosis, 2, width / 2, height / 2, 1);

  // Unsupported fractals
  assert(orbit(hairball, 0, 150, 100).empty());
  assert(orbit(hairball, 8, 150, 100).empty());

  // Epsilon grows from far below the range of a double
  test_iterate(-1.9, -3000, -3000, true);
  test_iterate(-1.9, -900, -3000, true);
  test_iterate(-1.9, -100, -100, true);
  // Epsilon is squared when the reference orbit returns to 0, so it repeatedly
  // shrinks out of the range of a double
  test_iterate(-1, -500, -3000, false);
  test_iterate(-1, -790, -1200, false);

  test_interiors();
  test_stop();
  return 0;
}
