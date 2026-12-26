// Tests calculating the orbits that are displayed.

#include "displayed_orbit.hpp"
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

  test_stop();
  return 0;
}
