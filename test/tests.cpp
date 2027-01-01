// Tests the basics: single iterations, orbits, progress and formatting.

#include "calculation_progress.hpp"
#include "numbers/complex_number.hpp"
#include "make_fractal.hpp"
#include "numbers/high_exponent_real.hpp"
#include "numbers/high_precision_real.hpp"
#include "mandelbrot.hpp"
#include "orbit.hpp"
#include "orbit_manager.hpp"
#include "rendering_sequence.hpp"
#include "view_parameters.hpp"

#undef NDEBUG
#include <cassert>
#include <iostream>

using namespace fractals;
using namespace mandelbrot;

template <complex C> void assert_equal(const C &c1, const C &c2) {
  assert(norm(c1 - c2) < 0.0001);
}

template <IteratedOrbit Orbit1, IteratedOrbit Orbit2>
void compare_remaining_orbits(Orbit1 &o1, Orbit2 &o2, int n) {
  for (int i = 0; i < n; ++i) {
    assert_equal(*o1, *o2);
    if (escaped(*o1))
      return;
    ++o1;
    ++o2;
  }
}

template <IteratedOrbit Orbit1, IteratedOrbit Orbit2>
void compare_orbits(Orbit1 o1, Orbit2 o2, int n) {
  compare_remaining_orbits(o1, o2, n);
}

// Checks that every pixel is visited exactly once, and that the stride only ever
// decreases.
void test_sequence(int w, int h, int stride) {
  std::vector<bool> visited(w * h);
  fractals::rendering_sequence sequence(w, h, stride);
  int x, y, s, previous = stride, count = 0;
  for (bool changed; sequence.next(x, y, s, changed); ++count) {
    assert(!visited.at(x + y * w));
    visited[x + y * w] = true;
    assert(changed ? s < previous : s == previous);
    previous = s;
  }
  assert(count == w * h);
  assert(![&] {
    bool changed;
    return sequence.next(x, y, s, changed);
  }());
}

// Compares the derivative of each step with a numerical derivative
template <int N> void test_derivative() {
  using Calc = mandelbrot_calculation<N>;
  using C = std::complex<double>;
  const C z{0.3, -0.7}, c{0.1, 0.2}, dz_dc{1.5, 0.5};
  constexpr double h = 1e-6;
  const C expected =
      (Calc::step(z + h * dz_dc, c + h) - Calc::step(z - h * dz_dc, c - h)) /
      (2 * h);
  assert(std::abs(Calc::derivative(z, dz_dc) - expected) < 1e-8 * std::abs(expected));
}

// Compares a perturbed step with the difference between two steps
template <int N> void test_epsilon() {
  using Calc = mandelbrot_calculation<N>;
  using C = std::complex<double>;
  const C z{0.3, -0.7}, c{0.1, 0.2}, epsilon{0.02, 0.01}, delta{-0.01, 0.03};
  const C expected = Calc::step(z + epsilon, c + delta) - Calc::step(z, c);
  assert(std::abs(Calc::step_epsilon(z, epsilon, delta) - expected) < 1e-15);
}

template <int... N> void test_calculations(std::integer_sequence<int, N...>) {
  (test_derivative<N + 2>(), ...);
  (test_epsilon<N + 2>(), ...);
}

int main() {
  test_calculations(std::make_integer_sequence<int, 6>()); // Powers 2-7

  for (int w = 1; w < 9; ++w)
    for (int h = 1; h < 9; ++h)
      for (int stride : {1, 2, 4, 16})
        test_sequence(w, h, stride);

  using MB2 = mandelbrot_calculation<2>;
  using C = std::complex<double>;

  auto o1 = make_basic_orbit<MB2>(C{0.25, 0.5});
  compare_orbits(o1, o1, 100);

  {
    fractals::view_coords c1, c2;
    c1.x = 1.5;
    c1.y = -0.5;
    c1.r = 0.25;
    c1.max_iterations = 500;
    std::stringstream ss1, ss2;
    ss1 << c1;
    ss1 >> c2;
    ss2 << c2;
    assert(ss2.str() == "(1.5000,-0.5000,0.2500,500)");
  }

  {
    fractals::view_parameters p1{.x = "1.5",
                                 .y = "-0.5",
                                 .r = "0.5",
                                 .max_iterations = 500,
                                 .algorithm = "abc def",
                                 .shader = {.colour_scheme = 99,
                                 .colour_gradient = 0.001}},
        p2;
    std::stringstream ss1, ss2;
    ss1 << p1;
    ss1 >> p2;
    ss2 << p2;
    assert(ss1.str() == ss2.str());
    assert(p1.algorithm == p2.algorithm);
    assert(p1.shader.colour_scheme == p2.shader.colour_scheme);
  }

  {
    mandelbrot::basic_orbit<std::complex<double>,
                            mandelbrot::mandelbrot_calculation<2>>
        orbit1({0.5, 0.5});

    int iterations = 0;
    while (!mandelbrot::escaped(*orbit1)) {
      ++iterations;
      ++orbit1;
    }

    assert(iterations == 5);
  }

  {
    using R1 = numbers::high_exponent_real<double, int>;
    using R2 = double;
    using R3 = numbers::high_precision_real<128>;

    mandelbrot::basic_orbit<std::complex<R1>,
                            mandelbrot::mandelbrot_calculation<2>>
        orbit1({0.5, 0.5});
    mandelbrot::basic_orbit<std::complex<R2>,
                            mandelbrot::mandelbrot_calculation<2>>
        orbit2({0.5, 0.5});
    mandelbrot::basic_orbit<std::complex<R3>,
                            mandelbrot::mandelbrot_calculation<2>>
        orbit3({0.5, 0.5});

    int iterations = 0;
    while (!mandelbrot::escaped(*orbit1)) {
      ++iterations;
      ++orbit1;
      ++orbit2;
      ++orbit3;
    }

    std::cout << *orbit1 << *orbit2 << *orbit3;

    assert(iterations == 5);

    auto reference_orbit =
        mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
            std::complex<R1>{0.49, 0.49});

    std::atomic<bool> stop;
    auto stored_orbit = mandelbrot::make_stored_orbit<std::complex<R1>>(
        reference_orbit, 100, stop);

    // Add a small distance to the reference orbit
    auto relative = mandelbrot::make_perturbation_orbit<std::complex<R1>>(
        stored_orbit, std::complex<R1>{0.01, 0.01});
    for (iterations = 0; !mandelbrot::escaped(*relative) && iterations < 100;
         ++iterations)
      ++relative;

    assert(iterations == 5);
  }

  {

    mandelbrot::orbit_manager<
        std::complex<double>,
        std::complex<numbers::high_exponent_double>,
        mandelbrot::basic_orbit<std::complex<double>,
                                mandelbrot::mandelbrot_calculation<2>>>
        manager;

    std::atomic<bool> stop;
    manager.new_view({0, 0}, {1, 1}, std::complex{0.5, 0.5}, 100, stop);

    auto orbit1 = manager.lookup({0.1, 0.1});

    compare_orbits(
        orbit1,
        mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
            std::complex{0.6, 0.6}),
        100);

    auto orbit2 = manager.lookup({0.1, 0.1});

    compare_orbits(
        orbit2,
        mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
            std::complex{0.6, 0.6}),
        100);

    auto orbit3 = manager.lookup({-1.0, -1.0});

    // Let's move the reference orbit
    manager.new_view({-0.1, -0.2}, {1, 1}, std::complex{0.4, 0.3}, 100,
                     stop);

    auto orbit4 = manager.lookup({0.2, 0.3});
    compare_orbits(
        orbit4,
        mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
            std::complex{0.6, 0.6}),
        100);

    // Compare the new orbits
    auto orbit5 = manager.lookup({0.2, 0.3});
    compare_orbits(
        orbit5,
        mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
            std::complex{0.6, 0.6}),
        100);
  }

  // Progress and ETA
  {
    calculation_progress p;
    assert(!estimated_seconds_remaining(p));
    p.points_total = 1000;
    p.elapsed_seconds = 10;
    assert(!estimated_seconds_remaining(p));
    p.points_completed = 500;
    assert(estimated_seconds_remaining(p) == 10);
    p.elapsed_seconds = 0.1; // Too soon
    assert(!estimated_seconds_remaining(p));
    p.points_completed = 1000;
    assert(estimated_seconds_remaining(p) == 0);
  }

  // Formatting radii
  {
    using numbers::radius;
    assert(to_string(radius{2.0}, 1) == "2.0e0");
    assert(to_string(radius{0.25}, 2) == "2.50e-1");
    assert(to_string(radius{9.96}, 1) == "1.0e1");
    assert(to_string(radius{1000.0}, 1) == "1.0e3");
    assert(to_string(radius{-1000 * std::log(10.0), radius::from_ln{}}, 1) ==
           "1.0e-1000");
  }

  // Short reference orbits
  {
    // Next to the tip at c=-2, reference orbits escape almost immediately, so
    // epsilon is constantly reset to z and must have the precision of z.
    const double cx = -1.99999929, cy = 0.00000033, r = 2.855e-5;
    const int w = 800, h = 600, max_iterations = 589;
    std::atomic<bool> stop = false;
    auto calculation = mandelbrot_fractal.create()->create(
        {cx, cy, r, max_iterations}, w, h, stop);

    double max_error = 0;
    for (int y = 0; y < h; y += 7)
      for (int x = 0; x < w; x += 7) {
        std::complex<double> c{cx + (x - w / 2) * 2 * r / h,
                               cy - (y - h / 2) * 2 * r / h};
        std::complex<double> z = 0;
        int n = 0;
        while (std::norm(z) <= (1 << 16) && n < max_iterations) {
          z = z * z + c;
          ++n;
        }
        double expected = std::norm(z) <= (1 << 16)
                              ? 0
                              : n + 1 - std::log2(std::log2(std::norm(z)));
        max_error = std::max(max_error,
                             std::abs(calculation->calculate(x, y) - expected));
      }
    std::cout << "Maximum error with short reference orbits = " << max_error
              << std::endl;
    assert(max_error < 1e-3);
  }

  return 0;
}
