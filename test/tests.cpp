#include "bla.hpp"
#include "calculation_progress.hpp"
#include "numbers/complex_number.hpp"
#include "make_fractal.hpp"
#include "numbers/high_exponent_real.hpp"
#include "numbers/high_precision_real.hpp"
#include "mandelbrot.hpp"
#include "orbit.hpp"
#include "orbit_manager.hpp"
#include "orbit_tree.hpp"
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

template <typename Tree>
void dump_tree(std::shared_ptr<Tree> tree, std::complex<double> radius,
               int depth, int max_depth) {
  // using calculation = typename Tree::calculation;
  // Validate the tree here
  // Validate the orbit & compare it

  // We're testing that the branch is identical to a test orbit
  using orbit =
      mandelbrot::perturbation_orbit<std::complex<double>, std::complex<double>,
                                     typename Tree::reference_orbit_type>;

  orbit o(tree->reference_orbit, tree->delta_from_reference);

  for (int i = 0; i < tree->base_iteration; ++i)
    ++o;

  for (int i = 0; i < tree->size(); ++i) {
    auto &e = tree->entries[i];
    assert_equal(e.epsilon_from_reference, o.epsilon);
    ++o;
  }

  if (depth < max_depth) {
    std::cout << std::string(depth, ' ') << tree->size() << std::endl;
    std::atomic<bool> stop;
    dump_tree(
        std::make_shared<Tree>(tree, mandelbrot::topleft(radius), 500, stop),
        radius * 0.5, depth + 1, max_depth);
    dump_tree(
        std::make_shared<Tree>(tree, mandelbrot::topright(radius), 500, stop),
        radius * 0.5, depth + 1, max_depth);
    dump_tree(
        std::make_shared<Tree>(tree, mandelbrot::bottomleft(radius), 500, stop),
        radius * 0.5, depth + 1, max_depth);
    dump_tree(std::make_shared<Tree>(tree, mandelbrot::bottomright(radius), 500,
                                     stop),
              radius * 0.5, depth + 1, max_depth);
  }
}

void test_sequence(int w, int h) {
  std::vector<bool> visited(w * h);
  for (int i = 0; i < w * h; ++i) {
    multi_resolution_sequence p(w, h, i);
    visited.at(p.x + p.y * w) = true;
  }
  for (bool b : visited) {
    if (!b) {
      for (int i = 0; i < w * h; ++i) {
        multi_resolution_sequence p(w, h, i);
        std::cout << i << " (" << p.x << "," << p.y << ")\n";
      }
    }
    assert(b);
  }
}

// Compares the terms of the Taylor series with the coefficients of
// (z + epsilon)^N - z^N + delta, where epsilon is a polynomial in delta.
template <int N> void test_delta_terms() {
  using C = std::complex<double>;
  constexpr int terms = 4;
  using Terms = std::array<C, terms>;

  const C z{0.3, -0.7};
  const Terms previous{C{1.5, 0.5}, C{-0.75, 2}, C{0.25, -1.25}, C{3, 1}};

  Terms expected{C{1}};
  Terms power = previous; // epsilon^k
  double binomial = 1;    // choose(N,k)
  for (int k = 1; k <= N; ++k) {
    binomial = binomial * (N - k + 1) / k;
    for (int i = 0; i < terms; ++i)
      expected[i] += binomial * std::pow(z, N - k) * power[i];

    // Element i is the coefficient of delta^(i+1)
    Terms next{};
    for (int i = 0; i < terms; ++i)
      for (int j = 0; i + j + 1 < terms; ++j)
        next[i + j + 1] += power[i] * previous[j];
    power = next;
  }

  auto actual = mandelbrot_calculation<N>::delta_terms(z, previous);
  for (int i = 0; i < terms; ++i)
    assert(std::abs(actual[i] - expected[i]) < 1e-9 * std::abs(expected[i]));
}

int main() {
  test_delta_terms<2>();
  test_delta_terms<3>();
  test_delta_terms<4>();
  test_delta_terms<5>();
  test_delta_terms<6>();
  test_delta_terms<7>();

  {
    // Basic rendering sequence
    test_sequence(3, 4);
    test_sequence(4, 4);
    for (int w = 0; w < 9; ++w)
      for (int h = 0; h < 9; ++h)
        test_sequence(w, h);
  }

  using MB2 = mandelbrot_calculation<2>;
  using C = std::complex<double>;

  auto o1 = make_basic_orbit<MB2>(C{0.25, 0.5});
  compare_orbits(o1, o1, 100);

  {
    fractals::rendering_sequence seq1(5, 10, 16);
    int count = 0;
    int x, y, s;
    bool c;
    while (seq1.next(x, y, s, c))
      ++count;
    assert(count == 50);
  }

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
    assert(ss2.str() == "(1.5000,-0.5000,0.2499,500)");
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

  // Test Mandelbrot deltas

  {
    using Calc = mandelbrot::mandelbrot_calculation<2>;
    std::complex<double> c = {-0.53235, -0.60034}, A = 0, B = 0, C = 0, D = 0,
                         z = 0;

    c = {-0.2238286049999855391525793, -1.1167864957492792902234038};
    constexpr int N = 10;
    std::array<std::complex<double>, N> V, V2, zero;

    for (int i = 0; i < 500 && !escaped(z); i++) {
      auto A2 = Calc::A(z, A);
      auto B2 = Calc::B(z, A, B);
      auto C2 = Calc::C(z, A, B, C);
      auto D2 = Calc::D(z, A, B, C, D);
      A = A2;
      B = B2;
      C = C2;
      D = D2;
      V = Calc::delta_terms(z, V);
      z = Calc::step(z, c);

      /*
      std::cout << z << "   " << A << B << C << "   ";
      for (int j = 0; j < N; ++j)
        std::cout << V[j];
      std::cout << std::endl;
      */

      auto approx_eq = [](std::complex<double> a, std::complex<double> b) {
        return norm(a) == 0 && norm(b) == 0 || norm(a / b - 1.0) < 0.0001;
      };
      assert(approx_eq(A, V[0]));
      assert(approx_eq(B, V[1]));
      assert(approx_eq(C, V[2]));
      assert(approx_eq(D, V[3]));
    }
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
    using R3 = numbers::high_precision_real<3>;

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

    mandelbrot::stored_taylor_series_orbit<
        std::complex<R1>, std::complex<R1>, std::complex<R1>,
        mandelbrot::basic_orbit<std::complex<R1>,
                                mandelbrot::mandelbrot_calculation<2>>,
        3, 20, 100>
        taylor_series{reference_orbit, 100, stop};

    auto relative =
        taylor_series.make_relative_orbit({0.01, 0.01}, 100, iterations, true);
    iterations = relative.iteration();

    // Probably this will change
    // assert(iterations == 3);

    // Iterate the relative orbit as before, using perturbation.
    while (!mandelbrot::escaped(*relative) && iterations < 100) {
      ++iterations;
      ++relative;
    }

    assert(iterations == 5);
  }

  {

    mandelbrot::orbit_manager<
        std::complex<double>,
        std::complex<numbers::high_exponent_double>,
        std::complex<numbers::high_exponent_double>, 4, 20, 100,
        mandelbrot::basic_orbit<std::complex<double>,
                                mandelbrot::mandelbrot_calculation<2>>>
        manager;

    std::atomic<bool> stop;
    manager.new_view({0, 0}, {1, 1}, 4, std::complex{0.5, 0.5}, 100, stop);

    auto orbit1 = manager.lookup({0.1, 0.1}, 100, true);

    compare_orbits(
        orbit1,
        mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
            std::complex{0.6, 0.6}),
        100);

    auto orbit2 = manager.lookup({0.1, 0.1}, 100, true);

    compare_orbits(
        orbit2,
        mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
            std::complex{0.6, 0.6}),
        100);

    auto orbit3 = manager.lookup({-1.0, -1.0}, 100, true);

    // Let's move the reference orbit
    manager.new_view({-0.1, -0.2}, {1, 1}, 100, std::complex{0.4, 0.3}, 100,
                     stop);

    auto orbit4 = manager.lookup({0.2, 0.3}, 100, true);
    compare_orbits(
        orbit4,
        mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
            std::complex{0.6, 0.6}),
        100);

    // Compare the new orbits
    auto orbit5 = manager.lookup({0.2, 0.3}, 100, true);
    compare_orbits(
        orbit5,
        mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
            std::complex{0.6, 0.6}),
        100);
  }

  // Orbit-trees
  {
    using ref_type =
        mandelbrot::basic_orbit<std::complex<high_precision_real<10>>,
                                mandelbrot::mandelbrot_calculation<2>>;
    using stored_type = stored_orbit<std::complex<double>, ref_type>;
    using tree_type =
        mandelbrot::orbit_branch<std::complex<double>, std::complex<double>,
                                 std::complex<double>, stored_type>;
    std::stringstream re("-0.7006421481138145");
    std::stringstream im("-0.3604780481609880");
    high_precision_real<10> r, i;
    re >> r;
    im >> i;
    auto ra = 6.42e-13;
    ref_type r0({r, i});
    std::atomic<bool> stop;
    int iterations = 10000;
    stored_type stored(r0, iterations, stop);

    std::cout << stored.size() << " iterations in the reference orbit\n";

    std::complex<double> radius = {ra, ra};
    auto root = std::make_shared<tree_type>(stored, radius, iterations, stop);
    std::cout << root->size() << " iterations in the root branch\n";

    dump_tree(root, radius, 0, 4);
  }

  {
    // BLA
    using O1 = basic_orbit<std::complex<double>, mandelbrot_calculation<2>>;
    using O2 = stored_orbit<std::complex<double>, O1>;
    using O3 = linear_orbit<std::complex<double>, O2>;
    std::atomic<bool> stop;
    O2 o2(std::complex<double>{0.1, 0.1}, 500, stop);
    O3 o3(o2);
    o3.get({0.01, 0.01}, 500);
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
