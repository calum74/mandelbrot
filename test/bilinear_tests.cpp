// Tests skipping iterations using bilinear approximation.

#include "bilinear_table.hpp"
#include "bookmarks.hpp"
#include "orbit.hpp"

#undef NDEBUG
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>

using namespace std::literals::chrono_literals;

namespace {
using C = std::complex<double>;

template <int N>
std::vector<C> make_reference(C c, int iterations) {
  std::vector<C> values{0};
  while (values.size() <= iterations && !mandelbrot::escaped(values.back()))
    values.push_back(numbers::pow<N>(values.back()) + c);
  return values;
}

// Compares each step to the same number of single iterations, using the largest
// epsilon and delta that are allowed.
template <int N> void test_steps(C c, int iterations) {
  const auto values = make_reference<N>(c, iterations);
  const auto table = mandelbrot::bilinear_table::create<N>(values);
  constexpr double infinity = std::numeric_limits<double>::infinity();
  int steps = 0, longest = 0;

  for (int j = 0; j < values.size(); ++j)
    for (int max_length = 1; max_length <= 2 * iterations; max_length *= 2) {
      int length = 0;
      auto *step = table.lookup(j, 0, 0, max_length, length);
      if (!step)
        continue;
      ++steps;
      longest = std::max(longest, length);
      assert(j > 0);
      assert(length <= max_length);
      assert(j + length < values.size());

      const C e = std::polar(step->max_epsilon * 0.99, 1.0 + j);
      const C d = std::polar(std::min(step->max_delta * 0.99, 1e-10), 2.0 * j);
      C expected = e;
      for (int i = 0; i < length; ++i)
        expected = mandelbrot::mandelbrot_calculation<N>::step_epsilon(
            values[j + i], expected, d);
      const C actual = step->A * e + step->B * d;
      // The sum could cancel out, so compare with its terms
      const double scale = std::abs(step->A * e) + std::abs(step->B * d);
      assert(std::abs(actual - expected) <= 1e-9 * scale);

      // Too far away
      int l2;
      auto *shorter = table.lookup(j, step->max_epsilon * 1.01, 0, max_length, l2);
      assert(shorter != step);
      if (step->max_delta < infinity) {
        shorter = table.lookup(j, 0, step->max_delta * 1.01, max_length, l2);
        assert(shorter != step);
      }
    }
  std::cout << "Power " << N << ": " << steps << " steps, up to " << longest
            << " iterations\n";
  assert(steps > 0);
}

// Steps can start immediately after the reference was close to 0, even though
// this isn't aligned. They can have any length.
void test_long_steps() {
  // The center of a minibrot
  constexpr int period = 103;
  const C c{-0.7193413586020676, 0.22349503385500766};
  test_steps<2>(c, 5 * period);

  const auto values = make_reference<2>(c, 5 * period);
  const auto table = mandelbrot::bilinear_table::create<2>(values);
  for (int start : {1, period + 1}) {
    // Points about as far from 0 as the reference reach the end of the period
    int length = 0;
    auto *step = table.lookup(start, 1e-16, 0, period, length);
    assert(step);
    std::cout << "Step of " << length << " from iteration " << start << "\n";
    assert(length > period / 2);
    // The longest is limited
    assert(!table.lookup(start, 0, 0, 1, length));
  }
}

void test_small_tables() {
  for (int n = 0; n < 12; ++n) {
    std::vector<C> values(n, C{0.5, 0.5});
    if (n > 0)
      values[0] = 0;
    auto table = mandelbrot::bilinear_table::create<2>(values);
    for (int j = 0; j < n; ++j) {
      int length = 0;
      if (table.lookup(j, 0, 0, 1000, length))
        assert(j > 0 && j + length < n);
    }
  }
}

// Points inside the set must still be detected quickly
void test_interior(C c, bool expect_interior) {
  constexpr int max_iterations = 2000000000;
  std::atomic<bool> stop = false;
  const C delta{1e-9, 2e-9};
  auto reference = mandelbrot::make_stored_orbit<C>(
      mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<2>>(
          c - delta),
      100000, stop);
  std::vector<C> values;
  for (int i = 0; i < reference.size(); ++i)
    values.push_back(reference[i]);
  auto table = mandelbrot::bilinear_table::create<2>(values);
  auto z = mandelbrot::make_perturbation_orbit<C>(reference, delta);
  auto start = std::chrono::steady_clock::now();
  bool escaped = mandelbrot::iterate_until_escaped(z, max_iterations, 65536.0,
                                                   &table);
  assert(escaped != expect_interior);
  assert(std::chrono::steady_clock::now() - start < 1s);
}

// The precision of a reference orbit decreases as its derivative increases. Check
// that the errors are equivalent to a tiny change in c.
void test_reduced_precision() {
  using Real = numbers::high_precision_real<1024>;
  using E = numbers::high_exponent_double;
  using D = std::complex<E>;
  using Orbit = mandelbrot::basic_orbit<std::complex<Real>,
                                        mandelbrot::mandelbrot_calculation<2>>;
  // The derivative stays small in the first two, so they need all of the
  // precision. The last is chaotic but never escapes, so it needs hardly any.
  for (auto [c0, chaotic] : {std::pair{C{-1.7548776662466927, 1e-12}, false},
                             std::pair{C{-0.7499, 0.05}, false},
                             std::pair{C{-1.9, 0}, true}}) {
    const std::complex<Real> c{Real{c0.real()}, Real{c0.imag()}};
    Orbit exact{c}, reduced{c};
    constexpr int bits = 900;
    reduced.set_precision(bits);
    D derivative{};
    int smallest = Real::parts;
    for (int i = 0; i < 5000 && !mandelbrot::escaped(
                                    numbers::number_cast<C>(*exact));
         ++i) {
      const auto z = numbers::number_cast<D>(*exact);
      derivative = numbers::normalize(D{E{2}, E{0}} * z * derivative +
                                      D{E{1}, E{0}});
      const auto size = [](const D &d) {
        return std::max({0, int(numbers::normalize(d.real()).exponent()),
                         int(numbers::normalize(d.imag()).exponent())});
      };
      reduced.reduce_precision(size(derivative));
      ++exact;
      ++reduced;
      int used = 0;
      for (int j = 0; j < Real::parts; ++j)
        if ((*reduced).real()[j])
          used = j + 1;
      if (i >= 10) // The first values are exact
        smallest = std::min(smallest, used);
      const auto error = numbers::normalize(
          numbers::number_cast<D>(*reduced - *exact));
      const E limit = E{std::ldexp(1.0, -bits + 30)};
      const D scaled = numbers::normalize(D{limit, E{0}} * derivative);
      assert(numbers::norm(error) <= numbers::norm(scaled));
    }
    std::cout << "Precision reduced to " << smallest << " of "
              << reduced.get_parts() << " parts\n";
    assert(chaotic ? smallest == 3 : smallest == reduced.get_parts());
  }
}

// In deep views, nearly all iterations are skipped, so points inside a minibrot
// need to be detected without calculating all of the iterations in a cycle.
void test_deep_interior() {
  using Real = numbers::high_precision_real<1024>;
  constexpr int max_iterations = 1000000000, width = 80, height = 60;
  constexpr double radius = 5.375e-244, pixel = 2 * radius / height;
  bookmark b = {
      {"Re", "-1.245143131329696599259544624206476577329575419746507238970"
                "591624862959572575650689115248762591762024199270456769960577"
                "697270072013869398316213560319781924817479491530706971756361"
                "760852707285072708416076180250574818690265686419900253961794"
                "5659707437"},
      {"Im", "0.1129464004197518541367550032226550694977975346933988199521"
                "598713058541973777668228286532272837734048322153526980300455"
                "893618060035258134054618777734585815998551253164356648501435"
                "374955980721073644058570062329246582145844800427365081863202"
                "251125455"},
      {"Radius", "5.375e-244"},
      {"Iterations", "1000000000"}};
  const auto coords = get_coords(b);
  std::atomic<bool> stop = false;
  // The period of the minibrot is 2739
  const mandelbrot::stored_bilinear_orbit<
      C, mandelbrot::basic_orbit<std::complex<Real>,
                                 mandelbrot::mandelbrot_calculation<2>>>
      reference{std::complex<Real>{numbers::number_cast<Real>(coords.x),
                                   numbers::number_cast<Real>(coords.y)},
                max_iterations, 2 * radius, stop};
  assert(reference.size() == 2740);
  const auto &table = reference.get_bilinear_table();

  int inside = 0;
  auto time = 0ns;
  for (int y = 0; y < height; ++y)
    for (int x = 0; x < width; ++x) {
      const C delta{(x - width / 2) * pixel, (y - height / 2) * pixel};
      auto z = mandelbrot::make_perturbation_orbit<C>(reference, delta);
      const auto start = std::chrono::steady_clock::now();
      const bool escaped = mandelbrot::iterate_until_escaped(
          z, max_iterations, 65536.0, &table);
      time += std::chrono::steady_clock::now() - start;
      if (escaped)
        continue;
      ++inside;
      // Check that it doesn't escape, without looking for a cycle
      auto w = mandelbrot::make_perturbation_orbit<C>(reference, delta);
      while (w.iteration() < 3000000) {
        assert(!mandelbrot::escaped(*w));
        int length;
        if (auto *step = table.lookup(
                w.reference_iteration(), mandelbrot::magnitude_bound(w.epsilon),
                mandelbrot::magnitude_bound(delta), 3000000, length))
          w.skip(*step, length);
        else
          ++w;
      }
    }
  std::cout << inside << " points are inside, which took "
            << std::chrono::duration<double>(time).count() << "s\n";
  assert(inside > 50);
  // Calculating every iteration, even using the table, would take much longer
  assert(time < 5s);
}

// When the reference orbit is extremely close to 0, it's too small for a double
// but can still be much larger than epsilon.
void test_small_values() {
  using Real = numbers::high_precision_real<8192>;
  using Extended = numbers::high_exponent_double;
  using Delta = std::complex<Extended>;
  auto near = [](const Delta &a, const Delta &b) {
    return numbers::norm(a - b) <= Extended(1e-20) * numbers::norm(b);
  };
  // The period is 2, so z_2 = c^2 + c = -2^-1400 approximately
  const Extended small{1.0, -1400};
  std::atomic<bool> stop = false;
  mandelbrot::stored_bilinear_orbit<
      C, mandelbrot::basic_orbit<std::complex<Real>,
                                 mandelbrot::mandelbrot_calculation<2>>>
      reference{std::complex<Real>{Real{-1.0} + (Real{1.0} >> 1400), Real{}},
                100, stop};
  using Orbit = mandelbrot::perturbation_orbit<C, Delta, decltype(reference)>;
  assert(near(reference.small_value(2), Delta{-small, Extended{}}));

  // e' = 2.z.e + e^2
  const Delta e{Extended{1.0, -1410}, Extended{1.0, -1411}};
  Orbit z{reference, Delta{}, 2, 2, e};
  assert(near(z.small_value(), Delta{-small, Extended{}} + e));
  ++z;
  assert(near(z.epsilon, e * (Delta{small * Extended(-2.0), Extended{}} + e)));

  // e = -2.e is almost the opposite of z_2, so go back to the beginning
  Orbit z2{reference, Delta{}, 1, 1, Delta{small * Extended(-0.45), Extended{}}};
  ++z2;
  assert(z2.reference_iteration() == 0);
  assert(near(z2.epsilon, Delta{small * Extended(-0.1), Extended{}}));

  // Steps that can't be used are not valid, even if epsilon underflows to 0
  for (int j = 0; j < reference.size(); ++j) {
    int length;
    auto *step = reference.get_bilinear_table().lookup(j, 0, 0, 100, length);
    assert(!step || step->usable());
  }
}
} // namespace

int main() {
  test_small_values();
  test_steps<2>({-1.7548776662466927, 1e-6}, 3000);
  test_steps<2>({-0.7499, 0.05}, 3000);
  test_steps<2>({0.25001, 0}, 3000); // Escapes
  test_steps<3>({0.3, 0.1}, 3000);
  test_steps<7>({0.3, 0.1}, 3000);
  test_small_tables();
  test_long_steps();

  test_interior({0, 0}, true);
  test_interior({-1, 0}, true);
  test_interior({-0.1225611668766536, 0.7448617666197442}, true);
  test_interior({-0.7499, 0.0001}, true);
  test_interior({-1.7548776662466927, 0.001}, true);
  test_reduced_precision();
  test_deep_interior();
  test_interior({-0.75, 0.0001}, false);
  test_interior({0.2500001, 0}, false);
}
