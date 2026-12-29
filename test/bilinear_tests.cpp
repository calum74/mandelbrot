// Tests skipping iterations using bilinear approximation.

#include "bilinear_table.hpp"
#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "orbit_manager.hpp"
#include "view_parameters.hpp"

#undef NDEBUG
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <thread>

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

fractals::view_coords get_coords(const char *x, const char *y, const char *r,
                                 int max_iterations) {
  fractals::view_parameters params;
  params.x = x;
  params.y = y;
  params.r = r;
  params.max_iterations = max_iterations;
  return params;
}

constexpr int size = 40;

// Compares a calculation with and without bilinear approximation. Chaotic points
// can differ because of rounding, whichever way they are calculated.
void compare(const char *name, const fractals::fractal_calculation &expected,
             const fractals::fractal_calculation &actual,
             double max_different) {
  int different = 0;
  for (int y = 0; y < size; ++y)
    for (int x = 0; x < size; ++x)
      if (!(std::abs(expected.calculate(x, y) - actual.calculate(x, y)) < 0.01))
        ++different;
  std::cout << name << ": " << different << " different, skipped "
            << expected.average_skipped() << " -> " << actual.average_skipped()
            << "\n";
  assert(different <= size * size * max_different);
}

void test_view(const char *name, const fractals::fractal &fractal,
               fractals::view_coords coords, double max_different = 0.01) {
  std::atomic<bool> stop = false;
  auto f1 = fractal.create(), f2 = fractal.create();
  f2->enable_bilinear(true);

  auto c1 = f1->create(coords, size, size, stop);
  auto c2 = f2->create(coords, size, size, stop);
  compare(name, *c1, *c2, max_different);

  // Recycle the orbits for a different view, whose deltas are larger
  auto r = coords.r;
  coords.x += r;
  coords.r = r + r;
  c1 = f1->create(coords, size, size, stop);
  c2 = f2->create(coords, size, size, stop);
  compare(name, *c1, *c2, max_different);

  // Turn it on and off for existing orbits
  std::this_thread::sleep_for(50ms);
  f1->enable_bilinear(true);
  f2->enable_bilinear(false);
  c1 = f1->create(coords, size, size, stop);
  c2 = f2->create(coords, size, size, stop);
  compare(name, *c1, *c2, max_different);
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
} // namespace

// The Taylor series must also skip iterations, without using a table
void test_series() {
  std::atomic<bool> stop = false;
  auto test = [&](const fractals::fractal &fractal, const char *x,
                  const char *y, const char *r, int iterations, int expected) {
    auto c = fractal.create()->create(get_coords(x, y, r, iterations), size,
                                      size, stop);
    for (int i = 0; i < size * size; ++i)
      c->calculate(i % size, i / size);
    std::cout << "Series skipped " << c->average_skipped() << "\n";
    assert(c->average_skipped() > expected);
  };
  test(mandelbrot_fractal, "-1.40116060900525796", "-0.00000000000113124",
       "0.00000000000000897", 1062122, 100000);
  test(mandelbrot3_fractal, "0.5", "0.6", "1e-10", 1000, 5);
}

int main() {
  test_series();
  test_steps<2>({-1.7548776662466927, 1e-6}, 3000);
  test_steps<2>({-0.7499, 0.05}, 3000);
  test_steps<2>({0.25001, 0}, 3000); // Escapes
  test_steps<3>({0.3, 0.1}, 3000);
  test_steps<7>({0.3, 0.1}, 3000);
  test_small_tables();

  test_interior({0, 0}, true);
  test_interior({-1, 0}, true);
  test_interior({-0.1225611668766536, 0.7448617666197442}, true);
  test_interior({-0.7499, 0.0001}, true);
  test_interior({-1.7548776662466927, 0.001}, true);
  test_interior({-0.75, 0.0001}, false);
  test_interior({0.2500001, 0}, false);

  test_view("Home", mandelbrot_fractal, mandelbrot_fractal.create()->initial_coords());
  test_view("Power 7", mandelbrot7_fractal, get_coords("0.5", "0.6", "0.1", 2000));
  test_view("Hairball", mandelbrot_fractal,
            get_coords("-1.40457941630922535178", "-0.00066024881388888169",
                       "7.126e-18", 3259));
  test_view(
      "Myosis 2", mandelbrot_fractal,
      get_coords(
          "-1.7685349126552966812766707704232787739755234828804185844454478507",
          "0.0032386122989633924064054922316886604894171641045772280014581968",
          "3.02e-61", 4038));
  // A chaotic view, where 1% of points are wrong even without any approximation
  test_view("Cubic", mandelbrot3_fractal,
            get_coords("-0.635435620529585421380123572598578",
                       "0.499997157502203682410015621720078",
                       "9.517e-31", 50767), 0.05);
  // Deltas are too small for a double
  test_view("Cornflowers", mandelbrot_fractal,
            get_coords("0.45673187448567613891432046589465520151655394728033857"
                       "5609414872166360455712465791072201454440345834395169255"
                       "9259518684261845605341686305122392485886031790031036130"
                       "7524287445115216465561672154799572646890076550704818783"
                       "1082622121782902520810836998121656199320484252981692029"
                       "0637271710655011605559329483226625056904828713772573362"
                       "2889549243660119073953558201644053668078454789663665697"
                       "8086570941777385280864607573840606698806268245948785073"
                       "1221109708044088228700353618622055512371155909364275794"
                       "4512335936290637113395015260118017584375193003991888753"
                       "5102426118655463741898843292253086686996083986595974104"
                       "6770126140134153566051601681812171342736790120962607567"
                       "3370345302116249290650186521007896819142522064976594093"
                       "7809635452101860778667",
                       "0.38563148034992374030176039759251026797613927920595510"
                       "2505310982920108748047877914417458522417989622320687705"
                       "9474098761345091092440053603018808012390193791314888565"
                       "4666779141923276206878198753581679436026999895708218242"
                       "5260154219053652659224207963404769065810406015174846827"
                       "5535396819209316397655966307100352262991081696836815796"
                       "3218588118091288079095962945365842890049152065751629169"
                       "8589443583344841430898482642152675975607983426715279930"
                       "5725199090684533176582676542263987511748252100809858006"
                       "0283151562191910245893229863895667856858904402773732117"
                       "6306302831441421728605210086659252262175740193722923451"
                       "2811801610739737273590148521728757303598837067258263272"
                       "8433267022820306024884302892751303482850885286140249153"
                       "3430966997523346726205",
                       "1.277e-732", 21464));
}
