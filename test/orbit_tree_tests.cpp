// Tests for the orbit tree. The accuracy is measured by comparing it with the
// usual calculation, which is tested by accuracy_tests.cpp.

#include "bookmarks.hpp"
#include "mandelbrot.hpp"
#include "orbit_tree_fractal.hpp"

#undef NDEBUG
#include <cassert>

using C = std::complex<double>;
using series = mandelbrot::tile_series<double, 8>;

namespace {
bool close(const C &a, const C &b, double error = 1e-13) {
  return std::abs(a - b) <= error;
}

series make_series() {
  series s;
  for (int i = 0; i < 8; ++i)
    s.set(i, {0.3 / (i + 1), 0.1 * i - 0.2});
  return s;
}

void test_series() {
  const auto s = make_series();
  const C u{0.3, -0.4}, shift{-0.2, 0.5};

  // The value and derivative
  C p = 0, d = 0;
  for (int i = 0; i < 8; ++i) {
    p += s[i] * std::pow(u, i + 1);
    d += double(i + 1) * s[i] * std::pow(u, i);
  }
  assert(close(s.evaluate(u).first, p));
  assert(close(s.evaluate(u).second, d));
  assert(std::abs(p) <= s.bound());

  // Theorem 1
  assert(close(s.translate(shift, 0.5).evaluate(u).first,
               s.evaluate(shift + 0.5 * u).first - s.evaluate(shift).first));
}

// Low terms, so that no terms are lost
template <int N> void test_step() {
  series s;
  s.set(0, {0.3, 0.1});
  const C z{0.4, -0.7}, u{0.6, 0.2};
  const C expected = std::pow(z + s.evaluate(u).first, N) - std::pow(z, N);
  assert(close(s.step<N>(z).evaluate(u).first, expected));
}

// Returns the fraction of the points that are different
double compare(int power, const fractals::fractal &expected, bookmark view,
               int width, int height, double rotation = 0) {
  auto coords = get_coords(view);
  coords.rotation = rotation;
  std::atomic<bool> stop = false;
  auto factory1 = expected.create(),
       factory2 = fractals::orbit_tree_fractal(power)->create();
  auto calculation1 = factory1->create(coords, width, height, stop),
       calculation2 = factory2->create(coords, width, height, stop);
  int wrong = 0;
  for (int y = 0; y < height; ++y)
    for (int x = 0; x < width; ++x) {
      auto a = calculation1->calculate_slope(x, y),
           b = calculation2->calculate_slope(x, y);
      if (!(std::abs(a.value - b.value) <= 0.01 &&
            std::hypot(a.dx - b.dx, a.dy - b.dy) <=
                0.01 * (1 + std::hypot(a.dx, a.dy))))
        ++wrong;
    }
  const double result = double(wrong) / (width * height);
  std::cout << view["Name"] << ": " << 100 * result << "% different\n";
  return result;
}

bookmark view(const char *name, const char *re, const char *im,
              const char *radius, const char *iterations) {
  return {{"Name", name}, {"Re", re}, {"Im", im},
          {"Radius", radius}, {"Iterations", iterations}};
}
} // namespace

int main() {
  test_series();
  test_step<2>();
  test_step<3>();
  test_step<6>();
  test_step<7>();

  const auto whole = view("Whole set", "-0.5", "0", "2", "5000");
  const auto mech =
      view("Mech", "-0.56973917805030907432381", "0.63573327481760540268984",
           "3.426e-20", "12292");
  assert(compare(2, mandelbrot_fractal, whole, 150, 100) < 0.01);
  assert(compare(2, mandelbrot_fractal, mech, 150, 100) < 0.02);
  assert(compare(2, mandelbrot_fractal, mech, 70, 100, 0.5) < 0.02);
  // Tiny and thin images
  assert(compare(2, mandelbrot_fractal, whole, 1, 1) == 0);
  assert(compare(2, mandelbrot_fractal, whole, 100, 1) < 0.05);
  assert(compare(3, mandelbrot3_fractal,
                 view("Cubic", "0", "0", "1.5", "2000"), 100, 100) < 0.01);
  assert(compare(7, mandelbrot7_fractal,
                 view("Power 7", "0", "0", "1.5", "2000"), 100, 100) < 0.01);

  // Stopping doesn't hang
  std::atomic<bool> stop = true;
  auto factory = fractals::orbit_tree_fractal(2)->create();
  factory->create(get_coords(const_cast<bookmark &>(mech)), 100, 100, stop);
}
