// Tests for the orbit tree. The accuracy is measured by comparing it with the
// usual calculation, which is tested by accuracy_tests.cpp.

#include "animated_renderer.hpp"
#include "bookmarks.hpp"
#include "mandelbrot.hpp"
#include "orbit_tree_fractal.hpp"
#include "view_listener.hpp"
#include "view_parameters.hpp"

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

// Calculates pixels using SIMD, one at a time, and in small batches
void test_batches() {
  // The orbit of i never escapes, and its neighbours are too close for a double
  const auto deep = view("Deep", "0", "1", "1e-400", "5000");
  const auto whole = view("Whole set", "-0.5", "0", "2", "1000");
  // Not a multiple of the number of lanes
  constexpr int w = 61, h = 47;
  auto &options = fractals::get_orbit_tree_settings().options;
  const auto defaults = options;
  for (int batch_pixels : {0, 1, 512})
    // 0 calculates every pixel from the beginning, without using the series
    for (double tolerance : {0.0, defaults.tolerance}) {
      options.batch_pixels = batch_pixels;
      options.tolerance = tolerance;
      std::cout << "Batches of " << batch_pixels << ", ";
      assert(compare(2, mandelbrot_fractal, deep, w, h) < 0.01);
      assert(compare(2, mandelbrot_fractal, whole, w, h) < 0.01);
      assert(compare(3, mandelbrot3_fractal, whole, w, h) < 0.01);
      assert(compare(6, mandelbrot6_fractal, whole, w, h) < 0.01);
      assert(compare(7, mandelbrot7_fractal, whole, w, h) < 0.01);
    }
  options = defaults;
}

// Calculates pixels with and without perturbation
void test_direct() {
  const auto whole = view("Whole set", "-0.5", "0", "2", "1000");
  // The orbit of the center returns to exactly 0
  const auto center = view("Period 2", "-1", "0", "0.3", "1000");
  // Pixels are close to min_direct_pixel apart
  const auto small =
      view("Small", "-0.749918729", "-0.024258923", "4e-9", "5000");
  constexpr int w = 61, h = 47;
  auto &options = fractals::get_orbit_tree_settings().options;
  const auto defaults = options;
  for (double min_direct_pixel : {0.0, defaults.min_direct_pixel, 1e300})
    for (double tolerance : {0.0, defaults.tolerance}) {
      options.min_direct_pixel = min_direct_pixel;
      options.tolerance = tolerance;
      std::cout << "At least " << min_direct_pixel << ", ";
      assert(compare(2, mandelbrot_fractal, whole, w, h, 0.5) < 0.01);
      assert(compare(2, mandelbrot_fractal, center, w, h) < 0.01);
      assert(compare(2, mandelbrot_fractal, small, w, h) < 0.01);
      assert(compare(3, mandelbrot3_fractal, whole, w, h) < 0.01);
      assert(compare(6, mandelbrot6_fractal, whole, w, h) < 0.01);
      assert(compare(7, mandelbrot7_fractal, whole, w, h) < 0.01);
    }
  options = defaults;
}

// Calculates every pixel separately, by comparing it with one pixel at a time
void test_separate() {
  auto &options = fractals::get_orbit_tree_settings().options;
  const auto defaults = options;
  options.share_iterations = false;
  // Above and below the smallest double, and where epsilon is near the limit of
  // what can be calculated using a double. The orbit of the center is periodic in
  // the last three, so orbits return to being extremely close to 0.
  const auto views = {
      view("Whole set", "-0.5", "0", "2", "1000"),
      view("Small", "-0.749918729", "-0.024258923", "4e-9", "5000"),
      view("Mech", "-0.56973917805030907432381", "0.63573327481760540268984",
           "3.426e-20", "12292"),
      view("Deep e-235", "0", "1", "1e-235", "3000"),
      view("Deep e-244", "0", "1", "1e-244", "3000"),
      view("Deep e-400", "0", "1", "1e-400", "5000"),
      view("Period 1, e-100", "0", "0", "1e-100", "1000"),
      view("Period 2, e-244", "-1", "0", "1e-244", "1000"),
      view("Period 2, e-400", "-1", "0", "1e-400", "1000")};
  for (int batch_pixels : {0, 1, 7, 512})
    for (auto &v : views) {
      options.batch_pixels = batch_pixels;
      std::cout << "Separate, batches of " << batch_pixels << ", ";
      assert(compare(2, mandelbrot_fractal, v, 61, 47) < 0.02);
    }
  options.batch_pixels = defaults.batch_pixels;
  assert(compare(2, mandelbrot_fractal, *(views.begin() + 5), 61, 47, 0.5) <
         0.02);
  for (auto [power, fractal] :
       {std::pair{3, &mandelbrot3_fractal}, {6, &mandelbrot6_fractal},
        {7, &mandelbrot7_fractal}})
    assert(compare(power, *fractal, *views.begin(), 61, 47) < 0.01);
  // Fewer pixels than lanes
  assert(compare(2, mandelbrot_fractal, *views.begin(), 1, 1) == 0);
  assert(compare(2, mandelbrot_fractal, *views.begin(), 3, 1) == 0);
  options = defaults;
}

// calculate_tiles() gives the same image using both methods, and skips pixels
void test_tile_methods() {
  constexpr int w = 90, h = 70;
  auto mech = view("Mech", "-0.56973917805030907432381",
                   "0.63573327481760540268984", "3.426e-20", "12292");
  std::atomic<bool> stop = false;
  auto factory = mandelbrot_fractal.create();
  auto calculation = factory->create(get_coords(mech), w, h, stop);
  std::vector<char> needed(w * h);
  for (int i = 0; i < w * h; ++i)
    needed[i] = i % 3 != 0;
  auto run = [&](fractals::tile_method method) {
    std::vector<double> depths(w * h, -1);
    assert(calculation->calculate_tiles(
        needed, 3, stop,
        [&](auto points) {
          for (auto &p : points) {
            assert(depths[p.y * w + p.x] == -1); // Only calculated once
            depths[p.y * w + p.x] = p.value.value;
          }
        },
        method));
    return depths;
  };
  const auto a = run(fractals::tile_method::shared),
             b = run(fractals::tile_method::separate);
  int different = 0;
  for (int i = 0; i < w * h; ++i) {
    assert((a[i] != -1) == needed[i] && (b[i] != -1) == needed[i]);
    different += !(std::abs(a[i] - b[i]) <= 0.01);
  }
  std::cout << "Tile methods: " << different << " different\n";
  assert(different < 0.02 * w * h);
}

// The caller's treatment of denormal numbers is restored
void test_denormals() {
  volatile double smallest = std::numeric_limits<double>::min();
  assert(smallest / 2 > 0);
  {
    const mandelbrot::flush_denormals flush;
#if defined(__SSE2__) || defined(__aarch64__)
    assert(smallest / 2 == 0);
#endif
  }
  assert(smallest / 2 > 0);
}

// All real numbers in [-2, 0.25] are in the set, although there are points next
// to most of them that aren't.
void test_real_axis() {
  constexpr int w = 320, h = 240;
  constexpr double radius = 1.25;
  std::atomic<bool> stop = false;
  auto factory = fractals::orbit_tree_fractal(2)->create();
  auto axis = view("Real axis", "-0.5", "0", "1.25", "1000");
  auto calculation = factory->create(get_coords(axis), w, h, stop);
  int wrong = 0;
  for (int x = 0; x < w; ++x) {
    const double re = -0.5 + (x - w / 2) * radius / (h / 2);
    if (re > -1.99 && re < 0.24)
      wrong += calculation->calculate_slope(x, h / 2).value != 0;
  }
  std::cout << "Real axis: " << wrong << " wrong\n";
  assert(wrong == 0);
}

class test_listener : public fractals::view_listener {
public:
  std::atomic<int> started = 0, finished = 0;
  void calculation_started(numbers::radius, int) override { ++started; }
  void values_changed() override {}
  void calculation_finished(const fractals::calculation_metrics &m) override {
    if (m.fully_evaluated)
      ++finished;
  }
  void animation_finished(const fractals::calculation_metrics &) override {}
};

// Tests the tree as it's used by the applications. See also symmetry_tests.cpp.
void test_renderer(bookmark b) {
  constexpr int w = 160, h = 120;
  test_listener listener1, listener2;
  fractals::AnimatedRenderer renderer1(listener1), renderer2(listener2);

  // Does the same to both renderers, and compares the images
  auto test = [&](const char *description, auto action) {
    auto run = [&](auto &renderer, auto &listener) {
      const int finished = listener.finished;
      action(renderer);
      auto deadline =
          std::chrono::steady_clock::now() + std::chrono::seconds(30);
      // An earlier calculation could finish while performing the action
      while (renderer.get_progress().calculating ||
             listener.finished == finished) {
        assert(std::chrono::steady_clock::now() < deadline);
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
      }
    };
    run(renderer1, listener1);
    run(renderer2, listener2);

    int different = 0;
    const auto &a = renderer1.view.values(), &b = renderer2.view.values();
    for (int y = 0; y < h; ++y)
      for (int x = 0; x < w; ++x) {
        assert(b(x, y).error == 0);
        different += !(std::abs(a(x, y).value - b(x, y).value) <= 0.01);
        assert(!std::isnan(b(x, y).dx) && !std::isnan(b(x, y).dy));
      }
    std::cout << description << ": " << different << " different\n";
    // The usual calculation guesses some pixels between identical ones
    assert(different < 0.02 * w * h);
    auto progress = renderer2.get_progress();
    assert(progress.points_completed == progress.points_total);
  };

  auto coords = get_coords(b);
  for (auto *renderer : {&renderer1, &renderer2}) {
    renderer->resize(w, h);
    renderer->enable_symmetry(false);
  }
  renderer2.enable_orbit_tree(true);
  // Wait for the calculations started by enable_symmetry() etc to be replaced
  renderer1.view.set_coords(coords, false);
  renderer2.view.set_coords(coords, false);

  test("Initial", [&](auto &r) { r.calculate_async(); });
  test("Scroll", [](auto &r) { r.scroll(13, -7); });
  test("Zoom", [](auto &r) { r.zoom(0.5, 100, 30, false); });
  test("Rotate", [](auto &r) { r.zoom_and_rotate(0.9, 0.3, 50, 50); });
  // Interrupt some calculations
  test("Interrupted", [](auto &r) {
    for (int i = 0; i < 20; ++i) {
      r.scroll(3, 1);
      std::this_thread::sleep_for(std::chrono::microseconds(300 * i));
    }
    r.scroll(1, 1);
    // Make sure that something finishes after this
    r.set_coords(fractals::view_coords{r.view.get_coords()});
  });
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
  test_batches();
  test_direct();
  test_separate();
  test_tile_methods();
  test_denormals();
  test_real_axis();
  assert(compare(2, mandelbrot_fractal, mech, 150, 100) < 0.02);
  assert(compare(2, mandelbrot_fractal, mech, 70, 100, 0.5) < 0.02);
  // Tiny and thin images
  assert(compare(2, mandelbrot_fractal, whole, 1, 1) == 0);
  assert(compare(2, mandelbrot_fractal, whole, 100, 1) < 0.05);
  assert(compare(3, mandelbrot3_fractal,
                 view("Cubic", "0", "0", "1.5", "2000"), 100, 100) < 0.01);
  assert(compare(7, mandelbrot7_fractal,
                 view("Power 7", "0", "0", "1.5", "2000"), 100, 100) < 0.01);

  test_renderer(mech);
  test_renderer(view("Whole set", "-0.5", "0", "1.5", "2000"));

  // Stopping doesn't hang
  std::atomic<bool> stop = true;
  auto factory = fractals::orbit_tree_fractal(2)->create();
  factory->create(get_coords(const_cast<bookmark &>(mech)), 100, 100, stop);
}
