// Tests the slopes of pixels, which are used to draw shadows.

#include "animated_renderer.hpp"
#include "fractal.hpp"
#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "view_coords.hpp"
#include "view_pixmap.hpp"

#undef NDEBUG
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <sstream>
#include <thread>

using namespace std::literals::chrono_literals;

namespace {
struct location {
  const char *name, *x, *y, *r;
  int max_iterations;
};

fractals::view_coords get_coords(const location &l) {
  fractals::view_coords coords;
  std::stringstream(l.x) >> coords.x;
  std::stringstream(l.y) >> coords.y;
  std::stringstream(l.r) >> coords.r;
  coords.max_iterations = l.max_iterations;
  return coords;
}

// Compares the slopes with the difference between two very close points
void test_calculation(const fractals::fractal &fractal, const location &l,
                      double rotation = 0, double pixel_aspect = 1) {
  auto coords = get_coords(l);
  coords.rotation = rotation;
  coords.pixel_aspect = pixel_aspect;
  constexpr int w = 40, h = 30;
  std::atomic<bool> stop = false;
  auto calculation = fractal.create()->create(coords, w, h, stop);

  int points = 0, chaotic = 0, wrong = 0;
  for (int y = 0; y < h; ++y)
    for (int x = 0; x < w; ++x) {
      calculation->set_grid_shift(0, 0);
      const auto p = calculation->calculate_slope(x, y);
      assert(p.value == calculation->calculate(x, y));
      if (p.value == 0) {
        assert(p.dx == 0 && p.dy == 0);
        continue;
      }
      const double slope = std::hypot(p.dx, p.dy);
      assert(slope > 0);
      // Points that are practically on the boundary of the set are so chaotic
      // that rounding errors are larger than the difference
      if (slope > 1e6) {
        ++chaotic;
        continue;
      }
      // Move much less than the distance to the boundary
      const double distance = 3e-3 * std::min(1.0, 1 / slope);
      auto measure = [&](double dx, double dy) {
        calculation->set_grid_shift(dx, dy);
        const double after = calculation->calculate(x, y);
        calculation->set_grid_shift(-dx, -dy);
        return (after - calculation->calculate(x, y)) / (2 * distance);
      };
      ++points;
      if (!(std::hypot(measure(distance, 0) - p.dx,
                       measure(0, distance) - p.dy) < 0.02 * slope))
        ++wrong;
    }
  std::cout << l.name << ": " << wrong << " wrong slopes of " << points
            << ", and " << chaotic << " chaotic" << std::endl;
  assert(points > 100);
  assert(wrong <= 0.03 * points);
}

void test_calculations() {
  const location seahorse{"Seahorse", "-0.75", "0.1", "0.05", 1000};
  test_calculation(mandelbrot_fractal, seahorse);
  test_calculation(mandelbrot_fractal, seahorse, 0.7);
  test_calculation(mandelbrot_fractal, seahorse, 0, 2);
  test_calculation(mandelbrot_fractal, seahorse, -2, 0.6);
  test_calculation(mandelbrot3_fractal, {"Cubic", "0.4", "0.6", "0.3", 500});
  test_calculation(mandelbrot_fractal,
                   {"Swirls", "-0.46535212402487444298582695279197932396",
                    "-0.55030230775285487965251552923883719052", "5.247e-35",
                    18126},
                   0.4);
  test_calculation(mandelbrot7_fractal,
                   {"Butterfly", "-0.721465074259124706809952",
                    "0.564298230516405103726782", "3.661e-21", 77565});
  // The derivative is too small for a double to begin with
  test_calculation(mandelbrot_fractal,
      {"Cornflowers",
       "0.456731874485676138914320465894655201516553947280338575609414"
       "87216636045571246579107220145444034583439516925592595186842618"
       "45605341686305122392485886031790031036130752428744511521646556"
       "16721547995726468900765507048187831082622121782902520810836998"
       "12165619932048425298169202906372717106550116055593294832266250"
       "56904828713772573362288954924366011907395355820164405366807845"
       "47896636656978086570941777385280864607573840606698806268245948"
       "78507312211097080440882287003536186220555123711559093642757944"
       "51233593629063711339501526011801758437519300399188875351024261"
       "18655463741898843292253086686996083986595974104677012614013415"
       "35660516016818121713427367901209626075673370345302116249290650"
       "1865210078968191425220649765940937809635452101860778667",
       "0.385631480349923740301760397592510267976139279205955102505310"
       "98292010874804787791441745852241798962232068770594740987613450"
       "91092440053603018808012390193791314888565466677914192327620687"
       "81987535816794360269998957082182425260154219053652659224207963"
       "40476906581040601517484682755353968192093163976559663071003522"
       "62991081696836815796321858811809128807909596294536584289004915"
       "20657516291698589443583344841430898482642152675975607983426715"
       "27993057251990906845331765826765422639875117482521008098580060"
       "28315156219191024589322986389566785685890440277373211763063028"
       "31441421728605210086659252262175740193722923451281180161073973"
       "72735901485217287573035988370672582632728433267022820306024884"
       "3028927513034828508852861402491533430966997523346726205",
       
                       "1.277e-732", 21464});
}

void test_transforms() {
  using fractals::pixel_transform;
  constexpr int size = 60;
  fractals::view_pixmap ramp(size, size, {}), dest(size, size, {});
  for (int y = 0; y < size; ++y)
    for (int x = 0; x < size; ++x)
      ramp(x, y) = {100 + 2.0 * x + 3.0 * y, 0, 2, 3};

  // The slope must still match the values after they have moved
  auto check = [&] {
    int checked = 0;
    for (int y = 0; y + 1 < size; ++y)
      for (int x = 0; x + 1 < size; ++x) {
        const auto &p = dest(x, y), &right = dest(x + 1, y),
                   &below = dest(x, y + 1);
        if (p.error == 127 || right.error == 127 || below.error == 127)
          continue;
        // The far edges aren't interpolated
        if (right.value - p.value == 0 || below.value - p.value == 0)
          continue;
        ++checked;
        assert(std::abs(p.dx) + std::abs(p.dy) > 0);
        if (x > 2 && y > 2 && x < size / 2 && y < size / 2) {
          assert(std::abs(right.value - p.value - p.dx) < 1e-4);
          assert(std::abs(below.value - p.value - p.dy) < 1e-4);
        }
      }
    assert(checked > size * size / 4);
  };
  for (double r : {0.5, 0.8, 1.0}) {
    fractals::map_values(ramp, dest, 5.3, 4.1, r);
    check();
  }
  for (double angle : {0.0, 0.3, 1.5707963267948966})
    for (double aspect : {1.0, 2.0}) {
      auto t = pixel_transform::zoom_and_rotate(0.7, angle, 30, 30, aspect);
      fractals::transform_values({ramp, t}, {ramp, t}, dest, true, 2);
      check();
    }
}

class idle_listener : public fractals::view_listener {
public:
  void calculation_started(numbers::radius, int) override {}
  void values_changed() override {}
  void calculation_finished(const fractals::calculation_metrics &) override {}
  void animation_finished(const fractals::calculation_metrics &) override {}
};

// When this gets to 0, wait until the calculation is stopped
std::atomic<int> points_until_blocked = 1000000;

// A ramp that can be interrupted
class ramp_calculation : public fractals::fractal_calculation {
public:
  ramp_calculation(bool has_slopes, std::atomic<bool> &stop)
      : has_slopes(has_slopes), stop(stop) {}

  void initialize(const view_coords &, int, int, std::atomic<bool> &) override {
  }

  double calculate(int x, int y) const override { return 100 + x + 2 * y; }

  fractals::sloping_value calculate_slope(int x, int y) const override {
    if (--points_until_blocked < 0)
      while (!stop)
        std::this_thread::sleep_for(1ms);
    if (has_slopes)
      return {calculate(x, y), 1, 2};
    return fractal_calculation::calculate_slope(x, y);
  }

private:
  const bool has_slopes;
  std::atomic<bool> &stop;
};

class ramp_fractal : public fractals::fractal,
                     public fractals::fractal_calculation_factory {
public:
  explicit ramp_fractal(bool has_slopes) : has_slopes(has_slopes) {}
  std::string name() const override {
    return has_slopes ? "Ramp" : "Ramp without slopes";
  }
  std::string family() const override { return "Ramp"; }
  std::shared_ptr<fractals::fractal_calculation_factory>
  create() const override {
    return std::make_shared<ramp_fractal>(has_slopes);
  }
  std::shared_ptr<fractals::fractal_calculation>
  create(const fractals::view_coords &, int, int,
         std::atomic<bool> &stop) const override {
    return std::make_shared<ramp_calculation>(has_slopes, stop);
  }
  fractals::view_coords initial_coords() const override {
    return {0, 0, 1, 500};
  }
  bool valid_for(const fractals::view_coords &) const override { return true; }

private:
  const bool has_slopes;
};

// Interrupted calculations also have shadows, but only if the fractal calculates
// slopes.
void test_shadows_when_incomplete() {
  constexpr int size = 64;
  for (bool has_slopes : {true, false}) {
    points_until_blocked = 1000000;
    idle_listener listener;
    fractals::AnimatedRenderer renderer(listener);
    auto wait_until = [&](bool finished) {
      auto deadline = std::chrono::steady_clock::now() + 20s;
      while (renderer.fully_calculated() != finished) {
        assert(std::chrono::steady_clock::now() < deadline);
        std::this_thread::sleep_for(1ms);
      }
    };

    // The number of pixels that are changed by shadows
    auto count_shadows = [&] {
      fractals::RGB plain[size], shaded[size];
      int count = 0;
      for (int y = 0; y < size; ++y) {
        renderer.get_colours(y, false, plain);
        renderer.get_colours(y, true, shaded);
        for (int x = 0; x < size; ++x)
          count += plain[x] != shaded[x];
      }
      return count;
    };

    renderer.enable_symmetry(false);
    renderer.set_fractal(ramp_fractal(has_slopes), true);

    // Enough for the first layer
    points_until_blocked = 200;
    renderer.resize(size, size);
    renderer.calculate_async();
    while (points_until_blocked >= 0)
      std::this_thread::sleep_for(1ms);
    assert(!renderer.fully_calculated());
    const int incomplete = count_shadows();

    points_until_blocked = 1000000;
    renderer.calculate_async();
    wait_until(true);
    const int complete = count_shadows();

    std::cout << "Shadows: " << incomplete << " pixels, then " << complete
              << std::endl;
    assert(has_slopes ? incomplete > size * size / 2 : incomplete == 0);
    assert(complete > size * size / 2);
  }
}
} // namespace

int main() {
  test_transforms();
  test_calculations();
  test_shadows_when_incomplete();
}
