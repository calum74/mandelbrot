// Tests that the image is correct after moving the view, and that it doesn't jump or
// drift during animations.

#include "circle.hpp"
#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "view.hpp"
#include "view_listener.hpp"
#include "view_parameters.hpp"

#undef NDEBUG
#include <cassert>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <iostream>
#include <mutex>
#include <thread>

using namespace std::literals::chrono_literals;

namespace {
class test_listener : public fractals::view_listener {
public:
  void calculation_started(numbers::radius, int) override {}
  void values_changed() override {}
  void animation_finished(const fractals::calculation_metrics &) override {}
  void calculation_finished(const fractals::calculation_metrics &m) override {
    std::lock_guard<std::mutex> lock(mutex);
    metrics = m;
    ++finished;
    condition.notify_one();
  }

  // Waits for all of the calculations started since the last call to wait().
  // The number is needed because an interrupted calculation also finishes, and
  // can be complete if it was interrupted too late.
  fractals::calculation_metrics wait(int calculations = 1) {
    std::unique_lock<std::mutex> lock(mutex);
    bool ok = condition.wait_for(lock, 60s,
                                 [&] { return finished >= calculations; });
    assert(ok);
    assert(finished == calculations);
    assert(metrics.fully_evaluated);
    finished = 0;
    return metrics;
  }

private:
  std::mutex mutex;
  std::condition_variable condition;
  fractals::calculation_metrics metrics;
  int finished = 0;
};

fractals::view_coords get_coords(const char *x, const char *y, const char *r,
                                 int max_iterations) {
  fractals::view_parameters params;
  params.x = x;
  params.y = y;
  params.r = r;
  params.max_iterations = max_iterations;
  return params;
}

const auto myosis = get_coords(
    "-1.7685349126552966812766707704232787739755234828804185844454478507",
    "0.0032386122989633924064054922316886604894171641045772280014581968",
    "3.02e-61", 4038);

constexpr int width = 200, height = 140;

// The proportion of pixels that are different to calculating the same points
// individually
double errors(const fractals::view &view, const fractals::fractal &fractal) {
  std::atomic<bool> stop = false;
  auto factory = fractal.create();
  auto calculation =
      factory->create(view.get_coords(), view.width(), view.height(), stop);
  int count = 0, sloping = 0, wrong_slopes = 0;
  for (int y = 0; y < view.height(); ++y)
    for (int x = 0; x < view.width(); ++x) {
      const auto &p = view.values(x, y);
      assert(p.error == 0);
      const auto expected = calculation->calculate_slope(x, y);
      count += std::abs(p.value - expected.value) > 0.5;
      const double slope = std::hypot(expected.dx, expected.dy);
      // Steeper slopes are limited
      if (slope > 0 && slope < 2) {
        ++sloping;
        wrong_slopes +=
            std::hypot(p.dx - expected.dx, p.dy - expected.dy) > 0.5 * slope;
      }
    }
  std::cout << "Wrong slopes: " << wrong_slopes << " of " << sloping
            << std::endl;
  assert(wrong_slopes <= 0.05 * sloping);
  return double(count) / (view.width() * view.height());
}

void test_view(bool orbit_tree) {
  std::cout << (orbit_tree ? "Using" : "Without") << " an orbit tree:\n";
  test_listener listener;
  fractals::view view;
  view.set_listener(&listener);
  view.enable_orbit_tree(orbit_tree);
  view.set_fractal(mandelbrot_fractal, true, false);
  view.set_size(width, height);

  auto check = [&](const char *name, int calculations = 1) {
    auto m = listener.wait(calculations);
    double e = errors(view, mandelbrot_fractal);
    std::cout << name << ": calculated " << m.points_calculated << ", errors "
              << e << std::endl;
    assert(e < 0.002);
    return m;
  };

  view.set_coords(myosis, true);
  auto m = check("Initial");
  assert(m.points_calculated == width * height);
  assert(view.get_coords().x == myosis.x && view.get_coords().y == myosis.y);

  // Keeps the existing pixels
  view.scroll(7, -5);
  m = check("Scrolled");
  assert(m.points_calculated < width * height / 5);
  view.scroll(-20, 11);
  check("Scrolled again");

  view.zoom(width / 2, height / 2, 0.5);
  check("Zoomed in");
  view.zoom(20, 30, 2);
  check("Zoomed out");

  // Interrupted calculations
  constexpr int interruptions = 30;
  for (int i = 0; i < interruptions; ++i) {
    view.scroll(i % 3 - 1, 1);
    std::this_thread::sleep_for(std::chrono::milliseconds(i));
  }
  view.scroll(1, 1);
  check("Interrupted", interruptions + 1);

  view.set_size(height, width);
  view.set_coords(myosis, true);
  check("Resized");
  view.set_size(width, height / 2, 2.0);
  view.set_coords(myosis, true);
  check("Tall pixels");
  view.set_size(width, height);

  // Doesn't support tiles, so always calculates individual points
  view.set_fractal(circle_fractal, true, true);
  listener.wait();
}

// Makes smooth_calculation too slow to finish
std::atomic<bool> slow_calculation = false;

// A smooth pattern around the center of the view `myosis`
class smooth_calculation : public fractals::fractal_calculation {
public:
  double cx, cy, scale;

  smooth_calculation(const view_coords &c, int w, int h) {
    auto p = c.map_point(w, h, myosis);
    cx = p.x;
    cy = p.y;
    scale = (c.radius() / myosis.radius()).to_double();
  }
  double calculate(int x, int y) const override {
    if (slow_calculation)
      std::this_thread::sleep_for(20ms);
    double u = scale * (x - cx), v = scale * (y - cy);
    return 1000 + (u * u + v * v) / 50;
  }
  void initialize(const view_coords &, int, int, std::atomic<bool> &) override {
  }
};

class smooth_factory : public fractals::fractal_calculation_factory {
public:
  std::string name() const override { return "smooth"; }
  std::string family() const override { return "smooth"; }
  std::shared_ptr<fractals::fractal_calculation>
  create(const fractals::view_coords &c, int w, int h,
         std::atomic<bool> &) const override {
    return std::make_shared<smooth_calculation>(c, w, h);
  }
  fractals::view_coords initial_coords() const override { return myosis; }
  bool valid_for(const fractals::view_coords &) const override { return true; }
  int power() const override { return 2; }
};

class smooth_fractal : public fractals::fractal {
public:
  std::shared_ptr<fractals::fractal_calculation_factory>
  create() const override {
    return std::make_shared<smooth_factory>();
  }
  std::string name() const override { return "smooth"; }
  std::string family() const override { return "smooth"; }
};

// Follows a smooth pattern during a zoom, to check that the image doesn't jump
// when the animation is replaced by the calculated image.
class animation_listener : public fractals::view_listener {
public:
  fractals::view *view = nullptr;
  fractals::view_pixmap last_frame, final_frame;
  std::atomic<bool> finished = false, calculated = false;

  void calculation_started(numbers::radius, int) override {}
  void calculation_finished(const fractals::calculation_metrics &m) override {
    calculated = m.fully_evaluated;
  }
  void animation_finished(const fractals::calculation_metrics &) override {}
  void values_changed() override {
    if (finished)
      return;
    if (view->is_animating())
      last_frame = view->values;
    else if (calculated && view->values(0, 0).error == 0) {
      final_frame = view->values;
      finished = true;
    }
  }
};

struct paraboloid {
  double x, y; // Where the gradient is 0
  double curvature;
};

// Finds the position and size of the pattern in smooth_calculation, using a
// least squares fit of its gradient
paraboloid fit_paraboloid(const fractals::view_pixmap &v) {
  double n = 0, sx = 0, sy = 0, sr = 0, sgx = 0, sgy = 0, sg = 0;
  for (int y = 1; y < v.height() - 1; ++y)
    for (int x = 1; x < v.width() - 1; ++x) {
      double gx = (v(x + 1, y).value - v(x - 1, y).value) / 2;
      double gy = (v(x, y + 1).value - v(x, y - 1).value) / 2;
      if (std::isnan(gx) || std::isnan(gy))
        continue;
      ++n;
      sx += x;
      sy += y;
      sr += double(x) * x + double(y) * y;
      sgx += gx;
      sgy += gy;
      sg += gx * x + gy * y;
    }
  assert(n > 0);
  double curvature =
      (sg - (sgx * sx + sgy * sy) / n) / (sr - (sx * sx + sy * sy) / n);
  return {(sx - sgx / curvature) / n, (sy - sgy / curvature) / n, curvature};
}

void test_animation() {
  constexpr int zoom_x = 63, zoom_y = 51;
  animation_listener listener;
  fractals::view view;
  listener.view = &view;
  view.set_listener(&listener);
  view.set_fractal(smooth_fractal{}, true, false);
  view.set_size(width, height);
  listener.finished = true;
  view.set_coords(myosis, true);
  while (!listener.calculated)
    std::this_thread::sleep_for(1ms);
  std::this_thread::sleep_for(20ms);
  listener.calculated = false;
  listener.finished = false;
  view.animate_to(zoom_x, zoom_y, 700ms, true);
  auto deadline = std::chrono::steady_clock::now() + 20s;
  while (!listener.finished) {
    assert(std::chrono::steady_clock::now() < deadline);
    std::this_thread::sleep_for(5ms);
  }

  // The last frame can be some time before the end of the zoom, particularly on a
  // slow machine. So find the scale between the frames, and then the displacement
  // (in pixels) of the fixed point, which is the same in every frame.
  auto a = fit_paraboloid(listener.last_frame);
  auto b = fit_paraboloid(listener.final_frame);
  const double scale = std::sqrt(a.curvature / b.curvature);
  double jump = std::hypot(b.x - zoom_x - scale * (a.x - zoom_x),
                           b.y - zoom_y - scale * (a.y - zoom_y));
  std::cout << "Animation: scale " << scale << ", jump " << jump << " pixels"
            << std::endl;
  assert(jump < 0.02);
}

// Zooms repeatedly into the center of the view without waiting for the
// calculation, to check that the old pixels don't drift away from the center.
void test_drift() {
  for (int w : {width, width + 1})
    for (int h : {height, height + 1}) {
      animation_listener listener;
      fractals::view view;
      listener.view = &view;
      listener.finished = true;
      view.set_listener(&listener);
      view.set_fractal(smooth_fractal{}, true, false);
      view.set_size(w, h);
      slow_calculation = false;
      view.set_coords(myosis, true);
      while (!listener.calculated)
        std::this_thread::sleep_for(1ms);
      std::this_thread::sleep_for(20ms);

      slow_calculation = true;
      for (int i = 0; i < 4; ++i) {
        auto center = myosis;
        center.r = view.get_coords().r * 0.5;
        view.animate_to(center, 100ms, false);
        while (view.is_animating())
          std::this_thread::sleep_for(1ms);
        std::this_thread::sleep_for(20ms);
      }

      // The values are a paraboloid, so find where its gradient is 0
      auto &v = view.values;
      auto vertex = [](int n, auto gradient) {
        double sx = 0, sy = 0, sxx = 0, sxy = 0;
        int count = 0;
        for (int i = n / 4; i < n - n / 4; ++i, ++count) {
          double g = gradient(i);
          sx += i, sy += g, sxx += double(i) * i, sxy += i * g;
        }
        double slope = (count * sxy - sx * sy) / (count * sxx - sx * sx);
        return (sx - sy / slope) / count;
      };
      double dx = vertex(w, [&](int x) {
        return v(x + 1, h / 2).value - v(x - 1, h / 2).value;
      }) - w / 2.0;
      double dy = vertex(h, [&](int y) {
        return v(w / 2, y + 1).value - v(w / 2, y - 1).value;
      }) - h / 2.0;
      std::cout << "Drift, size " << w << "x" << h << ": " << dx << "," << dy
                << " pixels" << std::endl;
      assert(std::hypot(dx, dy) < 0.5);
    }
  slow_calculation = false;
}
} // namespace

int main() {
  test_view(false);
  test_view(true);
  test_animation();
  test_drift();
  return 0;
}
