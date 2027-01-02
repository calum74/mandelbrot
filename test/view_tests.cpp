// Tests AnimatedRenderer and view_animation: automatic depth and colours,
// animations, and the zoom limit. Also tests the registry and metrics.

#include "animated_renderer.hpp"
#include "circle.hpp"
#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "shader_parameters.hpp"
#include "view_animation.hpp"

#undef NDEBUG
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <thread>
#include <vector>

using namespace std::literals::chrono_literals;

namespace {
constexpr int target_halvings = 12;

double halvings(const fractals::view_coords &c) {
  return (std::log(2.0) - c.radius().ln_r()) / std::log(2.0);
}

// The depth of every point increases with each zoom
double depth_at(double halvings) { return 300 + 200 * halvings; }

class test_calculation : public fractals::fractal_calculation {
public:
  double depth = 0;

  double calculate(int, int) const override { return depth; }

  void initialize(const view_coords &c, int, int,
                  std::atomic<bool> &stop) override {
    auto h = halvings(c);
    // Every intermediate frame is too slow to calculate a single point
    if (h > 0.5 && h < target_halvings - 0.01) {
      while (!stop)
        std::this_thread::sleep_for(1ms);
    }
    depth = depth_at(h) < c.max_iterations ? depth_at(h) : 0;
  }
};

class test_factory : public fractals::fractal_calculation_factory {
public:
  std::string name() const override { return "test"; }
  std::string family() const override { return "test"; }
  std::shared_ptr<fractals::fractal_calculation>
  create(const fractals::view_coords &c, int w, int h,
         std::atomic<bool> &stop) const override {
    auto result = std::make_shared<test_calculation>();
    result->initialize(c, w, h, stop);
    return result;
  }
  fractals::view_coords initial_coords() const override {
    return {0.0, 0.0, 2.0, 500};
  }
  bool valid_for(const fractals::view_coords &) const override { return true; }
};

class test_fractal : public fractals::fractal {
public:
  std::shared_ptr<fractals::fractal_calculation_factory>
  create() const override {
    return std::make_shared<test_factory>();
  }
  std::string name() const override { return "test"; }
  std::string family() const override { return "test"; }
};

// Updates the iterations in the same way as the application
class test_listener : public fractals::view_listener {
public:
  fractals::view_animation *view = nullptr;
  std::atomic<int> aborted = 0, aborted_with_depth = 0;
  std::atomic<bool> target_finished = false;
  std::atomic<double> target_depth = 0;

  void calculation_started(numbers::radius, int) override {}
  void values_changed() override {}
  void animation_finished(const fractals::calculation_metrics &) override {}

  void calculation_finished(const fractals::calculation_metrics &m) override {
    if (!m.fully_evaluated) {
      ++aborted;
      if (m.discovered_depth != 0)
        ++aborted_with_depth;
    }
    int new_iterations = m.discovered_depth * 2;
    if (m.discovered_depth > 250 &&
        (m.fully_evaluated ||
         new_iterations > view->get_coords().max_iterations))
      view->set_max_iterations(new_iterations);

    if (m.fully_evaluated &&
        halvings(view->get_coords()) > target_halvings - 0.01) {
      target_depth = m.discovered_depth;
      target_finished = true;
    }
  }
};

void test_animate_to_current_position() {
  test_listener listener;
  fractals::view_animation view(listener);
  listener.view = &view;
  view.animate_step_duration = 30ms;
  view.wait_for_completion = false;

  view.set_size(32, 32);
  view.set_fractal(test_fractal{}, true, false);

  const int target_iterations = 2 * depth_at(target_halvings);
  view.set_coords({0.0, 0.0, std::ldexp(2.0, -target_halvings),
                   target_iterations},
                  false);
  view.animate_to_current_position();

  auto deadline = std::chrono::steady_clock::now() + 20s;
  while (!listener.target_finished) {
    assert(std::chrono::steady_clock::now() < deadline);
    std::this_thread::sleep_for(5ms);
  }

  std::cout << "Final depth = " << listener.target_depth << ", "
            << listener.aborted << " aborted calculations, "
            << listener.aborted_with_depth << " with a stale depth\n";

  assert(listener.aborted > 0);
  assert(std::abs(listener.target_depth - depth_at(target_halvings)) < 1);
  assert(view.get_coords().max_iterations >= target_iterations - 1);
  assert(listener.aborted_with_depth == 0);
}

// Shared between the calculation and the listener
std::atomic<bool> deep_layer_done = false, release_deep = false;

// A shallow view, or a much deeper view that pauses after its first layer
class two_depths_calculation : public fractals::fractal_calculation {
public:
  bool deep = false;

  void initialize(const view_coords &c, int, int,
                  std::atomic<bool> &) override {
    deep = halvings(c) > 1;
  }

  double calculate(int x, int y) const override {
    while (deep && deep_layer_done && !release_deep)
      std::this_thread::sleep_for(1ms);
    return (deep ? 377000 : 300) + x + y;
  }
};

class two_depths_factory : public test_factory {
public:
  std::shared_ptr<fractals::fractal_calculation>
  create(const fractals::view_coords &c, int w, int h,
         std::atomic<bool> &stop) const override {
    auto result = std::make_shared<two_depths_calculation>();
    result->initialize(c, w, h, stop);
    return result;
  }
};

class two_depths_fractal : public test_fractal {
public:
  std::shared_ptr<fractals::fractal_calculation_factory>
  create() const override {
    return std::make_shared<two_depths_factory>();
  }
};

class two_depths_listener : public fractals::view_listener {
public:
  std::atomic<bool> deep = false;
  std::atomic<int> finished = 0;
  void calculation_started(numbers::radius r, int) override {
    deep = r.ln_r() < 0;
  }
  void values_changed() override {
    if (deep)
      deep_layer_done = true;
  }
  void calculation_finished(const fractals::calculation_metrics &) override {
    ++finished;
  }
  void animation_finished(const fractals::calculation_metrics &) override {}
};

// Resetting the gradient during a calculation must not use the depth of the
// previous view, which could give a negative gradient.
void test_scale_palette_during_calculation() {
  two_depths_listener listener;
  fractals::AnimatedRenderer renderer(listener);

  auto wait_for = [](auto condition) {
    auto deadline = std::chrono::steady_clock::now() + 20s;
    while (!condition()) {
      assert(std::chrono::steady_clock::now() < deadline);
      std::this_thread::sleep_for(1ms);
    }
  };
  auto scaled_gradient = [&] {
    renderer.scale_palette();
    fractals::shader_parameters params;
    renderer.colourMap->getParameters(params);
    return params.colour_gradient;
  };

  renderer.resize(64, 64);
  renderer.set_fractal(two_depths_fractal{}, true);
  renderer.set_coords({0.0, 0.0, 2.0, 500});
  wait_for([&] { return listener.finished > 0 && renderer.fully_calculated(); });

  renderer.set_coords({0.0, 0.0, 0.01, 400000});
  wait_for([] { return deep_layer_done.load(); });
  double during = scaled_gradient();

  int finished = listener.finished;
  release_deep = true;
  wait_for([&] { return listener.finished > finished; });
  double after = scaled_gradient();

  std::cout << "Gradient during calculation = " << during
            << ", after = " << after << std::endl;
  assert(during > 0 && during <= after);
  assert(std::abs(after - 126 / 5.0) < 1e-6);
}

// The gradient of a deep view isn't suitable for the initial view
void test_reset_gradient() {
  two_depths_listener listener;
  fractals::AnimatedRenderer renderer(listener);
  auto &colours = *renderer.colourMap;
  auto get_parameters = [&] {
    fractals::shader_parameters params;
    colours.getParameters(params);
    return params;
  };
  const auto initial = get_parameters();
  const auto initial_colour = colours(100);

  // As if we had zoomed in, including the gradients of the intermediate depths
  auto use_deep_gradient = [&](bool auto_gradient) {
    auto params = initial;
    params.colour_gradient = 700;
    params.colour_offset = 0.5;
    params.auto_gradient = auto_gradient;
    colours.setParameters(params);
    colours.maybeUpdateRange(10, 50);
    assert(colours(100) != initial_colour);
  };
  auto is_reset = [&] {
    auto params = get_parameters();
    bool result = params.colour_gradient == initial.colour_gradient &&
                  params.colour_offset == initial.colour_offset;
    assert(result == (colours(100) == initial_colour));
    return result;
  };

  renderer.resize(32, 32);
  use_deep_gradient(true);
  renderer.set_fractal(test_fractal{}, false); // Stays in the same place
  assert(!is_reset());
  renderer.set_fractal(test_fractal{}, true);
  assert(is_reset());

  renderer.set_coords({0.0, 0.0, 0.01, 1000});
  use_deep_gradient(true);
  renderer.animate_to_here();
  assert(is_reset());
  renderer.cancel_animations();

  // The user chose this gradient
  renderer.set_coords({0.0, 0.0, 0.01, 1000});
  use_deep_gradient(false);
  renderer.animate_to_here();
  assert(!is_reset());
  renderer.cancel_animations();
}

// A shallow view with a deep strip on the right. After the first view, each
// calculation stops responding after a few points until it's interrupted.
std::atomic<int> points_until_blocked = 0;
std::atomic<bool> block_points = false, points_blocked = false;

class deep_edge_calculation : public fractals::fractal_calculation {
public:
  std::atomic<bool> *stop = nullptr;

  void initialize(const view_coords &, int, int,
                  std::atomic<bool> &s) override {
    stop = &s;
  }

  double calculate(int x, int y) const override {
    if (block_points && --points_until_blocked < 0) {
      points_blocked = true;
      while (!*stop)
        std::this_thread::sleep_for(1ms);
      return 300;
    }
    return x < 48 ? 300 + x + y : 5000 + x + y;
  }
};

class deep_edge_factory : public test_factory {
public:
  std::shared_ptr<fractals::fractal_calculation>
  create(const fractals::view_coords &c, int w, int h,
         std::atomic<bool> &stop) const override {
    auto result = std::make_shared<deep_edge_calculation>();
    result->initialize(c, w, h, stop);
    return result;
  }
};

class deep_edge_fractal : public test_fractal {
public:
  std::shared_ptr<fractals::fractal_calculation_factory>
  create() const override {
    return std::make_shared<deep_edge_factory>();
  }
};

// Rotating interrupts most calculations before they reach the deepest pixels.
// This must not change the colours of the pixels that are still displayed.
void test_gradient_when_rotating() {
  two_depths_listener listener;
  fractals::AnimatedRenderer renderer(listener);
  auto wait_for = [](auto condition) {
    auto deadline = std::chrono::steady_clock::now() + 20s;
    while (!condition()) {
      assert(std::chrono::steady_clock::now() < deadline);
      std::this_thread::sleep_for(1ms);
    }
  };

  renderer.resize(64, 64);
  renderer.set_fractal(deep_edge_fractal{}, true);
  wait_for([&] { return listener.finished > 0 && renderer.fully_calculated(); });
  renderer.view.set_coords(renderer.initial_coords(), false);
  int finished = listener.finished;
  renderer.calculate_async();
  wait_for([&] { return listener.finished > finished; });

  auto get_colours = [&] {
    std::vector<fractals::RGB> result;
    for (double depth = 300; depth < 5000; depth += 10)
      result.push_back((*renderer.colourMap)(depth));
    return result;
  };
  const auto before = get_colours();

  block_points = true;
  for (int i = 0; i < 5; ++i) {
    points_until_blocked = 3; // The top left, which is shallow
    points_blocked = false;
    renderer.zoom_and_rotate(1.0, 0.01, 32, 32);
    wait_for([] { return points_blocked.load(); });
  }
  renderer.cancel_animations(); // Interrupts the last calculation
  assert(get_colours() == before);
  block_points = false;
}

// There is a hard limit on the radius, however we get there
void test_zoom_limit() {
  two_depths_listener listener;
  release_deep = true;
  fractals::AnimatedRenderer renderer(listener);
  auto &view = renderer.view;
  const auto &min_radius = fractals::view_coords::min_radius();

  auto wait_for = [](auto condition) {
    auto deadline = std::chrono::steady_clock::now() + 20s;
    while (!condition()) {
      assert(std::chrono::steady_clock::now() < deadline);
      std::this_thread::sleep_for(1ms);
    }
  };
  auto get_coords = [&] {
    fractals::view_coords coords;
    view.copy_coords(coords, true);
    return coords;
  };
  auto wait_for_animation = [&] {
    wait_for([&] { return !renderer.get_progress().animating; });
  };
  auto at_limit = [&] {
    auto r = get_coords().r;
    assert(r >= min_radius);
    return r < min_radius * (1 + 1e-5);
  };
  // `ratio` is relative to the limit
  auto start_at = [&](double ratio) {
    renderer.set_coords({0.1, 0.2, min_radius * ratio, 500});
  };

  renderer.resize(64, 64);
  renderer.set_fractal(two_depths_fractal{}, true);
  assert(numbers::to_string(
             numbers::number_cast<numbers::radius>(min_radius), 1) ==
         "1.0e-10000");

  // Going straight there, including radii that are rounded down to 0
  for (double ratio : {1.0, 0.5, 1e-10, 0.0}) {
    start_at(ratio);
    assert(get_coords().r == min_radius);
  }
  start_at(1.5);
  assert(!at_limit());

  // The mouse wheel. The point under the cursor stays in the same place.
  auto before = get_coords();
  auto fixed = before.map_point(64, 64, 10, 20);
  renderer.zoom(0.5, 10, 20, false);
  assert(at_limit());
  auto after = get_coords();
  fixed = after.map_point(64, 64, 10, 20);
  auto p = before.map_point(
      64, 64, {fixed.first, fixed.second, before.r, before.max_iterations});
  assert(std::abs(p.x - 10) < 1e-6 && std::abs(p.y - 20) < 1e-6);
  for (int i = 0; i < 10; ++i)
    renderer.zoom(0.5, 10, 20, false);
  assert(get_coords().same_view(after)); // Doesn't drift
  renderer.zoom(2, 10, 20, false);
  assert(!at_limit());

  // Pinching
  start_at(1.5);
  renderer.zoom_and_rotate(0.5, 0, 10, 20);
  assert(at_limit());
  after = get_coords();
  renderer.zoom_and_rotate(0.5, 0, 10, 20);
  assert(get_coords().same_view(after));
  renderer.zoom_and_rotate(0.5, 0.1, 10, 20); // Can still rotate
  assert(at_limit());
  assert(std::abs(get_coords().rotation - 0.1) < 1e-9);
  renderer.scroll(5, 5); // and scroll
  assert(at_limit());

  // A single animated step
  start_at(1.5);
  renderer.set_cursor(10, 20);
  renderer.smooth_zoom_in();
  wait_for_animation();
  assert(at_limit());
  after = get_coords();
  renderer.smooth_zoom_in();
  assert(!renderer.get_progress().animating);
  assert(get_coords().same_view(after));

  // Continuous zooms, which stop by themselves
  view.navigate_step_duration = view.animate_step_duration = 30ms;
  for (bool wait : {false, true}) {
    view.wait_for_completion = wait;
    start_at(5);
    renderer.zoom_at_cursor();
    wait_for_animation();
    assert(at_limit());
    after = get_coords();
    renderer.zoom_at_cursor();
    assert(!renderer.get_progress().animating);
    assert(get_coords().same_view(after));

    start_at(5);
    renderer.auto_navigate();
    wait_for_animation();
    assert(at_limit());
    renderer.auto_navigate();
    assert(!renderer.get_progress().animating);
  }

  // Interrupting the last step
  start_at(1.5);
  view.navigate_step_duration = 10s;
  renderer.zoom_at_cursor();
  assert(renderer.get_progress().animating);
  std::this_thread::sleep_for(50ms);
  renderer.cancel_animations();
  assert(!renderer.get_progress().animating);
  assert(!at_limit());

  // Zooming to a center, which only moves if we are at the limit
  auto center = get_coords();
  center.x += min_radius * 0.25;
  assert(renderer.zoom_to(get_coords(), center));
  wait_for_animation();
  assert(at_limit());
  assert(get_coords().x == center.x);
  center.x += min_radius * 0.25;
  assert(renderer.zoom_to(get_coords(), center));
  assert(!renderer.get_progress().animating);
  assert(at_limit());
  assert(get_coords().x == center.x);

  wait_for([&] { return renderer.fully_calculated(); });
}

// The maximum iterations only change automatically if automatic depth is enabled
// and they weren't chosen for this view
void test_iterations() {
  two_depths_listener listener;
  fractals::AnimatedRenderer renderer(listener);
  auto calculate = [&] {
    const int finished = listener.finished;
    renderer.calculate_async();
    const auto deadline = std::chrono::steady_clock::now() + 20s;
    while (listener.finished == finished || !renderer.fully_calculated()) {
      assert(std::chrono::steady_clock::now() < deadline);
      std::this_thread::sleep_for(1ms);
    }
  };
  constexpr int initial = 100000;
  renderer.resize(64, 64);
  renderer.set_fractal(two_depths_fractal{}, true);
  renderer.cancel_animations();

  renderer.enable_auto_depth(false);
  renderer.view.set_coords({0.0, 0.0, 2.0, initial}, false);
  calculate();
  assert(renderer.iterations() == initial);

  assert(renderer.fully_calculated());
  renderer.enable_auto_depth(true);
  renderer.view.set_coords({0.0, 0.0, 2.0, initial}, false);
  assert(!renderer.fully_calculated()); // Not the previous image
  calculate();
  const int automatic = renderer.iterations();
  assert(automatic < initial);

  renderer.increase_iterations();
  assert(renderer.iterations() == 2 * automatic);
  calculate();
  assert(renderer.iterations() == 2 * automatic);

  renderer.decrease_iterations();
  renderer.decrease_iterations();
  calculate();
  assert(renderer.iterations() == automatic / 2);

  // The limits
  for (int i = 0; i < 40; ++i)
    renderer.decrease_iterations();
  assert(renderer.iterations() == 1);
  for (int i = 0; i < 40; ++i)
    renderer.increase_iterations();
  assert(renderer.iterations() >= 1 << 29);

  // Another view chooses its own iterations
  renderer.view.set_coords({0.1, 0.0, 2.0, initial}, false);
  calculate();
  assert(renderer.iterations() == automatic);
}

// The metrics include how many iterations were needed
void test_average_iterations() {
  std::atomic<bool> stop = false;
  auto factory = mandelbrot_fractal.create();
  const fractals::view_coords coords{-0.75, 0.1, 0.05, 1000};
  constexpr int size = 64;
  auto average = [&] {
    auto calculation = factory->create(coords, size, size, stop);
    assert(calculation->average_iterations() == 0);
    for (int y = 0; y < size; ++y)
      for (int x = 0; x < size; ++x)
        calculation->calculate(x, y);
    assert(calculation->average_skipped() <= calculation->average_iterations());
    return calculation->average_iterations();
  };
  const double expected = average();
  assert(expected > 1);
  assert(average() == expected); // Starts again for each image

  auto calculation = factory->create(coords, size, size, stop);
  const std::vector<char> needed(size * size, 1);
  calculation->calculate_tiles(needed, 2, stop, [](auto) {});
  assert(std::abs(calculation->average_iterations() - expected) <
         0.01 * expected);
  assert(calculation->average_skipped() > 0);
  assert(calculation->average_skipped() <= calculation->average_iterations());
}

// Names are stored in bookmarks, so old names must still work
void test_registry() {
  auto registry = fractals::make_registry();
  assert(!registry->lookup("Mandelbrot set"));
  registry->add(mandelbrot_fractal);
  registry->add(mandelbrot5_fractal);
  registry->add(circle_fractal);
  for (auto &[name, fractal] : registry->listFractals())
    assert(registry->lookup(name) == &fractal);
  assert(registry->lookup("Mandelbox (power 5)") == &mandelbrot5_fractal);
  assert(registry->lookup("Unknown") == &mandelbrot_fractal);
}

void test_empty_range() {
  auto shader = fractals::make_shader();
  fractals::shader_parameters before, after;
  shader->getParameters(before);
  shader->setRange(500, 500);
  shader->setRange(500, 100);
  shader->getParameters(after);
  assert(before.colour_gradient == after.colour_gradient);
}
} // namespace

// Every point is next to the boundary, or none of them are. Each image takes a while.
std::atomic<bool> has_boundary = true;

class slow_calculation : public fractals::fractal_calculation {
public:
  void initialize(const view_coords &, int, int,
                  std::atomic<bool> &stop) override {
    const auto end = std::chrono::steady_clock::now() + 60ms;
    while (!stop && std::chrono::steady_clock::now() < end)
      std::this_thread::sleep_for(1ms);
  }
  double calculate(int x, int y) const override {
    return has_boundary ? 300 + x + y : 300;
  }
};

class slow_factory : public test_factory {
public:
  std::shared_ptr<fractals::fractal_calculation>
  create(const fractals::view_coords &c, int w, int h,
         std::atomic<bool> &stop) const override {
    auto result = std::make_shared<slow_calculation>();
    result->initialize(c, w, h, stop);
    return result;
  }
};

class slow_fractal : public test_fractal {
public:
  std::shared_ptr<fractals::fractal_calculation_factory>
  create() const override {
    return std::make_shared<slow_factory>();
  }
};

class navigation_listener : public fractals::view_listener {
public:
  std::atomic<int> finished = 0, interrupted = 0;
  void calculation_started(numbers::radius, int) override {}
  void values_changed() override {}
  void calculation_finished(const fractals::calculation_metrics &m) override {
    ++(m.fully_evaluated ? finished : interrupted);
  }
  void animation_finished(const fractals::calculation_metrics &) override {}
};

void test_random_navigation() {
  navigation_listener listener;
  fractals::AnimatedRenderer renderer(listener);
  auto wait_for = [](auto condition) {
    auto deadline = std::chrono::steady_clock::now() + 20s;
    while (!condition()) {
      assert(std::chrono::steady_clock::now() < deadline);
      std::this_thread::sleep_for(1ms);
    }
  };
  auto animating = [&] { return renderer.get_progress().animating; };
  const fractals::view_coords start{0.0, 0.0, 2.0, 500};

  renderer.resize(64, 48);
  renderer.set_fractal(slow_fractal{}, true);
  renderer.set_animation_speed(5ms, true); // Much faster than the images

  // Start before the first image is finished. Every image is then finished before
  // the next one starts, even though they are late.
  renderer.set_coords(start);
  listener.finished = listener.interrupted = 0;
  renderer.auto_navigate();
  assert(renderer.view.get_coords().same_view(start));
  wait_for([&] { return listener.finished >= 6; });
  assert(listener.interrupted == 0);
  assert(animating());

  // Stop at any time, including while waiting for an image
  renderer.auto_navigate();
  assert(!animating());
  for (int i = 0; i < 60; ++i) {
    renderer.auto_navigate();
    assert(animating());
    std::this_thread::sleep_for(std::chrono::milliseconds(3 * (i % 30)));
    if (i % 2)
      renderer.auto_navigate();
    else
      renderer.cancel_animations();
    assert(!animating());
  }

  // Moving the view doesn't stop it from continuing
  renderer.set_coords(start);
  renderer.auto_navigate();
  wait_for([&] { return renderer.view.is_animating(); });
  renderer.scroll(3, 4);
  listener.finished = 0;
  wait_for([&] { return listener.finished >= 4; });
  renderer.cancel_animations();

  // Stops by itself if there is nothing to look at
  has_boundary = false;
  renderer.set_coords(start);
  renderer.auto_navigate();
  wait_for([&] { return !animating(); });
  assert(renderer.view.get_coords().same_view(start));
  assert(renderer.fully_calculated());
  renderer.auto_navigate(); // When it has already been calculated
  assert(!animating());

  // Destroy it during an animation
  has_boundary = true;
  renderer.set_coords(start);
  renderer.auto_navigate();
  wait_for([&] { return renderer.view.is_animating(); });
}

// Finds images with a whole minibrot in the middle
class minibrot_listener : public fractals::view_listener {
public:
  const fractals::view_animation *view = nullptr;
  std::atomic<int> images = 0, minibrots = 0, interrupted = 0;
  bool was_minibrot = false;

  void calculation_started(numbers::radius, int) override {}
  void values_changed() override {}
  void calculation_finished(const fractals::calculation_metrics &m) override {
    if (!m.fully_evaluated) {
      ++interrupted;
      return;
    }
    const auto &image = view->calculated_values();
    const int w = image.width(), h = image.height();
    int solid = 0, solid_edge = 0;
    for (int y = 0; y < h; ++y)
      for (int x = 0; x < w; ++x)
        if (image(x, y).value == 0) {
          ++solid;
          solid_edge += x == 0 || y == 0 || x == w - 1 || y == h - 1;
        }
    const bool minibrot = image(w / 2, h / 2).value == 0 && solid_edge == 0 &&
                          solid > 0.03 * w * h;
    // Ignore the whole set, which is where this starts
    if (minibrot && !was_minibrot && images > 0)
      ++minibrots;
    was_minibrot = minibrot;
    ++images;
  }
  void animation_finished(const fractals::calculation_metrics &) override {}
};

void test_navigating_to_minibrots() {
  for (auto *fractal : {&mandelbrot_fractal, &mandelbrot3_fractal}) {
    minibrot_listener listener;
    fractals::AnimatedRenderer renderer(listener);
    listener.view = &renderer.view;
    renderer.resize(120, 90);
    renderer.view.set_navigation_seed(1);
    renderer.set_fractal(*fractal, true);
    renderer.set_animation_speed(5ms, true);
    renderer.auto_navigate();
    const auto deadline = std::chrono::steady_clock::now() + 60s;
    // More than one, so that it has also carried on afterwards
    while (listener.minibrots < 2) {
      assert(renderer.get_progress().animating);
      assert(std::chrono::steady_clock::now() < deadline);
      std::this_thread::sleep_for(1ms);
    }
    assert(listener.interrupted == 0);
    std::cout << "Found 2 minibrots in " << listener.images << " images of "
              << renderer.fractal_name() << std::endl;
    renderer.cancel_animations();
  }
}

int main() {
  test_scale_palette_during_calculation();
  test_iterations();
  test_average_iterations();
  test_registry();
  test_empty_range();
  test_gradient_when_rotating();
  test_reset_gradient();
  test_animate_to_current_position();
  test_zoom_limit();
  test_random_navigation();
  test_navigating_to_minibrots();
  return 0;
}
