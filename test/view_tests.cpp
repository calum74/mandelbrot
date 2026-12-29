// Tests the iteration depth when calculations are aborted by an animation.

#include "animated_renderer.hpp"
#include "fractal_calculation.hpp"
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
  renderer.enable_symmetry(false);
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

int main() {
  test_scale_palette_during_calculation();
  test_empty_range();
  test_gradient_when_rotating();
  test_reset_gradient();
  test_animate_to_current_position();
  return 0;
}
