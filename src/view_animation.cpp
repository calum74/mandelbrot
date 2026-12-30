#include "view_animation.hpp"

#include <algorithm>

using namespace std::literals::chrono_literals;

// Where to start when animating to the current position
constexpr double initial_radius = 2.0;
constexpr int initial_iterations = 500;

fractals::view_animation::view_animation(fractals::view_listener &listener)
    : listener(listener) {
  view.set_listener(this);
  wait_for_completion = false;
  zoom_step_duration = 100ms;
  navigate_step_duration = 750ms;
  animate_step_duration = 500ms;

  mode = animation::none;
  animation_loop_thread = std::async([&] { animation_loop(); });
}

fractals::view_animation::~view_animation() {
  {
    // Without the lock, the notification can be sent just before the thread
    // starts to wait, and is then lost.
    std::unique_lock<std::mutex> lock(mutex);
    mode = animation::shutdown;
  }
  animation_variable.notify_one();
  animation_loop_thread.wait();
}

void fractals::view_animation::animate_to(
    int x, int y, std::chrono::duration<double> duration,
    bool wait_for_completion) {
  view.animate_to(x, y, duration, wait_for_completion);
}

void fractals::view_animation::set_coords(const view_coords &coords,
                                          bool recalculate) {
  view.set_coords(coords, recalculate);
}

void fractals::view_animation::set_fractal(const fractal &f, bool init,
                                           bool recalculate) {
  view.set_fractal(f, init, recalculate);
}

void fractals::view_animation::set_threading(int threading) {
  view.set_threading(threading);
}

void fractals::view_animation::enable_symmetry(bool enabled) {
  view.enable_symmetry(enabled);
}

void fractals::view_animation::enable_orbit_tree(bool enabled) {
  view.enable_orbit_tree(enabled);
}

void fractals::view_animation::animate_to_center(
    std::chrono::duration<double> duration, bool wait_for_completion) {
  view.animate_to_center(duration, wait_for_completion, 0.5);
}

void fractals::view_animation::start_calculating() { view.start_calculating(); }

void fractals::view_animation::update_iterations(
    fractals::calculation_metrics const &metrics) {
  view.update_iterations(metrics);
}

void fractals::view_animation::set_max_iterations(int max) {
  view.set_max_iterations(max);
}

void fractals::view_animation::decrease_iterations() {
  view.decrease_iterations();
}

void fractals::view_animation::increase_iterations() {
  view.increase_iterations();
}

void fractals::view_animation::stop_current_animation_and_set_as_current() {
  // The animation thread could be starting the next step
  std::unique_lock<std::mutex> lock(mutex);
  mode = animation::none;
  view.stop_current_animation_and_set_as_current();
}

void fractals::view_animation::zoom(int x, int y, double ratio) {
  view.zoom(x, y, ratio);
}

void fractals::view_animation::zoom_and_rotate(double ratio, double angle,
                                               double x, double y) {
  view.zoom_and_rotate(ratio, angle, x, y);
}

void fractals::view_animation::scroll(int dx, int dy) { view.scroll(dx, dy); }

void fractals::view_animation::set_size(int w, int h, double pixel_aspect) {
  // TODO: Could be delayed until the next calculation
  view.set_size(w, h, pixel_aspect);
}

const fractals::view_coords &fractals::view_animation::get_coords() const {
  return view.get_coords();
}

const fractals::calculation_metrics &
fractals::view_animation::get_metrics() const {
  return view.get_metrics();
}

fractals::calculation_progress fractals::view_animation::get_progress() const {
  bool navigating = mode != animation::none;
  auto progress = view.get_progress();
  progress.animating = progress.animating || navigating;
  return progress;
}

const fractals::view_pixmap &fractals::view_animation::values() const {
  return view.values;
}

bool fractals::view_animation::is_animating() const {
  return view.is_animating();
}

fractals::view_coords fractals::view_animation::initial_coords() const {
  return view.initial_coords();
}

std::string fractals::view_animation::get_fractal_name() const {
  return view.get_fractal_name();
}

std::string fractals::view_animation::get_fractal_family() const {
  return view.get_fractal_family();
}

int fractals::view_animation::width() const { return view.width(); }

int fractals::view_animation::height() const { return view.height(); }

void fractals::view_animation::calculation_started(numbers::radius r,
                                                   int max_iterations) {
  listener.calculation_started(r, max_iterations);
}

void fractals::view_animation::values_changed() { listener.values_changed(); }

void fractals::view_animation::calculation_finished(
    const calculation_metrics &metrics) {
  listener.calculation_finished(metrics);

  quality_duration = 1s * metrics.seconds_per_point * width() * height();
  random_x = metrics.p9999_x;
  random_y = metrics.p9999_y;

  if (mode == animation::start_navigate_to_point) {
    mode = animation::navigate_to_point;
    animation_variable.notify_one();
  }
}

void fractals::view_animation::animation_finished(
    const calculation_metrics &metrics) {
  listener.animation_finished(metrics);
  animation_variable.notify_one();
}

void fractals::view_animation::navigate_at_cursor(int x, int y) {
  std::unique_lock<std::mutex> lock(mutex);

  mouse_at(x, y);

  if (mode == animation::none) {
    mode = animation::navigate_at_cursor;
    view.animate_to(x, y, navigate_step_duration, wait_for_completion);
    stop_at_zoom_limit();
  } else {
    mode = animation::none;
    view.stop_current_animation_and_set_as_current();
  }
}

void fractals::view_animation::mouse_at(int x, int y) {
  mouse_x = x;
  mouse_y = y;
}

std::pair<std::chrono::duration<double>, bool>
fractals::view_animation::get_step_duration(
    std::chrono::duration<double> duration) const {
  bool wait = wait_for_completion;
  if (wait_for_completion) {
    auto min_duration = duration;
    duration = 1.1 * quality_duration;
    constexpr auto max_step_size = 5s;
    if (duration > max_step_size) {
      duration = max_step_size;
      wait = false;
    }
    if (duration < min_duration) {
      duration = animate_step_duration;
    }
    return {duration, wait};
  }
  return {duration, false};
}

void fractals::view_animation::stop_at_zoom_limit() {
  // This doesn't interrupt the last step
  if (!view.can_zoom_in())
    mode = animation::none;
}

void fractals::view_animation::animation_loop() {
  std::unique_lock<std::mutex> lock(mutex);
  constexpr auto max_step_size = 5s;

  while (mode != animation::shutdown) {
    animation_variable.wait(lock);

    switch (mode) {
    case animation::navigate_at_cursor: {
      auto [duration, wait] = get_step_duration(navigate_step_duration);
      view.animate_to(mouse_x, mouse_y, duration, wait);
      stop_at_zoom_limit();
    } break;
    case animation::navigate_to_point: {

      auto current_r = view.get_coords().radius();
      auto new_r = current_r * numbers::radius{0.5};
      auto [duration, wait] = get_step_duration(animate_step_duration);
      if (new_r > zoom_limit) {
        view.animate_to_center(duration, wait, 0.5,
                               estimate_iterations(new_r));
      } else {
        auto r = zoom_limit / current_r;
        // TODO: Adjust animation duration on the last step
        // otherwise the last step can appear to move more slowly.
        // It's a cute bug that we could just keep.
        view.animate_to_center(duration, wait, r.to_double(),
                               zoom_limit_iterations);
        mode = animation::none;
      }
    } break;
    case animation::navigate_randomly: {
      auto [duration, wait] = get_step_duration(animate_step_duration);
      view.animate_to(random_x, random_y, duration, wait);
      stop_at_zoom_limit();
      break;
    }
    case animation::start_navigate_to_point:
    case animation::none:
    case animation::single_zoom:
    case animation::shutdown:
      break;
    }
  }
}

int fractals::view_animation::estimate_iterations(numbers::radius r) const {
  // We can't rely on the depths found during the animation, because each
  // calculation could be interrupted before it has found anything. Instead,
  // interpolate by the zoom level.
  auto start = numbers::radius{initial_radius}.ln_r();
  auto total = start - zoom_limit.ln_r();
  if (total <= 0)
    return zoom_limit_iterations;
  auto fraction = std::clamp((start - r.ln_r()) / total, 0.0, 1.0);
  return initial_iterations +
         fraction * (zoom_limit_iterations - initial_iterations);
}

void fractals::view_animation::animate_to_current_position() {
  std::unique_lock<std::mutex> lock(mutex);
  auto c = view.get_coords();
  zoom_limit = c.radius();
  zoom_limit_iterations = c.max_iterations;
  c.r = initial_radius;
  c.max_iterations = initial_iterations;
  view.set_coords(c, false);
  mode = animation::start_navigate_to_point;
  view.start_calculating();
}

void fractals::view_animation::smooth_zoom_at_cursor(int x, int y) {
  std::unique_lock<std::mutex> lock(mutex);

  mouse_at(x, y);

  if (mode != animation::none) {
    mode = animation::none;
    view.stop_current_animation_and_set_as_current();
  }
  view.animate_to(x, y, zoom_step_duration, false);
}

bool fractals::view_animation::copy_coords(view_coords &out,
                                          bool wait) const {
  std::unique_lock<std::mutex> lock(mutex, std::defer_lock);
  if (wait)
    lock.lock();
  else if (!lock.try_lock())
    return false;
  out = view.get_coords();
  return true;
}

int fractals::view_animation::get_fractal_power() const {
  return view.get_fractal_power();
}

bool fractals::view_animation::zoom_to(const view_coords &from,
                                       view_coords center) {
  std::unique_lock<std::mutex> lock(mutex);

  auto &current = view.get_coords();
  if (!current.same_view(from))
    return false;

  if (mode != animation::none) {
    mode = animation::none;
    view.stop_current_animation_and_set_as_current();
  }

  // The radius can change when stopping the animation
  center.r = view.get_coords().r * 0.5;
  view.animate_to(center, zoom_step_duration, false);
  return true;
}

void fractals::view_animation::navigate_randomly() {
  std::unique_lock<std::mutex> lock(mutex);

  if (mode != animation::none) {
    mode = animation::none;
    view.stop_current_animation_and_set_as_current();
  } else {
    mode = animation::navigate_randomly;
    auto [duration, wait] = get_step_duration(animate_step_duration);
    view.animate_to(random_x, random_y, duration, wait);
    stop_at_zoom_limit();
  }
}

bool fractals::view_animation::fully_calculated() const {
  return view.fully_calculated();
}
