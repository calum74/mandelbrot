// Implements view_animation. A thread starts each step of an animation.

#include "view_animation.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <tuple>

using namespace std::literals::chrono_literals;

// Where to start when animating to the current position
constexpr double initial_radius = 2.0;
constexpr int initial_iterations = 500;

// Random navigation is slower than other animations, because it's for watching
// rather than for getting somewhere
constexpr double random_slowdown = 2;

// We have arrived at a minibrot when the radius is less than this, relative to its
// size. All of it is visible at about 1.3, and each zoom is x2.
constexpr double arrival_radius = 3;

// Ignore minibrots that are already visible, relative to the radius
constexpr double max_minibrot_size = 1 / 16.0;

// Minibrots that need more iterations than this would be slow to find. Each one that we
// visit multiplies the period of the next, so allow more when choosing where to go than
// when comparing lots of places.
constexpr int max_minibrot_period = 2000000, max_nearby_period = 50000;

// The position of a minibrot isn't accurate enough after zooming in this far, so find
// it again
constexpr double refine_ratio = 1e-6;

// Give up on the way to a minibrot if images take this much too long. The slowest images
// are just before we arrive, so persevere.
constexpr double max_lateness = 10;

// How long to spend on finding minibrots near the next destination, as a proportion of
// the time available for an image
constexpr double search_time = 0.15;

namespace {
double zooms_until_arrival(const fractals::view_coords &coords,
                           const fractals::minibrot &target) {
  return ((coords.radius() / target.size).ln_r() - std::log(arrival_radius)) /
         std::numbers::ln2;
}
} // namespace

fractals::view_animation::view_animation(fractals::view_listener &listener)
    : listener(listener), navigator(std::random_device{}()) {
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
    std::unique_lock<std::mutex> lock(mutex);
    mode = animation::shutdown;
  }
  wake_animation_loop();
  animation_loop_thread.wait();
}

void fractals::view_animation::animate_to(
    int x, int y, std::chrono::duration<double> duration,
    bool wait_for_completion) {
  view.animate_to(x, y, duration, wait_for_completion);
}

void fractals::view_animation::set_coords(const view_coords &coords,
                                          bool recalculate) {
  // The functions that move the view need the lock because animation_loop() could be
  // starting the next step
  std::unique_lock<std::mutex> lock(mutex);
  forget_finished_image();
  view.set_coords(coords, recalculate);
}

void fractals::view_animation::set_fractal(const fractal &f, bool init,
                                           bool recalculate) {
  std::unique_lock<std::mutex> lock(mutex);
  forget_finished_image();
  view.set_fractal(f, init, recalculate);
}

void fractals::view_animation::set_threading(int threading) {
  view.set_threading(threading);
}

void fractals::view_animation::enable_orbit_tree(bool enabled) {
  view.enable_orbit_tree(enabled);
}

void fractals::view_animation::start_calculating() {
  std::unique_lock<std::mutex> lock(mutex);
  view.start_calculating();
}

void fractals::view_animation::set_max_iterations(int max) {
  view.set_max_iterations(max);
}

void fractals::view_animation::stop_current_animation_and_set_as_current() {
  // The animation thread could be starting the next step
  std::unique_lock<std::mutex> lock(mutex);
  mode = animation::none;
  view.stop_current_animation_and_set_as_current();
}

void fractals::view_animation::zoom(int x, int y, double ratio) {
  std::unique_lock<std::mutex> lock(mutex);
  view.zoom(x, y, ratio);
}

void fractals::view_animation::zoom_and_rotate(double ratio, double angle,
                                               double x, double y) {
  std::unique_lock<std::mutex> lock(mutex);
  view.zoom_and_rotate(ratio, angle, x, y);
}

void fractals::view_animation::scroll(int dx, int dy) {
  std::unique_lock<std::mutex> lock(mutex);
  view.scroll(dx, dy);
}

void fractals::view_animation::set_size(int w, int h, double pixel_aspect) {
  std::unique_lock<std::mutex> lock(mutex);
  forget_finished_image();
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

const fractals::view_pixmap &
fractals::view_animation::calculated_values() const {
  return view.calculated_values();
}

std::shared_ptr<const fractals::reference_orbit>
fractals::view_animation::get_reference_orbit() const {
  return view.get_reference_orbit();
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
  forget_finished_image();
  listener.calculation_started(r, max_iterations);
}

void fractals::view_animation::values_changed() { listener.values_changed(); }

void fractals::view_animation::calculation_finished(
    const calculation_metrics &metrics) {
  listener.calculation_finished(metrics);

  quality_duration =
      1s * metrics.seconds_per_point * view.calculated_values().size();

  if (metrics.fully_evaluated && mode == animation::navigate_randomly)
    look_for_minibrot();

  if (metrics.fully_evaluated) {
    std::lock_guard<std::mutex> lock(navigation_mutex);
    const double pixels = view.calculated_values().size();
    // If most pixels were already known then the time isn't representative
    const double render_time = metrics.points_calculated > 0.5 * pixels
                                   ? metrics.render_time_seconds
                                   : 0;
    finished = {view.get_coords(), render_time};
    if (mode == animation::navigate_randomly)
      choose_destination();
  }

  if (mode == animation::start_navigate_to_point) {
    mode = animation::navigate_to_point;
    wake_animation_loop();
  } else if (mode == animation::navigate_randomly) {
    wake_animation_loop();
  }
}

void fractals::view_animation::animation_finished(
    const calculation_metrics &metrics) {
  listener.animation_finished(metrics);
  wake_animation_loop();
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
  while (mode != animation::shutdown) {
    {
      std::unique_lock<std::mutex> lock(navigation_mutex);
      animation_variable.wait(lock, [&] { return event; });
      event = false;
    }
    std::unique_lock<std::mutex> lock(mutex);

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
        // This is usually a smaller step in the same time, so looks slower
        view.animate_to_center(duration, wait, r.to_double(),
                               zoom_limit_iterations);
        mode = animation::none;
      }
    } break;
    case animation::navigate_randomly:
      continue_navigation();
      break;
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
    bool ready = false;
    {
      std::lock_guard<std::mutex> lock(navigation_mutex);
      navigator.restart();
      target_minibrot.reset();
      next_destination.reset();
      keep_speed = false;
      if (finished) {
        choose_destination();
        ready = true;
      }
    }
    // Otherwise, calculation_finished() carries on
    if (ready)
      continue_navigation();
    else if (!view.get_progress().calculating)
      view.start_calculating();
  }
}

void fractals::view_animation::set_navigation_seed(unsigned seed) {
  std::lock_guard<std::mutex> lock(navigation_mutex);
  navigator = random_navigator(seed);
}

std::chrono::duration<double>
fractals::view_animation::random_step_duration() const {
  return random_slowdown * animate_step_duration;
}

std::optional<fractals::minibrot>
fractals::view_animation::find_minibrot_near(view_coords coords,
                                             double max_size, int max_period) {
  // Not limited by the iterations of the image, because deep minibrots need more
  coords.max_iterations = max_period;
  return find_minibrot(coords, view.get_fractal_power(), max_size,
                       view.stop_requested(), view.get_reference_orbit());
}

void fractals::view_animation::look_for_minibrot() {
  const auto coords = view.get_coords();
  double distance;
  std::optional<minibrot> previous;
  {
    std::lock_guard<std::mutex> lock(navigation_mutex);
    distance = navigator.minibrot_distance();
    previous = target_minibrot;
  }
  if (previous ? (coords.radius() / previous->coords.radius()).to_double() >
                     refine_ratio
               : distance == 0)
    return;

  // Don't keep the mutex during this, because it can be slow in deep views
  const auto found =
      find_minibrot_near(coords, previous ? 0.5 : max_minibrot_size,
                         max_minibrot_period);
  if (!found)
    return;

  if (previous) {
    // It could have found another one. If so, try again after the next zoom.
    if (found->period != previous->period)
      return;
  } else {
    if (zooms_until_arrival(coords, *found) > distance)
      return;
  }
  std::lock_guard<std::mutex> lock(navigation_mutex);
  target_minibrot = found;
}

void fractals::view_animation::choose_destination() {
  // Leave some time to spare, because this is only an estimate. The fastest speed
  // is limited by the calculation, and shouldn't only choose trivial places.
  const double available =
      std::max(0.7 * random_step_duration().count(), 0.25);
  const auto &coords = finished->coords;

  if (target_minibrot) {
    const int w = view.calculated_values().width(),
              h = view.calculated_values().height();
    const auto p = coords.map_point(w, h, target_minibrot->coords);
    const bool arrived =
        (coords.radius() / target_minibrot->size).to_double() < arrival_radius;
    // It could be out of view if something else has moved the view
    const bool visible = p.x >= 0 && p.x <= w && p.y >= 0 && p.y <= h;
    const bool late = finished->render_time > max_lateness * available;
    if (!arrived && visible && !late) {
      next_destination = {
          coords, navigator.next_towards(view.calculated_values(), {p.x, p.y})};
      return;
    }
    target_minibrot.reset();
    navigator.restart();
  }

  const auto search_start = std::chrono::steady_clock::now();
  auto distance_at =
      [&](random_navigator::point p) -> std::optional<double> {
    if (std::chrono::steady_clock::now() - search_start >
        search_time * available * 1s)
      return std::nullopt;
    const auto &image = view.calculated_values();
    auto place = coords;
    std::tie(place.x, place.y) =
        coords.map_point(image.width(), image.height(), p.x, p.y);
    place.r = coords.r * 0.25;
    const auto found = find_minibrot_near(place, max_minibrot_size, max_nearby_period);
    if (!found)
      return std::nullopt;
    return zooms_until_arrival(coords, *found);
  };
  next_destination = {coords, navigator.next(view.calculated_values(),
                                             finished->render_time, available,
                                             distance_at)};
}

void fractals::view_animation::continue_navigation() {
  // The animation and the calculation can finish in any order, and we need both
  if (view.is_animating())
    return;
  destination next;
  bool continuing;
  {
    std::lock_guard<std::mutex> lock(navigation_mutex);
    if (!next_destination)
      return;
    next = *std::move(next_destination);
    next_destination.reset();
    continuing = keep_speed;
    keep_speed = true;
  }
  // If the view has moved, then wait for that to be calculated
  if (!next.from.same_view(view.get_coords()))
    return;
  if (!next.point || !view.can_zoom_in()) {
    mode = animation::none;
    return;
  }
  view.animate_steadily(next.point->x, next.point->y, random_step_duration(),
                        continuing);
  stop_at_zoom_limit();
}

void fractals::view_animation::forget_finished_image() {
  std::lock_guard<std::mutex> lock(navigation_mutex);
  finished.reset();
  next_destination.reset();
}

void fractals::view_animation::wake_animation_loop() {
  {
    std::lock_guard<std::mutex> lock(navigation_mutex);
    event = true;
  }
  animation_variable.notify_one();
}

bool fractals::view_animation::fully_calculated() const {
  return view.fully_calculated();
}
