#include "view.hpp"
#include "calculation_pixmap.hpp"
#include "fractal_calculation.hpp"
#include "percentile.hpp"
#include "rotational_center.hpp"
#include "view_listener.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

using namespace std::literals::chrono_literals;

fractals::view::view() : listener{}, animating(false) {
  calculation_threads = 4;
}

fractals::view::~view() {
  stop_calculating();
  stop_animating();
}

void fractals::view::set_listener(view_listener *l) { listener = l; }

void fractals::view::stop_calculating() {
  if (calculation_future.valid()) {
    stop_calculation = true;
    calculation_future.wait();
    stop_calculation = false;
  }
}

struct fractals::view::my_calculation_pixmap
    : public fractals::calculation_pixmap {
  fractals::view &view;

  my_calculation_pixmap(fractals::view &v,
                        std::optional<pixel_symmetry> symmetry)
      : fractals::calculation_pixmap(v.current_calculation_values, 16,
                                     *v.calculation, std::move(symmetry)),
        view(v) {}

  void calculate_point(int x, int y, int stride) override {
    calculation_pixmap::calculate_point(x, y, stride);
    ++view.points_completed;
  }

  void layer_complete2(int stride) override {
    view.complete_layer(min_depth, max_depth, points_calculated, stride);
  }

  // When to display the next tiles
  using clock = std::chrono::steady_clock;
  static constexpr clock::duration update_interval = 50ms;
  std::atomic<clock::rep> next_update =
      (clock::now() + update_interval).time_since_epoch().count();

  void tile_complete(int points) override {
    view.points_completed += points;
    // Copying the image is slow, so don't do this for every tile
    const auto now = clock::now().time_since_epoch();
    auto next = next_update.load();
    if (now.count() >= next && !view.stop_calculation &&
        next_update.compare_exchange_strong(
            next, std::numeric_limits<clock::rep>::max())) {
      // Any stride except 1 means that this is incomplete
      layer_complete2(2);
      next_update = (clock::now() + update_interval).time_since_epoch().count();
    }
  }
};

void fractals::view::start_calculating() {
  if (!valid())
    return;
  stop_calculating();

  if (!keep_values) {
    kept_iterations = calculation_coords.max_iterations;
    kept_zoom = 1;
  }
  const bool kept_values = keep_values;
  keep_values = false;

  points_completed = 0;
  points_total = std::uint64_t(width()) * height();
  points_start_time = 0;
  calculating = true;
  if (!animating)
    displayed_ln_r = calculation_coords.radius().ln_r();

  calculation_future = std::async([&, kept_values] {
    auto start_time = std::chrono::system_clock::now();
    {
      std::unique_lock<std::mutex> m(mutex);
      metrics.radius = calculation_coords.radius();
      calculation_completed = false;
      listener->calculation_started(metrics.radius,
                                    calculation_coords.max_iterations);
    }

    my_calculation_pixmap pm(*this, create_calculation());
    points_start_time =
        std::chrono::steady_clock::now().time_since_epoch().count();
    if (!orbit_tree_enabled ||
        !pm.calculate_tiles(calculation_threads, stop_calculation))
      pm.calculate(calculation_threads, stop_calculation);
    calculating = false;

    metrics.fully_evaluated = calculation_completed;
    metrics.points_copied = pm.points_copied;

    std::chrono::duration<double> duration =
        std::chrono::system_clock::now() - start_time;

    metrics.seconds_per_point = duration.count() / metrics.points_calculated;
    metrics.render_time_seconds = duration.count();
    {
      // If we were interrupted, the last layer is incomplete, or there could be
      // no complete layers at all. Use the depths of whatever was calculated,
      // and don't report the depth of a previous calculation.
      std::unique_lock<std::mutex> m(mutex);
      if (pm.max_depth > 0) {
        progress_min_depth = metrics.min_depth = pm.min_depth;
        progress_max_depth = metrics.max_depth = pm.max_depth;
      }
      metrics.discovered_depth = pm.max_depth;
    }
    measure_depths(current_calculation_values, metrics);
    // Zooming interpolates between the inside of the set and its surroundings,
    // which gives depths that are too low. So only use the minimum of the whole
    // image when its pixels were kept.
    if (pm.min_depth > 0 && !kept_values)
      metrics.displayed_min_depth = pm.min_depth;
    listener->calculation_finished(metrics);

    // If we are in quality animation, we can now kick off the next animation
    if (wait_for_calculation_to_complete && paused_waiting_for_calculation) {
      listener->animation_finished(metrics);
    }
  });
}

std::optional<fractals::pixel_symmetry> fractals::view::create_calculation() {
  // The symmetry is worth finding if it saves at least this much
  constexpr double min_saving = 0.05;
  // Don't look for a better center if the previous one saves this much
  constexpr double good_saving = 0.25;
  // How long to wait for the center after everything else is ready, relative to
  // the expected time to calculate the image
  constexpr double max_wait = 0.01;

  const int w = width(), h = height(), power = fractal->power();
  // This can be updated by the listener
  const auto coords = calculation_coords;

  // If we are keeping any values, then we need to use the same grid
  std::optional<pixel_symmetry::grid_shift> shift;
  const auto missing_points = std::count_if(
      current_calculation_values.begin(), current_calculation_values.end(),
      [](auto &p) { return p.error != 0; });
  if (missing_points < current_calculation_values.size())
    shift = grid_shift;

  const bool enabled = symmetry_enabled && pixel_symmetry::possible(power);

  std::optional<mapped_point> previous;
  if (enabled && symmetry_center) {
    previous = coords.map_point(w, h, *symmetry_center);
    if (!(previous->x >= 0 && previous->x < w && previous->y >= 0 &&
          previous->y < h))
      previous.reset();
  }

  // Look for the center at the same time as calculating the reference orbit
  std::atomic<bool> stop_search = false;
  std::future<std::optional<view_coords>> search;
  auto start_search = [&] {
    search = std::async(std::launch::async, [&] {
      return find_rotational_center(coords, power, stop_search);
    });
  };
  if (enabled && !previous)
    start_search();

  calculation = fractal->create(coords, w, h, stop_calculation);

  std::optional<pixel_symmetry> result;
  double saving = min_saving;
  auto try_center = [&](const mapped_point &center) {
    auto symmetry = pixel_symmetry::find(
        *calculation, w, h, center.x, center.y, power, coords.pixel_aspect,
        shift, calculation_threads, stop_calculation);
    if (!symmetry || symmetry->saving() < saving)
      return false;
    saving = symmetry->saving();
    result = std::move(symmetry);
    return true;
  };

  if (previous && !stop_calculation) {
    try_center(*previous);
    if (!result || saving < good_saving)
      start_search();
  }

  if (search.valid()) {
    auto start = std::chrono::steady_clock::now();
    auto deadline = start;
    if (search.wait_for(0ms) != std::future_status::ready) {
      // Calculate a few points to estimate how long the image will take
      constexpr int samples = 6;
      for (int j = 0; j < samples; ++j)
        for (int i = 0; i < samples && !stop_calculation; ++i)
          calculation->calculate((2 * i + 1) * w / (2 * samples),
                                 (2 * j + 1) * h / (2 * samples));
      auto now = std::chrono::steady_clock::now();
      deadline =
          now + std::chrono::duration_cast<std::chrono::nanoseconds>(
                    (now - start) * (max_wait * missing_points /
                                     (samples * samples * calculation_threads)));
    }
    while (!stop_calculation && std::chrono::steady_clock::now() < deadline &&
           search.wait_for(1ms) != std::future_status::ready)
      ;
    stop_search = true;
    if (auto center = search.get(); center && !stop_calculation)
      if (try_center(coords.map_point(w, h, *center)))
        symmetry_center = center;
  }

  auto new_shift = result  ? result->shift()
                   : shift ? *shift
                           : pixel_symmetry::grid_shift{};
  calculation->set_grid_shift(new_shift.x, new_shift.y);

  // The old pixels are displayed until they are recalculated, so move them to
  // the new grid. Otherwise they drift with each zoom.
  if (new_shift.x != grid_shift.x || new_shift.y != grid_shift.y) {
    auto old_values = current_calculation_values;
    interpolate_values(old_values, current_calculation_values,
                       new_shift.x - grid_shift.x, new_shift.y - grid_shift.y,
                       1.0);
  }
  {
    std::unique_lock<std::mutex> lock(mutex);
    grid_shift = new_shift;
  }
  return result;
}

void fractals::view::stop_animating() {
  if (animation_future.valid()) {
    stop_animation = true;
    animation_condition.notify_one();
    animation_future.wait();
    stop_animation = false;
  }
  animating = false;
}

void fractals::view::animation_thread() {
  while (!stop_animation) {
    std::unique_lock<std::mutex> lock(mutex);
    auto e = animation_condition.wait_for(lock, 10ms);

    if (e == std::cv_status::timeout && !stop_animation) {
      std::chrono::duration<double> duration =
          std::chrono::system_clock::now() - animation_start;

      double time_ratio = duration.count() / animation_duration.count();

      if (time_ratio >= 1) {
        time_ratio = 1;
        stop_animation = true;
        animating = false;
      }
      rendered_zoom_ratio = std::pow(current_step_ratio, time_ratio);
      displayed_ln_r = animation_start_ln_r + std::log(rendered_zoom_ratio);

      bool still_animating =
          time_ratio < 1 ||
          (wait_for_calculation_to_complete && !calculation_completed);

      if (!still_animating && calculation_completed) {
        values = current_calculation_values;
        displayed_values_are_fully_evaluated =
            previous_values_are_fully_evaluated = true;
      } else {
        // This includes the end of the animation if the calculation is still
        // running. The next animation starts from these values, so if they were
        // left at an earlier frame then the error would double with each zoom.
        //
        // The new pixels can be shifted by a different amount, so move there
        // gradually to avoid a jump at the end.
        double progress =
            (1.0 - rendered_zoom_ratio) / (1.0 - current_step_ratio);
        double shift_x =
            current_step_ratio * grid_shift.x - previous_grid_shift.x;
        double shift_y =
            current_step_ratio * grid_shift.y - previous_grid_shift.y;
        map_values(previous_calculation_values, values,
                   zoom_x * (1.0 - rendered_zoom_ratio) + progress * shift_x,
                   zoom_y * (1.0 - rendered_zoom_ratio) + progress * shift_y,
                   rendered_zoom_ratio);
        displayed_values_are_fully_evaluated =
            previous_values_are_fully_evaluated;
      }

      // Except in quality mode. If the calculation is still running, then it
      // updates the image later.
      if (!still_animating)
        listener->animation_finished(metrics); // Maybe start another animation
      listener->values_changed();

      paused_waiting_for_calculation = time_ratio >= 1 &&
                                       !calculation_completed &&
                                       wait_for_calculation_to_complete;
    }
  }
}

void fractals::view::complete_layer(double min_depth, double max_depth,
                                    std::uint64_t points_calculated,
                                    int stride) {
  std::unique_lock<std::mutex> lock(mutex);

  if (stride == 1) {
    calculation_completed = true;
  }

  metrics.fully_evaluated = stride == 1;
  metrics.points_calculated = points_calculated;
  metrics.min_depth = min_depth;
  metrics.max_depth = max_depth;
  progress_min_depth = min_depth;
  progress_max_depth = max_depth;

  if (!animating) {
    // We are rendering directly to the output
    // Copy the pixels to the output, update the metrics and notify the
    // listener.

    values = current_calculation_values;
    listener->values_changed();
  }
}

constexpr fractals::error_value<double> missing_value{
    std::numeric_limits<double>::quiet_NaN(), 127};

void fractals::view::set_size(int w, int h, double pixel_aspect) {
  stop_animating();
  stop_calculating();
  end_gesture();

  calculation_coords.pixel_aspect = pixel_aspect;

  // TODO: Recalculate aspect ratio and coords

  // TODO: Remap the viewport smoothly
  values = view_pixmap(w, h, missing_value);
  previous_calculation_values = view_pixmap(w, h, missing_value);
  current_calculation_values = view_pixmap(w, h, missing_value);
  displayed_values_are_fully_evaluated = false;
  previous_values_are_fully_evaluated = false;
}

void fractals::view::set_threading(int n) {
  calculation_threads = n > 0 ? n : std::thread::hardware_concurrency();
}

void fractals::view::enable_symmetry(bool enabled) {
  symmetry_enabled = enabled;
}

void fractals::view::enable_orbit_tree(bool enabled) {
  orbit_tree_enabled = enabled;
}

void fractals::view::set_fractal(const fractals::fractal &f, bool init_coords,
                                 bool recalculate) {
  if (!init_coords && f.name() == get_fractal_name())
    return;

  // The current calculation is still using the old fractal
  stop_animating();
  stop_calculating();
  end_gesture();

  fractal = f.create();
  symmetry_center.reset();
  if (init_coords)
    set_coords(fractal->initial_coords(), recalculate);
  else if (recalculate)
    start_calculating();
}

void fractals::view::set_coords(const view_coords &vc, bool recalculate) {
  stop_animating();
  stop_calculating();
  end_gesture();

  auto pixel_aspect = calculation_coords.pixel_aspect;
  calculation_coords = vc;
  calculation_coords.limit_radius();
  calculation_coords.pixel_aspect = pixel_aspect;
  previous_values_are_fully_evaluated = false;
  displayed_values_are_fully_evaluated = false;
  invalidate_values(current_calculation_values);
  if (recalculate)
    start_calculating();
}

double fractals::view::limit_zoom(double ratio) const {
  static const numbers::radius min_radius =
      numbers::number_cast<numbers::radius>(view_coords::min_radius());
  const double min_ratio =
      (min_radius / calculation_coords.radius()).to_double();
  if (ratio >= min_ratio)
    return ratio;
  // Ignore rounding errors once we have reached the limit
  return min_ratio > 1 - 1e-6 ? 1 : min_ratio;
}

bool fractals::view::can_zoom_in() const { return limit_zoom(0.5) < 1; }

bool fractals::view::valid() const {
  return fractal && listener && calculation_threads > 0 &&
         current_calculation_values.width() > 0 &&
         current_calculation_values.height() > 0;
}

void fractals::view::animate_to(double x, double y,
                                std::chrono::duration<double> duration,
                                bool wait, const view_coords &new_coords,
                                double ratio, int min_iterations) {

  previous_values_are_fully_evaluated =
      metrics.fully_evaluated || calculation_completed;

  stop_calculating();
  stop_animating();
  end_gesture();

  previous_calculation_values = current_calculation_values;
  // The new grid isn't known yet
  previous_grid_shift = grid_shift;
  grid_shift = {};

  animating = true;
  rendered_zoom_ratio = 1;
  animation_start = std::chrono::system_clock::now();
  animation_duration = duration;
  calculation_completed = false;
  wait_for_calculation_to_complete = wait;
  zoom_x = x;
  zoom_y = y;

  // Where to calculate
  current_step_ratio = ratio;
  double r = ratio;
  animation_start_ln_r = calculation_coords.radius().ln_r();
  displayed_ln_r = animation_start_ln_r;

  // Do this after stop_calculating(), because the listener can change
  // max_iterations when a calculation finishes.
  int max_iterations = calculation_coords.max_iterations;
  auto pixel_aspect = calculation_coords.pixel_aspect;
  calculation_coords = new_coords;
  calculation_coords.limit_radius();
  calculation_coords.max_iterations = max_iterations;
  calculation_coords.pixel_aspect = pixel_aspect;
  if (calculation_coords.max_iterations < min_iterations)
    calculation_coords.max_iterations = min_iterations;

  // Seed the current calculation values so that if we abort, we already have
  // some data there already
  map_values(values, current_calculation_values,
             x * (1 - r) - previous_grid_shift.x,
             y * (1 - r) - previous_grid_shift.y, r);

  // Start the animation thread
  stop_animation = false;
  animation_future = std::async([&]() { animation_thread(); });

  // Start the calculation thread
  start_calculating();
}

void fractals::view::animate_to(int x, int y,
                                std::chrono::duration<double> duration,
                                bool wait) {
  if (!can_zoom_in())
    return;
  const double ratio = limit_zoom(0.5);
  animate_to(x, y, duration, wait,
             calculation_coords.zoom(ratio, width(), height(), x, y), ratio);
}

void fractals::view::animate_to(const view_coords &target,
                                std::chrono::duration<double> duration,
                                bool wait) {
  auto new_coords = target;
  new_coords.limit_radius();
  double ratio = (new_coords.radius() / calculation_coords.radius()).to_double();

  // There is nothing to animate if we can't zoom, so go straight there
  if (std::abs(1 - ratio) < 1e-6) {
    stop_calculating(); // The listener can change max_iterations
    new_coords.max_iterations = calculation_coords.max_iterations;
    set_coords(new_coords, true);
    return;
  }

  // Find the point (x,y) that stays in the same place during the zoom, given
  // that the center of the new view is currently displayed at (p.x,p.y). This
  // point can be outside of the view.
  auto p = calculation_coords.map_point(width(), height(), new_coords);
  double x = (p.x - ratio * width() / 2) / (1 - ratio);
  double y = (p.y - ratio * height() / 2) / (1 - ratio);

  // Don't round this to a pixel, because the error doubles with each zoom until
  // the pixels are recalculated.
  animate_to(x, y, duration, wait, new_coords, ratio);
}

void fractals::view::animate_to_center(std::chrono::duration<double> duration,
                                       bool wait, double ratio,
                                       int min_iterations) {
  if (ratio < 1) {
    if (!can_zoom_in())
      return;
    ratio = limit_zoom(ratio);
  }
  animate_to(width() / 2.0, height() / 2.0, duration, wait,
             calculation_coords.zoom(ratio), ratio, min_iterations);
}

void fractals::view::zoom(int x, int y, double r) {
  if (r == 1.0)
    return;
  if (r > 2)
    r = 2;
  if (r < 0.5)
    r = 0.5;
  r = limit_zoom(r);
  if (r == 1.0)
    return;

  freeze_current_view();
  end_gesture();

  calculation_coords = calculation_coords.zoom(r, width(), height(), x, y);
  calculation_coords.limit_radius();

  map_values(values, current_calculation_values, x * (1 - r) - grid_shift.x,
             y * (1 - r) - grid_shift.y, r);
  grid_shift = {};
  values = current_calculation_values;
  listener->values_changed();
  start_calculating();
}

void fractals::view::end_gesture() {
  if (gesture_values.size() > 0)
    gesture_values = {};
}

void fractals::view::zoom_and_rotate(double ratio, double angle, double x,
                                     double y) {
  if (!valid() || !(ratio > 0))
    return;
  ratio = limit_zoom(ratio);
  if (ratio == 1 && angle == 0)
    return;

  freeze_current_view();

  const pixel_transform to_pixels{1, 0, 0, 1, -grid_shift.x, -grid_shift.y};
  if (calculation_completed || gesture_values.size() == 0) {
    gesture_values = current_calculation_values;
    gesture_transform = to_pixels;
  }

  const auto step = pixel_transform::zoom_and_rotate(
      ratio, angle, x, y, calculation_coords.pixel_aspect);
  gesture_transform = gesture_transform.after(step);
  calculation_coords = calculation_coords.zoom_and_rotate(
      ratio, angle, width(), height(), x, y);
  calculation_coords.limit_radius();

  // Points that seemed to be in the set could escape if there are more
  // iterations, and zooming in can reveal details that were between them.
  kept_zoom *= ratio;
  const bool keep_inside =
      kept_zoom > 0.8 &&
      calculation_coords.max_iterations <= 1.25 * kept_iterations;

  // Previous_calculation_values is only needed by animations
  std::swap(previous_calculation_values, current_calculation_values);
  int kept = transform_values(
      {gesture_values, gesture_transform},
      {previous_calculation_values, to_pixels.after(step)},
      current_calculation_values, keep_inside,
      calculation_threads);

  // Keeping any pixels fixes the grid, which prevents most symmetries from being
  // used. So it isn't worth it for just a few.
  if (kept < 0.1 * current_calculation_values.size()) {
    for (auto &p : current_calculation_values)
      p.error = std::max(p.error, 1);
    kept = 0;
  }
  keep_values = kept > 0;

  grid_shift = {};
  calculation_completed = false;
  values = current_calculation_values;
  listener->values_changed();
  start_calculating();
}

void fractals::view::scroll(int dx, int dy) {

  if (dx == 0 && dy == 0)
    return;

  freeze_current_view();

  calculation_coords = calculation_coords.scroll(width(), height(), dx, dy);
  gesture_transform =
      gesture_transform.after({1, 0, 0, 1, double(dx), double(dy)});
  keep_values = true;

  // Scroll the pixels
  // In theory, we can move these within the same buffer
  // But this is lazier and we'll copy the buffer instead :-/

  previous_calculation_values = current_calculation_values;
  map_pixmap(
      previous_calculation_values, current_calculation_values, dx, dy, 1.0,
      [](auto c) { return c; }, missing_value);
  values = current_calculation_values;
  listener->values_changed();
  start_calculating();
}

void fractals::view::freeze_current_view() {
  // Stop everything and copy whatever we have into the current calculation
  stop_calculating();
  stop_animating();

  if (animating) {
    current_calculation_values = values;
    // TODO: Also remap the current coords.
  }
}

bool fractals::view::get_auto_zoom(int &, int &) {
  // TODO
  return false;
}

void fractals::view::update_iterations(const calculation_metrics &) {
  // TODO
}

void fractals::view::decrease_iterations() {
  // TODO
}

void fractals::view::increase_iterations() {
  // TODO
}

void fractals::view::stop_current_animation_and_set_as_current() {
  stop_calculating();
  stop_animating();
  end_gesture();

  // TODO: Update coords and copy.

  calculation_coords =
      calculation_coords.zoom((1.0 / current_step_ratio) * rendered_zoom_ratio,
                              width(), height(), zoom_x, zoom_y);
  calculation_coords.limit_radius();
  current_calculation_values = values;
  if (rendered_zoom_ratio == 1.0)
    grid_shift = previous_grid_shift; // The animation didn't start
  start_calculating();
}

const fractals::view_coords &fractals::view::get_coords() const {
  return calculation_coords;
}

const fractals::calculation_metrics &fractals::view::get_metrics() const {
  return metrics;
}

fractals::calculation_progress fractals::view::get_progress() const {
  calculation_progress result;
  // Read this first, so that once it's false, the radius is final
  result.animating = animating;
  result.calculating = calculating;
  result.points_completed = points_completed;
  result.points_total = points_total;
  if (auto start = points_start_time.load()) {
    using clock = std::chrono::steady_clock;
    result.elapsed_seconds =
        std::chrono::duration<double>(clock::now().time_since_epoch() -
                                      clock::duration(start))
            .count();
  }
  result.min_depth = progress_min_depth;
  result.max_depth = progress_max_depth;
  result.radius = {displayed_ln_r, numbers::radius::from_ln{}};
  return result;
}

fractals::view_coords fractals::view::initial_coords() const {
  return fractal->initial_coords();
}

int fractals::view::get_fractal_power() const { return fractal->power(); }

std::string fractals::view::get_fractal_name() const { return fractal->name(); }

std::string fractals::view::get_fractal_family() const {
  return fractal->family();
}

void fractals::view::set_max_iterations(int max) {
  calculation_coords.max_iterations = max;
}

void fractals::measure_depths(const view_pixmap &values,
                              calculation_metrics &metrics) {
  // Find the depths.
  std::vector<int> coloured_pixels;
  coloured_pixels.reserve(values.size());
  double min_depth = 0, max_depth = 0;
  for (int i = 0; i < values.size(); ++i) {
    // Excludes pixels that are missing (NaN) or from an unrelated view
    if (values[i].value > 0 && values[i].error < missing_value.error) {
      if (min_depth == 0 || values[i].value < min_depth)
        min_depth = values[i].value;
      max_depth = std::max(max_depth, values[i].value);
    }
    if (values[i].error == 0 && values[i].value > 0)
      coloured_pixels.push_back(i);
  }

  metrics.displayed_min_depth = min_depth;
  metrics.displayed_max_depth = max_depth;
  metrics.non_black_points = coloured_pixels.size();

  if (coloured_pixels.size() > 100) {
    // ?? Why are we doing this? Can't we just take the top pixel and be done
    // with it?
    auto cmp = [&](int a, int b) { return values[a].value < values[b].value; };
    auto p999 = *top_percentile(coloured_pixels.begin(), coloured_pixels.end(),
                                0.999, cmp);
    auto p9999 = *top_percentile(coloured_pixels.begin(), coloured_pixels.end(),
                                 0.9999, cmp);
    metrics.p999 = values[p999].value;
    metrics.p9999 = values[p9999].value;
    metrics.p9999_x = p9999 % values.width();
    metrics.p9999_y = p9999 / values.width();
  }
}

bool fractals::view::is_animating() const { return animating; }

bool fractals::view::fully_calculated() const {
  return !animating ? (calculation_completed || metrics.fully_evaluated ||
                       previous_values_are_fully_evaluated)
                    : displayed_values_are_fully_evaluated;
}
