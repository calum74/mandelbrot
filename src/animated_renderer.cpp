#include "animated_renderer.hpp"
#include "calculation_metrics.hpp"
#include "mandelbrot.hpp"
#include "registry.hpp"
#include "shader_parameters.hpp"
#include "view_coords.hpp"
#include "view_parameters.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>

using namespace std::literals::chrono_literals;

void register_fractals(fractals::Registry &r);

fractals::AnimatedRenderer::AnimatedRenderer(fractals::view_listener &listener)
    : listener(listener), colourMap{fractals::make_shader()},
      registry{fractals::make_registry()}, view(*this) {

  register_fractals(*registry);

  view.set_threading(4);

  view.set_fractal(mandelbrot_fractal, true, false);
}

fractals::AnimatedRenderer::~AnimatedRenderer() {}

void fractals::AnimatedRenderer::calculate_async() { view.start_calculating(); }

void fractals::AnimatedRenderer::calculation_finished(
    const calculation_metrics &metrics) {

  // Update the iterations etc.
  if (metrics.discovered_depth > 0 && metrics.discovered_depth > 250) {
    int new_iterations = metrics.discovered_depth * 2;
    // An interrupted calculation can underestimate the depth, so in that case
    // only ever increase the iterations.
    const bool fixed = fixed_iterations_view &&
                       fixed_iterations_view->same_view(view.get_coords());
    if (!fixed && (metrics.fully_evaluated || new_iterations > iterations()))
      view.set_max_iterations(new_iterations);
    std::unique_lock<std::shared_mutex> lock(palette_mutex);
    // The gradient is chosen using the same depths as the colours.
    // Use the whole image, because an interrupted calculation (for example when
    // rotating) might not have reached the deepest pixels. Changing the gradient
    // from a lower depth would change the colours of the pixels above it.
    const int offset = view.get_coords().depth_offset;
    colourMap->maybeUpdateRange(metrics.displayed_min_depth + offset,
                                metrics.displayed_max_depth + offset);
  }

  listener.calculation_finished(metrics);
}

void fractals::AnimatedRenderer::animation_finished(
    const calculation_metrics &) {
}

void fractals::AnimatedRenderer::values_changed() { listener.values_changed(); }

void fractals::AnimatedRenderer::smooth_zoom_to(
    int x, int y, bool lockCenter,
    std::optional<std::chrono::duration<double>> requested_duration) {
}

void fractals::AnimatedRenderer::cancel_animations() {
  view.stop_current_animation_and_set_as_current();
}

void fractals::AnimatedRenderer::set_cursor(int x, int y) {
  move_x = x;
  move_y = y;
  view.mouse_at(x, y);
}

void fractals::AnimatedRenderer::animate_to_here() {
  view.animate_to_current_position();

  // This starts from the initial view, where the gradient of a deep view isn't
  // smooth. The gradient is then adjusted during the animation, unless the user
  // has turned that off to choose their own.
  fractals::shader_parameters params;
  colourMap->getParameters(params);
  if (params.auto_gradient)
    reset_palette();
}

void fractals::AnimatedRenderer::zoom_at_cursor() {
  view.navigate_at_cursor(move_x, move_y);
}

void fractals::AnimatedRenderer::smooth_zoom_in() {
  view.smooth_zoom_at_cursor(move_x, move_y);
}

bool fractals::AnimatedRenderer::zoom_to(const view_coords &from,
                                         const view_coords &center) {
  return view.zoom_to(from, center);
}

void fractals::AnimatedRenderer::set_animation_speed(
    std::chrono::duration<double> speed, bool fixedSpeed) {
  view.wait_for_completion = !fixedSpeed;
  view.animate_step_duration = speed;
}

bool fractals::AnimatedRenderer::is_animating() const {
  return view.is_animating();
}

void fractals::AnimatedRenderer::discovered_depth(
    const calculation_metrics &metrics) {
  view.update_iterations(metrics);

  if (!metrics.last_action_was_a_scroll && metrics.points_calculated > 1000 &&
      metrics.min_depth > 0) {
    std::unique_lock<std::shared_mutex> lock(palette_mutex);
    const int offset = view.get_coords().depth_offset;
    colourMap->maybeUpdateRange(metrics.min_depth + offset,
                                metrics.max_depth + offset);
  }
}

void fractals::AnimatedRenderer::enable_auto_gradient() {
  fractals::shader_parameters params;
  colourMap->getParameters(params);
  params.auto_gradient = true;
  colourMap->setParameters(params);
}

void fractals::AnimatedRenderer::disable_auto_gradient() {
  fractals::shader_parameters params;
  colourMap->getParameters(params);
  params.auto_gradient = false;
  colourMap->setParameters(params);
}

void fractals::AnimatedRenderer::update_iterations(
    const calculation_metrics &metrics) {
  view.update_iterations(metrics);
}

numbers::radius fractals::AnimatedRenderer::radius() const {
  return view.get_coords().radius();
}

int fractals::AnimatedRenderer::iterations() const {
  return view.get_coords().max_iterations;
}

void fractals::AnimatedRenderer::scroll(int x, int y) { view.scroll(x, y); }

void fractals::AnimatedRenderer::resize(int w, int h, double pixel_aspect,
                                        int points) {
  pixels_per_point = std::max(points, 1);
  view.set_size(w, h, pixel_aspect);
}

void fractals::AnimatedRenderer::get_colours(int y, bool shadows,
                                             RGB *row) const {
  auto &values = view.values();
  const int w = values.width(), h = values.height();
  const double pixel_aspect = view.get_coords().pixel_aspect;
  const int depth_offset = view.get_coords().depth_offset;
  // Measure slopes over the same distance on the display
  const int step = pixels_per_point;
  // Whether we can use the difference between pixels if a slope is unknown.
  // Interpolated pixels would give a different slope.
  const bool can_measure = shadows && w > step && h > step && fully_calculated();

  // Locking each pixel separately is slow
  std::shared_lock<std::shared_mutex> lock(palette_mutex);
  const auto &colours = *colourMap;

  for (int x = 0; x < w; ++x) {
    const auto &pixel = values(x, y);
    const double value = pixel.value;
    // 0 means that the point is inside the set
    auto depth = value == 0 ? 0 : value + depth_offset;
    if (std::isnan(value)) {
      row[x] = make_rgb(0, 0, 0); // Not calculated yet
    } else if (shadows && !std::isnan(pixel.dx)) {
      row[x] = colours(depth, pixel.dx * step, pixel.dy * step / pixel_aspect);
    } else if (can_measure) {
      // The slope, using the previous point at the far edges
      double dx = x + step < w ? values(x + step, y).value - value
                               : value - values(x - step, y).value;
      double dy = y + step < h ? values(x, y + step).value - value
                               : value - values(x, y - step).value;
      row[x] = colours(depth, dx, dy / pixel_aspect);
    } else {
      row[x] = colours(depth);
    }
  }
}

void fractals::AnimatedRenderer::recolour_palette() {
  std::unique_lock<std::shared_mutex> lock(palette_mutex);
  colourMap->randomize();
}

void fractals::AnimatedRenderer::reset_palette() {
  std::unique_lock<std::shared_mutex> lock(palette_mutex);
  colourMap->resetGradient();
}

void fractals::AnimatedRenderer::scale_palette() {
  double min, max;
  get_depth_range(min, max);
  std::unique_lock<std::shared_mutex> lock(palette_mutex);
  colourMap->setRange(min, max);
}

void fractals::AnimatedRenderer::enable_shading(bool enabled) {
  std::unique_lock<std::shared_mutex> lock(palette_mutex);
  fractals::shader_parameters params;
  colourMap->getParameters(params);
  params.shading = enabled;
  colourMap->setParameters(params);
}

bool fractals::AnimatedRenderer::shading_enabled() const {
  std::unique_lock<std::shared_mutex> lock(palette_mutex);
  fractals::shader_parameters params;
  colourMap->getParameters(params);
  return params.shading;
}

void fractals::AnimatedRenderer::zoom(double f, int x, int y, bool fix_center) {
  view.zoom(x, y, f);
}

void fractals::AnimatedRenderer::zoom_and_rotate(double ratio, double angle,
                                                 double x, double y) {
  view.zoom_and_rotate(ratio, angle, x, y);
}

void fractals::AnimatedRenderer::increase_iterations() {
  view.increase_iterations();
}

void fractals::AnimatedRenderer::decrease_iterations() {
  view.decrease_iterations();
}

void fractals::AnimatedRenderer::load(const view_parameters &params) {
  colourMap->load(params);
  // Set the fractal

  auto new_fractal = registry->lookup(params.algorithm);

  if (new_fractal) {
    view.set_fractal(*new_fractal, false, false);
  }

  view_coords new_coords = params;
  view.set_coords(new_coords, true);
}

void fractals::AnimatedRenderer::save(view_parameters &params) const {
  view.get_coords().write(params);
  params.algorithm = view.get_fractal_name();
  colourMap->save(params);
}

void fractals::AnimatedRenderer::set_coords(const view_coords &coords) {
  view.set_coords(coords, true);
}

void fractals::AnimatedRenderer::go_to_clone(const view_coords &clone) {
  // Otherwise a few deep points would increase the iterations, and even more so
  // for clones of clones. The clone is shallower so it doesn't need any more.
  auto coords = clone;
  coords.max_iterations = iterations();
  view.set_coords(coords, false); // Stops the calculation
  fixed_iterations_view = coords;
  view.start_calculating();
}

std::string fractals::AnimatedRenderer::fractal_family() const {
  return view.get_fractal_family();
}

std::string fractals::AnimatedRenderer::fractal_name() const {
  return view.get_fractal_name();
}

fractals::view_coords fractals::AnimatedRenderer::initial_coords() const {
  return view.initial_coords();
}

void fractals::AnimatedRenderer::set_fractal(const fractal &f,
                                             bool init_coords) {
  view.set_fractal(f, init_coords, true);
  // Do this after the previous calculation has stopped, because that can change
  // the gradient
  if (init_coords)
    reset_palette();
}

void fractals::AnimatedRenderer::enable_auto_depth(bool enabled) {

  // renderer->enable_auto_depth(enabled);
}

void fractals::AnimatedRenderer::enable_symmetry(bool enabled) {
  view.enable_symmetry(enabled);
  // Copy the coordinates because this stops any animation
  view.set_coords(view_coords{view.get_coords()}, true);
}

void fractals::AnimatedRenderer::enable_orbit_tree(bool enabled) {
  view.enable_orbit_tree(enabled);
  // Copy the coordinates because this stops any animation
  view.set_coords(view_coords{view.get_coords()}, true);
}

void fractals::AnimatedRenderer::set_threading(int n) { view.set_threading(n); }

void fractals::AnimatedRenderer::get_depth_range(double &min,
                                                 double &max) const {
  // Don't use discovered_depth, because until the calculation finishes, it's
  // still the depth of the previous view
  auto &metrics = view.get_metrics();
  min = metrics.min_depth;
  max = metrics.max_depth;
}

void fractals::AnimatedRenderer::calculation_started(numbers::radius r,
                                                     int max_iterations) {
  listener.calculation_started(r, max_iterations);
}

void fractals::AnimatedRenderer::auto_navigate() {
  view.navigate_randomly();
}

bool fractals::AnimatedRenderer::fully_calculated() const { 
  return view.fully_calculated();
}

fractals::calculation_progress fractals::AnimatedRenderer::get_progress() const {
  return view.get_progress();
}
