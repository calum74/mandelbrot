#pragma once
#include "shader.hpp"
#include "registry.hpp"
#include "view_listener.hpp"
#include "view_animation.hpp"
#include "fractal_calculation.hpp"

#include <mutex>
#include <optional>
#include <shared_mutex>

namespace fractals {

/*
  Everything needed to display a fractal except for the user interface: the view,
  its colours and the list of fractals.

  `listener2` is called on any thread. All other functions should be called from
  one thread.
*/
class AnimatedRenderer : view_listener {
public:
  AnimatedRenderer(fractals::view_listener &listener2);
  ~AnimatedRenderer();

  void smooth_zoom_to(int x, int y, bool lockCenter, std::optional<std::chrono::duration<double>> duration);

  void calculate_async();

  void cancel_animations();

  void set_cursor(int move_x, int move_y);
  void auto_navigate();
  void animate_to_here();
  void zoom_at_cursor();
  void smooth_zoom_in();
  bool zoom_to(const view_coords &from, const view_coords &center);
  void discovered_depth(const calculation_metrics &metrics);

  // fixedSpeed means that we don't wait for rendering to complete
  void set_animation_speed(std::chrono::duration<double> speed,
                           bool fixedSpeed);

  bool is_animating() const;

  void enable_auto_gradient();
  void disable_auto_gradient();

  numbers::radius radius() const;
  int iterations() const;
  void scroll(int x, int y);

  // `pixels_per_point` is the resolution of the image relative to its size on the
  // display. This makes shadows look the same at any resolution.
  void resize(int w, int h, double pixel_aspect = 1.0,
              int pixels_per_point = 1);

  // Gets the colours of a row of pixels. `row` has one element per column.
  // `shadows` can be true at any time, but fractals that don't calculate slopes
  // only have shadows once the calculation has finished. Different rows can be
  // drawn on different threads at the same time, as long as nothing else is
  // called until they have finished.
  void get_colours(int y, bool shadows, RGB *row) const;

  // Changes to the colours. The display needs to be redrawn afterwards.
  void recolour_palette();
  void reset_palette();
  void scale_palette(); // Adjusts the palette to the depths in the current image
  void enable_shading(bool enabled);
  bool shading_enabled() const;
  void zoom(double f, int x, int y, bool fix_center);

  // Zooms and rotates (clockwise, in radians) around a point, for gestures
  void zoom_and_rotate(double ratio, double angle, double x, double y);
  void update_iterations(const calculation_metrics &);
  void increase_iterations();
  void decrease_iterations();
  void load(const view_parameters &params);
  void save(view_parameters &params) const;
  void set_coords(const view_coords&);

  // Goes to a clone of the current view, see find_shallow_clone(). This keeps
  // the current maximum iterations, until the view changes.
  void go_to_clone(const view_coords &);
  std::string fractal_family() const;
  std::string fractal_name() const;
  view_coords initial_coords() const;
  // reset_coords goes to the initial view, and also resets the gradient
  void set_fractal(const fractal&, bool reset_coords);
  void values_changed() override;
  void enable_auto_depth(bool enabled);
  void set_threading(int);

  // Whether to copy pixels in symmetrical views. Recalculates the image.
  void enable_symmetry(bool enabled);

  // Experimental: whether to use an orbit tree, which is usually faster, but the
  // image appears in tiles. Recalculates the image.
  void enable_orbit_tree(bool enabled);
  void get_depth_range(double &min, double &max) const;
  bool fully_calculated() const;
  calculation_progress get_progress() const;

public: // !! Ideally private
  std::unique_ptr<fractals::Registry> registry;
  std::unique_ptr<fractals::shader> colourMap;

private:

  void calculation_started(numbers::radius r, int max_iterations) override;
  void calculation_finished(const calculation_metrics &) override;
  void animation_finished(const calculation_metrics &) override;

  fractals::view_listener &listener;

  // The palette is updated by the calculation as well as by the user interface.
  // Shared by the threads that are drawing.
  mutable std::shared_mutex palette_mutex;
  int move_x = 0, move_y = 0;
  int pixels_per_point = 1;

  // Don't adjust the maximum iterations of this view. Read by the calculation,
  // so must only be changed when that has stopped.
  std::optional<view_coords> fixed_iterations_view;

  public:
  fractals::view_animation view;
};
} // namespace fractals
