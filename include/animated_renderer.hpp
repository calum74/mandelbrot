/*
  The main class for applications: displays a fractal that can be navigated,
  coloured and animated, see AnimatedRenderer. doc/architecture.md describes how
  the library fits together.
*/

#pragma once
#include "shader.hpp"
#include "registry.hpp"
#include "view_listener.hpp"
#include "view_animation.hpp"
#include "fractal_calculation.hpp"

#include <atomic>
#include <mutex>
#include <optional>
#include <shared_mutex>

namespace fractals {

/*
  Everything needed to display a fractal except for the user interface: the view,
  its colours and the list of fractals.

  To use this, create a listener, then call resize(), set_fractal(), and
  calculate_async(). Whenever the listener gets values_changed(), draw the image
  using get_colours().

  `listener` is called on other threads, so usually needs to send a message to the
  thread of the user interface. It must outlive this object. All other functions
  should be called from one thread.
*/
class AnimatedRenderer : view_listener {
public:
  explicit AnimatedRenderer(fractals::view_listener &listener);
  ~AnimatedRenderer();

  // Starts calculating the current view in the background
  void calculate_async();

  // Stops at the image that's currently displayed, and calculates it
  void cancel_animations();

  // Tells us the position of the mouse in pixels, which is used by
  // zoom_at_cursor() and smooth_zoom_in()
  void set_cursor(int move_x, int move_y);

  // Keeps zooming in on interesting places that are chosen automatically, or stops if
  // it's already moving. This is slower than set_animation_speed(), and slows down
  // further if the images aren't ready.
  void auto_navigate();

  // Zooms from the initial view to the current one
  void animate_to_here();

  // Keeps zooming in towards the cursor, or stops if it's already moving
  void zoom_at_cursor();

  // Zooms in x2 at the cursor
  void smooth_zoom_in();

  // Moves to `center` and zooms in x2. `from` is the view that `center` was
  // calculated for. Does nothing and returns false if the view has since moved.
  bool zoom_to(const view_coords &from, const view_coords &center);

  // `speed` is how long it takes to zoom in x2. `fixedSpeed` means that we don't
  // wait for images to be finished.
  void set_animation_speed(std::chrono::duration<double> speed,
                           bool fixedSpeed);

  bool is_animating() const;

  // Whether the gradient of the colours is adjusted for the depths of each image
  void enable_auto_gradient();
  void disable_auto_gradient();

  numbers::radius radius() const;
  int iterations() const; // The maximum iterations

  // Scrolls by a number of pixels, straight away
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
  void recolour_palette(); // Chooses different colours
  void reset_palette();    // Restores the default gradient
  void scale_palette(); // Adjusts the palette to the depths in the current image
  void enable_shading(bool enabled);
  bool shading_enabled() const;

  // Zooms straight away, where `f` is the new radius divided by the old one. The
  // point (x,y) stays in the same place. `fix_center` is ignored.
  void zoom(double f, int x, int y, bool fix_center);

  // Zooms and rotates (clockwise, in radians) around a point, for gestures
  void zoom_and_rotate(double ratio, double angle, double x, double y);

  // Doubles or halves the maximum iterations. Automatic depth doesn't change them
  // again until the view changes. Call calculate_async() afterwards.
  void increase_iterations();
  void decrease_iterations();

  // Goes to a bookmark, including its colours and its fractal
  void load(const view_parameters &params);
  void save(view_parameters &params) const;
  void set_coords(const view_coords&);

  // Goes to a clone of the current view, see find_shallow_clone(). This keeps
  // the current maximum iterations, until the view changes.
  void go_to_clone(const view_coords &);
  std::string fractal_family() const;
  std::string fractal_name() const;
  view_coords initial_coords() const;

  // `reset_coords` goes to the initial view, and also resets the gradient
  void set_fractal(const fractal&, bool reset_coords);

  // Whether to choose the maximum iterations from the depths in the image, each
  // time that a calculation finishes. On by default.
  void enable_auto_depth(bool enabled);

  // The number of threads that calculate the image, or 0 to use all of the cores
  void set_threading(int);

  // Whether to use an orbit tree, which is usually much faster, but the image
  // appears in tiles. On by default. Recalculates the image.
  void enable_orbit_tree(bool enabled);

  // The range of depths in the last image
  void get_depth_range(double &min, double &max) const;

  // Whether the image on display is finished
  bool fully_calculated() const;
  calculation_progress get_progress() const;

  // Used directly by applications, for listing the fractals and for editing the
  // colours. Don't change the colours during a calculation if automatic gradient
  // is on, because the calculation updates them.
  std::unique_ptr<fractals::Registry> registry;
  std::unique_ptr<fractals::shader> colourMap;

private:
  void values_changed() override;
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
  void set_fixed_iterations(view_coords coords, int max_iterations);

  std::atomic<bool> auto_depth = true;

public:
  // For anything that isn't available above. Declared last so that its threads
  // stop before the rest is destroyed.
  fractals::view_animation view;
};
} // namespace fractals
