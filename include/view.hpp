// Displays a fractal: calculates images in the background, and animates them.

#pragma once
#include "calculation_metrics.hpp"
#include "calculation_progress.hpp"
#include "fractal.hpp"
#include "fractal_calculation.hpp"
#include "pixmap.hpp"
#include "numbers/radius.hpp"
#include "view_coords.hpp"
#include "view_pixmap.hpp"
#include <atomic>
#include <future>
#include <chrono>

namespace fractals {
class view_listener;

/*
  An image of a fractal, that's calculated in the background.

  Zooming displays an animation of the previous image at the same time as
  calculating the next one. Whatever is already known is reused, so scrolling only
  calculates the new pixels.

  The listener is called from other threads, but all other functions should be
  called from one thread unless they say otherwise. See view_animation for
  combining animations, and doc/architecture.md for how this uses threads.
*/
class view {
public:
  view();
  ~view();

  // The image to display. This changes at any time during a calculation or an
  // animation, so can contain a mixture of old and new pixels.
  view_pixmap values;

  // `pixel_aspect` is the height of a pixel divided by its width
  void set_size(int w, int h, double pixel_aspect = 1.0);

  // `init_coords` goes to the initial view. `recalculate` starts calculating.
  void set_fractal(const fractal &new_fractal, bool init_coords, bool recalculate);

  // Must be called before anything else
  void set_listener(view_listener *);

  // Goes straight to another view. Every pixel is calculated again, but the old
  // image stays on display until then.
  void set_coords(const view_coords &new_coords, bool recalculate);
  void set_threading(int threads); // 0 for hardware

  // Whether to calculate tiles using an orbit tree, if the fractal supports
  // this. The image then appears in tiles instead of getting gradually sharper.
  // On by default. Takes effect on the next calculation.
  void enable_orbit_tree(bool enabled);

  // Whether we are above view_coords::min_radius(). All of the functions below
  // stop zooming in at this radius, and do nothing if we are already there.
  bool can_zoom_in() const;

  // Performs a smooth zoom x2 to the specified point.
  // If `wait_for_completion`, then the animation doesn't finish until the next image
  // has been calculated.
  void animate_to(int x, int y, std::chrono::duration<double> duration,
                  bool wait_for_completion);

  // Zooms in on the center. `ratio` is the new radius divided by the old one.
  // `min_iterations` is a lower bound on the iterations for the new position,
  // for when the iterations found so far could be too low.
  void animate_to_center(std::chrono::duration<double> duration,
                         bool wait_for_completion, double ratio,
                         int min_iterations = 0);

  // Performs a smooth zoom to the given coordinates, which must have a smaller
  // radius than the current view. Goes straight there if we can't zoom in.
  void animate_to(const view_coords &new_coords,
                  std::chrono::duration<double> duration,
                  bool wait_for_completion);

  // Performs a smooth zoom x2 around (x,y), which doesn't finish until the next
  // image has been calculated. If that's slow then the zoom slows down gradually,
  // rather than stopping at the end. `duration` is the shortest time.
  // `keep_speed` carries on at the speed of the last one, otherwise this starts
  // slowly.
  void animate_steadily(double x, double y,
                        std::chrono::duration<double> duration, bool keep_speed);

  // Performs an instant zoom in or out around the given point. `ratio` is the new
  // radius divided by the old one, and is limited to between 0.5 and 2.
  // Cancels any animations in progress
  void zoom(int x, int y, double ratio);

  // Performs an instant zoom and rotation around the given point, see
  // view_coords::zoom_and_rotate(). This is suitable for gestures, because the
  // image stays sharp after lots of small steps.
  // Cancels any animations in progress
  void zoom_and_rotate(double ratio, double angle, double x, double y);

  // Performs an instant scroll by the given number of pixels
  // Cancels any animations in progress
  void scroll(int dx, int dy);

  // Stops at the image that's currently displayed, and calculates it
  void stop_current_animation_and_set_as_current();

  // Calculates the image in the background, and then calls
  // view_listener::calculation_finished()
  void start_calculating();

  // The coordinates being calculated. During an animation, this is its destination.
  const view_coords &get_coords() const;
  const calculation_metrics &get_metrics() const;

  // The image for get_coords(), which might not be on display yet. Only use this
  // during view_listener::calculation_finished(), or if nothing is being calculated.
  const view_pixmap &calculated_values() const;

  // The reference orbit of the image that's being calculated, or was calculated last.
  // Null if it isn't ready yet, if the view has changed since, or if the fractal
  // doesn't have one. Can be called from any thread.
  std::shared_ptr<const reference_orbit> get_reference_orbit() const;

  // Can be called from any thread at any time, and does not block
  calculation_progress get_progress() const;

  // Takes effect on the next calculation
  void set_max_iterations(int n);
  std::string get_fractal_name() const;
  std::string get_fractal_family() const;
  view_coords initial_coords() const;

  // The value of n if the fractal is z -> z^n + c, otherwise 0.
  int get_fractal_power() const;

  int width() const { return values.width(); }
  int height() const { return values.height(); }
  bool is_animating() const;

  // Set when another thread is waiting for the calculation to stop. If a listener does
  // something slow in calculation_finished(), then it must return soon after this.
  std::atomic<bool> &stop_requested() { return stop_calculation; }

  // Whether the image on display came from a calculation that finished
  bool fully_calculated() const;

private:
  std::shared_ptr<fractal_calculation> calculation;
  std::shared_ptr<fractal_calculation_factory> fractal;
  view_listener *listener;

  // This has its own mutex because `mutex` can be held for a long time
  mutable std::mutex reference_mutex;
  std::shared_ptr<const reference_orbit> reference;
  void set_reference_orbit(std::shared_ptr<const reference_orbit>);

  view_coords calculation_coords; // What we're currently calculating

  // Increases the zoom ratio if it would go below view_coords::min_radius().
  // Returns 1 if it's not possible to zoom in.
  double limit_zoom(double ratio) const;

  std::atomic<bool> orbit_tree_enabled = true;

  std::future<void> calculation_future;
  std::future<void> animation_future;
  std::atomic<bool> stop_calculation;
  std::atomic<bool> stop_animation;

  std::mutex mutex;
  std::condition_variable animation_condition;
  std::atomic<bool> calculation_completed; // Protected by mutex
  calculation_metrics metrics = {};        // Protected by mutex

  // The data for get_progress().
  // These are atomic because `mutex` can be held for a long time.
  std::atomic<bool> calculating = false;
  std::atomic<std::uint64_t> points_completed = 0, points_total = 0;
  std::atomic<std::chrono::steady_clock::rep> points_start_time =
      0; // 0 = not started yet
  std::atomic<double> progress_min_depth = 0, progress_max_depth = 0;
  std::atomic<double> displayed_ln_r = 0;

  // The radius at the start of the current animation
  double animation_start_ln_r = 0;

  // True if we are calculating in the background.
  // This means that we'll display a zoom of the background image,
  // not the currently calculated image.
  std::atomic<bool> animating;
  bool previous_values_are_fully_evaluated = false;
  bool displayed_values_are_fully_evaluated = false;

  // True in quality rendering mode,
  // where we only display the new image once it has completely finished
  // calculating.
  bool wait_for_calculation_to_complete = false;
  bool paused_waiting_for_calculation = false;

  // Which point we are zooming into
  double zoom_x = 0, zoom_y = 0;

  // How far we have zoomed so far
  // 1.0 = just started
  // 0.5 = finished zooming
  double rendered_zoom_ratio = 1.0;
  double current_step_ratio = 1.0; // Normally 0.5 for zoom in, but can be less for partial zooms

  std::chrono::time_point<std::chrono::system_clock> animation_start;
  std::chrono::duration<double> animation_duration;

  // For animate_steadily(). The speed is the proportion of a step per second.
  bool steady = false;
  double steady_speed = 0, steady_progress = 0;
  std::chrono::steady_clock::time_point steady_last_frame;
  std::atomic<double> last_render_time = 0; // Of a finished image, in seconds
  void advance_steadily(); // Updates these for the next frame

  view_pixmap previous_calculation_values, current_calculation_values;

  // The last finished image, or whatever there was at the start of a gesture. If
  // each step of a gesture only used the previous one, then the image would get
  // more and more blurred. Empty if it isn't being used.
  view_pixmap gesture_values;
  pixel_transform gesture_transform; // From the current view to gesture_values

  // If a calculation doesn't start from scratch, then these describe the oldest
  // values: how many iterations they used, and how far we have zoomed since.
  bool keep_values = false; // For the next calculation
  int kept_iterations = 0;
  double kept_zoom = 1;

  struct my_calculation_pixmap;

  int calculation_threads;

  void stop_calculating();
  void stop_animating();

  void animation_thread();
  void complete_layer(double min_depth, double max_depth,
                      std::uint64_t points_calculated, int stride);
  bool valid() const;

  void freeze_current_view();
  void end_gesture();
  // Zooms by `ratio` around the fixed point (x,y), to `new_coords`.
  void animate_to(double x, double y, std::chrono::duration<double> duration,
                  bool wait_for_completion, const view_coords &new_coords,
                  double ratio, int min_iterations = 0, bool steady = false);
};

// Finds the range of depths in an image
void measure_depths(const view_pixmap & values, calculation_metrics &metrics);

} // namespace fractals
