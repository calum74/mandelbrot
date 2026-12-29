#pragma once
#include "pixel_symmetry.hpp"
#include "rendering_sequence.hpp"
#include "view_pixmap.hpp"

namespace fractals {
class fractal_calculation;

class calculation_pixmap : public async_rendering_sequence {
public:
  // If there is a symmetry, then each value is only calculated once and copied to
  // the other pixels.
  calculation_pixmap(view_pixmap &pm, int stride,
                     fractal_calculation &calculation,
                     std::optional<pixel_symmetry> symmetry = std::nullopt);

  std::atomic<double> min_depth, max_depth;
  std::atomic<std::uint64_t> points_calculated; // Includes points_copied
  std::atomic<std::uint64_t> points_copied;
  virtual void layer_complete2(int stride) = 0;

  // Does the same as calculate(), but in tiles instead of in layers. Returns
  // false if the fractal doesn't support this.
  bool calculate_tiles(int threads, std::atomic<bool> &stop);

  // Called after each tile, from several threads. `points` includes copies.
  // Also called at the end with the number of points that were already known.
  virtual void tile_complete(int points) {}

protected:
  fractal_calculation &calculation;
  view_pixmap &pixels;

  // Values copied from other pixels, or NaN. These are stored separately so that
  // each pixel is still written at its place in the rendering sequence.
  // `value` is written last, so that the slope can be read once it's set.
  struct copied_value {
    std::atomic<double> value;
    std::atomic<float> dx, dy;
  };
  std::optional<pixel_symmetry> symmetry;
  std::vector<copied_value> copies;

  void update_depths(double depth);
  void calculate_point(int x, int y, int w) override;
  void interpolate_region(int cx, int cy, int x0, int y0, int x1, int y1);
  bool maybe_fill_region(int x0, int y0, int x1, int y1);
  void interpolate_region_smooth(int x0, int y0, int x1, int y1);

  void layer_complete(int stride, std::atomic<bool> &stop) override;
};

} // namespace fractals
