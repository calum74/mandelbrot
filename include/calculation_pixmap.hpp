// Calculates all of the pixels in an image, using several threads.

#pragma once
#include "rendering_sequence.hpp"
#include "view_pixmap.hpp"

namespace fractals {
class fractal_calculation;

/*
  Calculates an image, either in layers with an increasing resolution, or in tiles.

  Only pixels with a nonzero error are calculated. In layers, the pixels between
  calculated pixels are interpolated until their own turn. If the corners of a 3x3
  square have exactly the same value, which usually means that they are in the set,
  then the rest of it is filled in instead of being calculated.
*/
class calculation_pixmap : public async_rendering_sequence {
public:
  // `stride` is the size of the first pixels, which must be a power of 2.
  calculation_pixmap(view_pixmap &pm, int stride,
                     fractal_calculation &calculation);

  // The range of depths that were calculated, or 0 if there weren't any
  std::atomic<double> min_depth, max_depth;
  std::atomic<std::uint64_t> points_calculated;

  // Called after each layer. The remaining pixels have been interpolated.
  virtual void image_updated(int stride) = 0;

  // Does the same as calculate(), but in tiles instead of in layers. Returns
  // false if the fractal doesn't support this.
  bool calculate_tiles(int threads, std::atomic<bool> &stop);

  // Called after each tile, from several threads. Also called at the end with the
  // number of points that were already known.
  virtual void tile_complete(int points) {}

protected:
  fractal_calculation &calculation;
  view_pixmap &pixels;

  void update_depths(double depth); // Includes `depth` in min_depth, max_depth
  void calculate_point(int x, int y, int w) override;

  // If the corners have the same value, fills in the rectangle and returns true
  bool maybe_fill_region(int x0, int y0, int x1, int y1);

  // Interpolates a rectangle from its corners, without changing accurate pixels
  void interpolate_region_smooth(int x0, int y0, int x1, int y1);

  void layer_complete(int stride, std::atomic<bool> &stop) override;
};

} // namespace fractals
