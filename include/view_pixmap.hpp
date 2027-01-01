// The values of the pixels in a view, and functions to reuse them when the view
// moves.

#pragma once
#include "pixmap.hpp"

#include <limits>

namespace fractals {

// `error` is roughly the distance in pixels to the point that really has this
// value. Only pixels with an error of 0 are accurate, and aren't recalculated.
template <typename T> struct error_value {
  T value;
  int error;

  // How much `value` increases per column and per row, for drawing shadows. NaN
  // if the fractal doesn't support this.
  float dx = std::numeric_limits<float>::quiet_NaN();
  float dy = std::numeric_limits<float>::quiet_NaN();
};

using view_pixmap = pixmap<error_value<double>>;

// Interpolates the value and slope between 4 pixels, where x and y are between 0
// and 1. This doesn't change the size of a pixel, so the slope might need to be
// scaled afterwards.
inline error_value<double>
interpolate(const error_value<double> &p00, const error_value<double> &p10,
            const error_value<double> &p01, const error_value<double> &p11,
            double x, double y, int error) {
  auto mix = [&](double v00, double v10, double v01, double v11) {
    return (v00 * (1 - x) + v10 * x) * (1 - y) + (v01 * (1 - x) + v11 * x) * y;
  };
  return {mix(p00.value, p10.value, p01.value, p11.value), error,
          float(mix(p00.dx, p10.dx, p01.dx, p11.dx)),
          float(mix(p00.dy, p10.dy, p01.dy, p11.dy))};
}

// Sets each pixel (i,j) in `dest` by interpolating `src` at (r*i+dx, r*j+dy).
// Pixels from outside `src` are missing. Zooming increases the errors, so that these
// pixels are calculated again, but scrolling by a whole number of pixels doesn't.
void map_values(const view_pixmap &src, view_pixmap &dest, double dx, double dy,
                double r);

// The same as map_values(), but never increases the errors. This is for images that
// are only displayed.
void interpolate_values(const view_pixmap &src, view_pixmap &dest, double dx,
                        double dy, double r);

// Marks every pixel as inaccurate, so that it's calculated again
void invalidate_values(view_pixmap &pm);

// Maps a pixel (x,y) to (a*x + b*y + dx, c*x + d*y + dy)
struct pixel_transform {
  double a = 1, b = 0, c = 0, d = 1, dx = 0, dy = 0;

  // How much larger the result is
  double scale() const;

  // Applies `first`, and then this
  pixel_transform after(const pixel_transform &first) const;

  // From the new to the old position of each pixel, when a view is zoomed and
  // rotated around (x,y), see view_coords::zoom_and_rotate()
  static pixel_transform zoom_and_rotate(double ratio, double angle, double x,
                                         double y, double pixel_aspect);
};

struct pixel_source {
  const view_pixmap &values;
  pixel_transform transform; // From `dest` to `values`
};

/*
  Maps the pixels from whichever source is the most accurate, and updates their
  errors. Nearly all pixels are between the old pixels, so need to be
  recalculated. The exceptions, that keep an error of 0, are
  - pixels that are in the same place as an old pixel
  - if `keep_inside`, pixels that are surrounded by points in the set.
  Returns the number of pixels with an error of 0.
*/
int transform_values(const pixel_source &source1, const pixel_source &source2,
                     view_pixmap &dest, bool keep_inside, int threads);

} // namespace fractals
