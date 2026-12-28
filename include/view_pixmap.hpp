#pragma once
#include "pixmap.hpp"

namespace fractals {

// `error` is roughly the distance in pixels to the point that really has this
// value. Only pixels with an error of 0 are accurate, and aren't recalculated.
template <typename T> struct error_value {
  T value;
  int error;
};

using view_pixmap = pixmap<error_value<double>>;

// Perform a pixel-by-pixel remapping, interpolate values and don't increase the
// error values
void map_values(const view_pixmap &src, view_pixmap &dest, double dx, double dy,
                double r);

// Perform a pixel-by-pixel remapping, interpolate values and don't increase the
// error values
void interpolate_values(const view_pixmap &src, view_pixmap &dest, double dx,
                        double dy, double r);

void invalidate_values(view_pixmap &pm);

// Maps a pixel (x,y) to (a*x + b*y + dx, c*x + d*y + dy)
struct pixel_transform {
  double a = 1, b = 0, c = 0, d = 1, dx = 0, dy = 0;

  // How much larger the result is
  double scale() const;

  // Applies `first`, and then this
  pixel_transform after(const pixel_transform &first) const;

  // From the new to the old position of each pixel, when a view is zoomed and
  // rotated around (x,y), see view_coords::transform()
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