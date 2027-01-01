// The position of a view in the fractal.

#pragma once
#include "numbers/real_number.hpp"
#include "numbers/radius.hpp"

namespace fractals {
struct view_parameters;

struct mapped_point {
  // The coordinates of a point (x,y) within a viewport, together with
  // the radius of this view divided by the radius of the other one.
  double x, y;
  numbers::radius distance;
};

// The coordinates of the current view, specified in high_precision numbers.
class view_coords {
  public:
  // The number of fractional bits. This is enough for min_radius(), plus at least
  // the 96 bits needed by numbers::valid_precision().
  static constexpr int precision = 33344;
  using value_type = numbers::real_number<precision, 0, 0>; // No exponent

  // The center of the view, and the distance from there to its nearest edges
  value_type x, y, r;

  // Points that haven't escaped by now are considered to be in the set
  int max_iterations;

  // The height of a pixel divided by its width. This is a property of the display
  // rather than of the position. `r` always reaches the nearest edges of the
  // display.
  double pixel_aspect = 1.0;

  // The anticlockwise angle in radians from the real axis to the bottom edge of
  // the display. So the image is rotated clockwise by this angle, around the
  // center of the view.
  double rotation = 0;

  // Added to the depth of each point when choosing its colour. This doesn't
  // affect the calculation. It gives similar views the same colours, even if one
  // is deeper than the other.
  int depth_offset = 0;

  view_coords() = default;
  view_coords(const value_type &x, const value_type &y, const value_type &r,
              int max_iterations);
  view_coords(const view_parameters &);

  // Sets the position and maximum iterations of `params`, but not its colours
  void write(view_parameters &params) const;

  // The radius of the deepest view that can be displayed, 1e-10000
  static const value_type &min_radius();

  // Increases r to min_radius() if it's any smaller
  void limit_radius();

  // Gets the natural log of r
  numbers::radius radius() const;

  // Gets the width and height of the display, in units of the width of a pixel
  std::pair<double, double> display_size(int w, int h) const;

  // Scrolls the coordinates by a given number of pixels, returning the
  // resulting coordinates.
  view_coords scroll(int w, int h, int dx, int dy) const;

  // Zooms the coordinates in or out by the given ratio, returning the resulting
  // coordinates. ratio is the new size/old size, so ratio < 1 means to zoom in.
  // The zoom is centered around the point (cx,cy).
  view_coords zoom(double ratio, int w, int h, double cx, double cy) const;

  // The same, where (CX,CY) is the point in the fractal at (cx,cy)
  view_coords zoom(double ratio, int w, int h, double cx, double cy,
                   const value_type &CX, const value_type &CY) const;

  // Zooms and rotates around the point (cx,cy), which stays in the same place.
  // The angle is added to `rotation`, so turns the image clockwise.
  view_coords zoom_and_rotate(double ratio, double angle, int w, int h,
                              double cx, double cy) const;

  // Zoom in on the center
  view_coords zoom(double ratio) const;

  // The width of a pixel
  double point_size(int w, int h) const;
  value_type point_size_full(int w, int h) const; // Never underflows
  // The top left corner, before any rotation
  value_type top(int w, int h) const;
  value_type left(int w, int h) const;

  // Gets the point in the fractal at the pixel (cx,cy)
  std::pair<value_type, value_type> map_point(int w, int h, double cx,
                                              double cy) const;

  // Gets the pixel at the center of `p`, which can be outside of the display
  mapped_point map_point(int w, int h, const view_coords &p) const;

  // Whether the position, size and rotation are the same
  bool same_view(const view_coords &) const;

  // How many decimal places are needed to write the position, which is `dps` more
  // than the number of zeros in r
  int get_precision(int dps = 4) const;
};

// The format is (x,y,r,max_iterations). Reading this doesn't check for errors.
std::ostream &operator<<(std::ostream &os, const view_coords &coords);
std::istream &operator>>(std::istream &is, view_coords &coords);

} // namespace fractals
