// Finds the orbit of a point, for drawing it on top of the image.

#pragma once
#include "view_coords.hpp"

#include <atomic>
#include <vector>

namespace fractals {

struct orbital_point {
  int x, y;
  int iteration;
};

using displayed_orbit = std::vector<orbital_point>;

/*
  Gets the orbit of the pixel (x,y), in a view of the Mandelbrot set
  z -> z^power + c that is w x h pixels.

  The output is sparse because it only contains points that are within the view.
  It is empty if the power isn't supported (2-7), and incomplete if `stop` was
  set.

  This can be slow, but does not depend on any other calculation so can be
  called on any thread.
*/
displayed_orbit calculate_orbit(const view_coords &coords, int power, int w,
                                int h, int x, int y, std::atomic<bool> &stop);

} // namespace fractals
