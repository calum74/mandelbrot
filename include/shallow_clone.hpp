// Finds similar views that are faster to calculate, see doc/shallow_clones.md.

#pragma once
#include "view_coords.hpp"

#include <atomic>
#include <optional>

namespace fractals {

/*
  A view that looks like another view, but where the orbits are shorter,
  by as few iterations as possible.

  A point at an offset of d from the center of the original view corresponds to
  the point at an offset of d * scale * exp(i * rotation) from the center of the
  clone.
*/
struct shallow_clone {
  // Rotated and scaled to line up with the original view, with a depth_offset
  // that gives it the same colours
  view_coords coords;
  double scale;       // Always > 1
  double rotation;    // Anticlockwise, in radians
  int skipped;        // How many iterations shorter the orbits are
};

/*
  Finds a shallower clone of a view of the Mandelbrot set z -> z^power + c.

  Returns nullopt if there isn't one, the power isn't supported (2-7), or `stop`
  was set.
*/
std::optional<shallow_clone> find_shallow_clone(const view_coords &coords,
                                                int power,
                                                std::atomic<bool> &stop);

} // namespace fractals
