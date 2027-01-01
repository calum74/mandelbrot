// Finds the center of a symmetrical view, see doc/symmetry.md.

#pragma once
#include "view_coords.hpp"

#include <atomic>
#include <optional>

namespace fractals {

/*
  Finds the center of rotational symmetry in a view of the Mandelbrot set
  z -> z^power + c.

  Images around a minibrot have an approximate rotational symmetry of order
  power, power^2, power^3 ..., increasing towards the minibrot. This finds the
  minibrot, and checks that its surroundings really are symmetrical at a scale
  that is visible in the view.

  Returns the same view (with the same radius) moved to the center of symmetry,
  or nullopt if there isn't one, the power isn't supported (2-7), or `stop` was
  set. The center is always within `coords.r` of the original center.
*/
std::optional<view_coords> find_rotational_center(const view_coords &coords,
                                                  int power,
                                                  std::atomic<bool> &stop);

} // namespace fractals
