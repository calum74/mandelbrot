// Finds minibrots, and the center of a symmetrical view, see doc/symmetry.md.

#pragma once
#include "reference_orbit.hpp"
#include "view_coords.hpp"

#include <atomic>
#include <memory>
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

  `reference` is optional, and makes this much faster in deep views. Use the reference
  orbit of an image of the same place, such as view_animation::get_reference_orbit().
  It's ignored if it isn't suitable, so it doesn't matter if the image has changed.
*/
std::optional<view_coords> find_rotational_center(const view_coords &coords,
                                                  int power,
                                                  std::atomic<bool> &stop,
                                                  const std::shared_ptr<const reference_orbit>
                                                      &reference = nullptr);

struct minibrot {
  // The view that `find_minibrot()` was given, moved to the middle of the minibrot
  view_coords coords;

  // The size compared with the whole Mandelbrot set. For example, a radius of
  // 2 * size shows all of the minibrot.
  numbers::radius size;
  int period;
};

/*
  Finds a minibrot near the center of a view of z -> z^power + c, which can be much
  too small to see. This is the one with the lowest period that it can find, which is
  usually the largest.

  `max_size` is relative to coords.r, and must be at most 0.5. Larger minibrots are
  ignored. Returns nullopt if there isn't one, the power isn't supported (2-7), or
  `stop` was set.

  `reference` is the same as for find_rotational_center(). The view can also be a small
  part of the image.
*/
std::optional<minibrot> find_minibrot(const view_coords &coords, int power,
                                      double max_size, std::atomic<bool> &stop,
                                      const std::shared_ptr<const reference_orbit>
                                          &reference = nullptr);

} // namespace fractals
