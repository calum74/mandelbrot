// Chooses where to zoom next, for exploring a fractal automatically.

#pragma once
#include "view_pixmap.hpp"

#include <functional>
#include <optional>
#include <random>

namespace fractals {

/*
  Finds a route through a fractal that stays interesting, and that can be calculated
  quickly enough.

  This aims for points next to the boundary of the set, because zooming in on one
  always has something to look at. It avoids areas that are mostly inside the set,
  that are so detailed that they look like noise, or that are slow to calculate.

  This always finds similar patterns in the end, so every so often it asks to visit a
  minibrot instead. Finding one needs more than the image, so that's up to the caller.

  The result only depends on the images, the times and the seed.
*/
class random_navigator {
public:
  explicit random_navigator(unsigned seed);

  // Forgets the previous images, to start from somewhere else, or after visiting a
  // minibrot
  void restart();

  // The position of a pixel, which can be a fraction
  struct point {
    double x, y;
  };

  // Returns the point to zoom in x2 around, which is always inside the image, or
  // nothing if the image doesn't contain any of the boundary. Every pixel in
  // `image` must have been calculated. `render_time` is how long that took, or 0 if
  // it's unknown, and `available_time` is how long the next image can take, in
  // seconds.
  //
  // `distance_at` estimates how many zooms it is from a pixel to the nearest minibrot,
  // or returns nothing if it doesn't know. It's called for the best pixels first.
  // Otherwise, we end up in places where every minibrot is a long way away.
  std::optional<point>
  next(const view_pixmap &image, double render_time, double available_time,
       const std::function<std::optional<double>(point)> &distance_at = {});

  // Whether it's time to visit a minibrot: the furthest one that's worth visiting, as
  // a number of zooms, or 0 if it's too soon. This increases without limit until there
  // is one.
  double minibrot_distance() const;

  // Like next(), but zooms in on a given pixel, and brings it to the center
  point next_towards(const view_pixmap &image, point target);

private:
  std::minstd_rand random;

  // Where the previous target is in the next image
  std::optional<point> previous_target;

  // The average depth that we would like the next image to have, or 0 initially
  double preferred_depth = 0;

  int steps_until_minibrot = 0; // Negative if it's overdue
};

} // namespace fractals
