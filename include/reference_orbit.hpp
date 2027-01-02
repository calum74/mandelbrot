// A reference orbit that has been calculated for an image, for reusing elsewhere.

#pragma once
#include "view_coords.hpp"

namespace fractals {

/*
  The reference orbit of an image, see fractal_calculation::get_reference_orbit().

  Calculating this is the slowest part of finding a minibrot in a deep view, so pass it
  to find_rotational_center() or find_minibrot() to avoid doing it again. It never
  changes, so can be used by any thread. It can use a lot of memory, so don't keep it
  for longer than necessary.

  The contents depend on the type of fractal, see src/mandelbrot_reference.hpp.
*/
class reference_orbit {
public:
  reference_orbit(const view_coords &coords, int power)
      : coords(coords), power(power) {}
  virtual ~reference_orbit() = default;

  const view_coords coords; // The view that it was calculated for
  const int power;          // See fractal_calculation_factory::power()
};

} // namespace fractals
