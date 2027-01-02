// The reference orbit of an image of z -> z^N + c.

#pragma once
#include "orbit.hpp"
#include "reference_orbit.hpp"

#include <memory>

namespace fractals {

template <int N> class mandelbrot_reference_orbit : public reference_orbit {
public:
  using real_type = numbers::high_exponent_double;
  using delta_type = std::complex<real_type>;

  // These have the same type for every precision of the original orbit
  using values_type =
      mandelbrot::bilinear_orbit_values<std::complex<double>,
                                        mandelbrot::mandelbrot_calculation<N>>;

  mandelbrot_reference_orbit(const view_coords &coords,
                             std::shared_ptr<const values_type> values,
                             const delta_type &position, const real_type &radius,
                             bool complete)
      : reference_orbit(coords, N), values(std::move(values)),
        position(position), radius(radius), complete(complete) {}

  const std::shared_ptr<const values_type> values;
  const delta_type position; // Relative to (coords.x, coords.y)
  const real_type radius;    // The distance to the corner of the image

  // Whether it ended at its period or escaped, so that orbits relative to it can
  // carry on from the beginning. Otherwise it reached the maximum iterations, and they
  // must stop there.
  const bool complete;
};

} // namespace fractals
