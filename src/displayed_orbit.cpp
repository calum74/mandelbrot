// Calculates an orbit at full precision, and maps it to pixels.

#include "displayed_orbit.hpp"
#include "mandelbrot_calculation.hpp"
#include "orbit.hpp"
#include "plane.hpp"
#include "select_precision.hpp"

namespace {
template <int N, int Precision>
fractals::displayed_orbit
calculate_orbit(const fractals::view_coords &view, int w, int h, int x, int y,
                std::atomic<bool> &stop) {
  using high_precision_real = numbers::high_precision_real<Precision>;
  using high_precision_type = std::complex<high_precision_real>;
  // Deltas can be too small for a double
  using delta_real = numbers::high_exponent_double;
  using delta_type = std::complex<delta_real>;

  const fractals::plane<high_precision_real, delta_real> coords(view, w, h);
  // Nothing further from the start than the opposite corner can be visible. This is
  // much faster than to_pixel(), and avoids overflow in deep views.
  const auto max_norm = coords.w * coords.w + coords.h * coords.h;
  const auto start = coords(x, y);

  mandelbrot::basic_orbit<high_precision_type,
                          mandelbrot::mandelbrot_calculation<N>>
      orbit(high_precision_type{start.x, start.y});

  fractals::displayed_orbit output;
  for (int iteration = 0; !mandelbrot::escaped(*orbit) &&
                          iteration < view.max_iterations && !stop;
       ++iteration) {
    ++orbit;

    auto delta = numbers::number_cast<delta_type>(orbit.distance());
    if (numbers::norm(delta) <= max_norm) {
      auto p = *orbit;
      if (auto pixel =
              coords.to_pixel(numbers::real_part(p), numbers::imag_part(p)))
        output.push_back({pixel->x, pixel->y, iteration});
    }
  }
  return output;
}
} // namespace

fractals::displayed_orbit
fractals::calculate_orbit(const view_coords &coords, int power, int w, int h,
                          int x, int y, std::atomic<bool> &stop) {
  return select_precision(coords, power, [&]<int N, int Precision>() {
    return ::calculate_orbit<N, Precision>(coords, w, h, x, y, stop);
  });
}
