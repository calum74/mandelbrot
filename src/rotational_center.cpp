/*
  Locates centers of rotational symmetry.

  If the critical point z=0 returns close to 0 after p iterations, then nearby
  (at a distance d from the nucleus of the minibrot with period p)

    z_p -> A.z^N + B.d       where A = prod(i=1..p-1) N.z_i^(N-1), B = dz_p/dc

  Rescaling by s = 1/(B.A^(1/(N-1))) gives the original Mandelbrot set, so s is
  the size of the minibrot. Outside the minibrot, successive returns behave like
  u, u^N, u^(N^2) ... where u = d/s, which have a rotational symmetry.

  More precisely, they are powers of the Böttcher coordinate

    u + 1/2 - 1/(8u) + ...     (N=2)
    u + u^(2-N)/N + ...        (N>2)

  so the symmetry is around the nucleus when N>2, but around -s/2 when N=2.
*/

#include "rotational_center.hpp"
#include "mandelbrot_calculation.hpp"
#include "orbit.hpp"

#include <cmath>
#include <numbers>
#include <vector>

namespace {
using fractals::view_coords;

using orbit_type = std::complex<double>;
// Deltas and derivatives can be outside of the range of a double
using real_type = numbers::high_exponent_double;
using delta_type = std::complex<real_type>;

// How many candidate minibrots to try
constexpr int max_candidates = 10;
constexpr int max_newton_steps = 20;

// Where to look for symmetry, relative to the radius of the view
constexpr double test_radii[] = {0.5, 0.25, 0.125};
constexpr int test_points = 8;
constexpr int required_points = 6;

// How far a rotated point can be from its true position, relative to its
// distance from the center
constexpr double tolerance = 0.1;

// Stops the mantissa from going out of range in long calculations
real_type normalize(const real_type &x) {
  return numbers::normalize(x);
}

delta_type normalize(const delta_type &x) {
  return {normalize(x.real()), normalize(x.imag())};
}

delta_type to_delta(const orbit_type &z) { return {z.real(), z.imag()}; }

// dz/dc for the next iteration
template <int N>
delta_type step_derivative(const delta_type &z, const delta_type &dz) {
  return normalize(
      mandelbrot::mandelbrot_calculation<N>::A(z, dz));
}

/*
  Looks for a minibrot of a given period near a reference orbit.

  All coordinates are relative to the reference orbit, so that we don't need any
  more high precision calculations.
*/
template <int N> class symmetry_finder {
  using calculation = mandelbrot::mandelbrot_calculation<N>;

  const std::vector<orbit_type> &reference; // At least `period` entries
  const int period;
  const delta_type reference_end; // The reference orbit at `period`
  const real_type r;
  std::atomic<bool> &stop;

public:
  symmetry_finder(const std::vector<orbit_type> &reference, int period,
                  const delta_type &reference_end, real_type r,
                  std::atomic<bool> &stop)
      : reference(reference), period(period), reference_end(reference_end),
        r(r), stop(stop) {}

  std::optional<delta_type> find() const {
    auto center = find_center();
    if (center && numbers::norm(*center) <= r * r)
      for (double radius : test_radii)
        if (is_symmetrical(*center, r * real_type(radius)))
          return center;
    return std::nullopt;
  }

private:
  // Finds the nucleus of the minibrot by solving z_period = 0 using Newton's
  // method, and returns the center of symmetry around it.
  std::optional<delta_type> find_center() const {
    delta_type c{0, 0};
    for (int step = 0; step < max_newton_steps && !stop; ++step) {
      delta_type epsilon{0, 0}, dz{0, 0}, A{1, 0};
      for (int i = 0; i < period; ++i) {
        delta_type z = to_delta(reference[i]) + epsilon;
        if (i > 0)
          A = normalize(A * (real_type(N) * numbers::pow<N - 1>(z)));
        dz = step_derivative<N>(z, dz);
        epsilon =
            normalize(calculation::step_epsilon(reference[i], epsilon, c));
      }
      if (numbers::norm(dz) == real_type(0))
        return std::nullopt;

      delta_type correction =
          normalize((reference_end + epsilon) / dz);
      c = normalize(c - correction);

      if (numbers::norm(c) > real_type(4) * r * r)
        return std::nullopt; // Diverged
      if (numbers::norm(correction) <= real_type(1e-24) * r * r)
        return center_of_symmetry(c, dz, A);
    }
    return std::nullopt;
  }

  std::optional<delta_type> center_of_symmetry(const delta_type &nucleus,
                                               const delta_type &dz,
                                               const delta_type &A) const {
    // The size of the minibrot is s, where s^(N-1) = 1/(A.dz^(N-1))
    delta_type inverse_size = normalize(A * numbers::pow<N - 1>(dz));

    // The minibrot must be smaller than the view. This also excludes nuclei of
    // a lower period, where A=0
    real_type view_size{1};
    for (int i = 0; i < N - 1; ++i)
      view_size = normalize(view_size * r * r);
    if (numbers::norm(inverse_size) * view_size < real_type(4))
      return std::nullopt;

    if constexpr (N == 2)
      return normalize(nucleus - delta_type{0.5, 0} / inverse_size);
    else
      return nucleus;
  }

  // Tests whether there is a rotational symmetry at a given distance
  bool is_symmetrical(const delta_type &center, const real_type &distance) const {
    int passed = 0;
    for (int i = 0; i < test_points && !stop; ++i) {
      // Avoid the real axis, because it's not representative
      double angle = 2 * std::numbers::pi * (i + 0.3) / test_points / N;
      if (is_symmetrical(center, distance, angle))
        ++passed;
    }
    return passed >= required_points;
  }

  // The symmetry comes from raising z to the power of N just after the first
  // period. If there is a symmetry, then the orbits of the rotated points merge
  // there, and from then on they are the orbits of points close together.
  bool is_symmetrical(const delta_type &center, const real_type &distance,
                      double angle) const {
    auto point = [&](double a) {
      return normalize(center + delta_type{distance * real_type(std::cos(a)),
                                           distance * real_type(std::sin(a))});
    };
    const delta_type c1 = point(angle);
    const delta_type c2 = point(angle + 2 * std::numbers::pi / N);
    const real_type max_distance = distance * real_type(tolerance);

    delta_type epsilon1{0, 0}, epsilon2{0, 0}, dz{0, 0};

    for (int n = 0, i = 0; n < 2 * period; ++n) {
      dz = step_derivative<N>(to_delta(reference[i]) + epsilon1, dz);
      epsilon1 =
          normalize(calculation::step_epsilon(reference[i], epsilon1, c1));
      epsilon2 =
          normalize(calculation::step_epsilon(reference[i], epsilon2, c2));

      if (++i == period) {
        // Go back to the beginning of the reference orbit
        epsilon1 = normalize(reference_end + epsilon1);
        epsilon2 = normalize(reference_end + epsilon2);
        i = 0;
      }

      if (n >= period) {
        // The distance between the orbits, divided by the derivative, is the
        // distance between the points. This is only valid if the orbits are
        // close, and the derivative is large enough to ignore the difference
        // between c1 and c2 in the subsequent iterations.
        auto difference = numbers::norm(epsilon1 - epsilon2);
        auto derivative = numbers::norm(dz);
        if (difference < real_type(1e-6) && derivative > real_type(1e4) &&
            difference < max_distance * max_distance * derivative)
          return true;
      }

      if (numbers::norm(to_delta(reference[i]) + epsilon1) > real_type(16) ||
          numbers::norm(to_delta(reference[i]) + epsilon2) > real_type(16))
        return false;
    }
    return false;
  }
};

template <int N, int Precision>
std::optional<view_coords> find_center(const view_coords &coords,
                                       std::atomic<bool> &stop) {
  using high_precision_real = numbers::high_precision_real<Precision>;
  using high_precision_type = std::complex<high_precision_real>;

  const auto r = numbers::number_cast<real_type>(coords.r);
  mandelbrot::basic_orbit<high_precision_type,
                          mandelbrot::mandelbrot_calculation<N>>
      orbit(high_precision_type{high_precision_real{coords.x},
                                high_precision_real{coords.y}});

  std::vector<orbit_type> reference;
  delta_type dz{0, 0};
  orbit_type z{0, 0};
  int candidates = 0;

  for (int n = 1; n <= coords.max_iterations && !stop; ++n) {
    reference.push_back(z);
    dz = step_derivative<N>(to_delta(z), dz);
    ++orbit;

    // This can be too small for a double
    delta_type high_z{numbers::number_cast<real_type>((*orbit).real()),
                      numbers::number_cast<real_type>((*orbit).imag())};
    z = {high_z.real().to_double(), high_z.imag().to_double()};

    if (mandelbrot::escaped(z))
      break;

    // The view is mapped to a disc of radius r.dz around z. If that contains 0
    // then we expect to find a minibrot with a period of n
    if (numbers::norm(high_z) < r * r * numbers::norm(dz)) {
      if (auto center =
              symmetry_finder<N>(reference, n, high_z, r, stop).find()) {
        auto result = coords;
        result.x += numbers::number_cast<view_coords::value_type>(
            center->real());
        result.y += numbers::number_cast<view_coords::value_type>(
            center->imag());
        return result;
      }
      if (++candidates == max_candidates)
        break;
    }
  }
  return std::nullopt;
}

// Finds the lowest precision that can represent points in the view
template <int N, int Precision, int... Precisions>
std::optional<view_coords> find_center_with_precision(
    const view_coords &coords, int required, std::atomic<bool> &stop) {
  if constexpr (sizeof...(Precisions) > 0) {
    if (required > Precision)
      return find_center_with_precision<N, Precisions...>(coords, required,
                                                          stop);
  }
  return find_center<N, Precision>(coords, stop);
}

template <int N>
std::optional<view_coords> find_center(const view_coords &coords,
                                       std::atomic<bool> &stop) {
  int required = 64 - coords.radius().ln_r() / std::log(2.0);
  return find_center_with_precision<N, 128, 256, 640, 1024, 2048, 4096>(
      coords, required, stop);
}
} // namespace

std::optional<fractals::view_coords>
fractals::find_rotational_center(const view_coords &coords, int power,
                                 std::atomic<bool> &stop) {
  if (coords.r <= 0)
    return std::nullopt;

  switch (power) {
  case 2:
    return find_center<2>(coords, stop);
  case 3:
    return find_center<3>(coords, stop);
  case 4:
    return find_center<4>(coords, stop);
  case 5:
    return find_center<5>(coords, stop);
  case 6:
    return find_center<6>(coords, stop);
  case 7:
    return find_center<7>(coords, stop);
  default:
    return std::nullopt;
  }
}
