/*
  Locates minibrots, and centers of rotational symmetry.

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
#include "bilinear_table.hpp"
#include "mandelbrot_calculation.hpp"
#include "mandelbrot_reference.hpp"
#include "orbit.hpp"
#include "select_precision.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <type_traits>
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

orbit_type to_double(const delta_type &z) {
  return {z.real().to_double(), z.imag().to_double()};
}

// dz/dc for the next iteration
template <int N>
delta_type step_derivative(const delta_type &z, const delta_type &dz) {
  return normalize(
      mandelbrot::mandelbrot_calculation<N>::derivative(z, dz));
}

/*
  Looks for a minibrot of a given period near a reference orbit.

  All coordinates are relative to the reference orbit, so that we don't need any
  more high precision calculations.
*/
template <int N> class symmetry_finder {
  using calculation = mandelbrot::mandelbrot_calculation<N>;

  const std::vector<orbit_type> &reference; // Ends at `period`
  const int period;
  const delta_type reference_end;   // The reference orbit at `period`
  const delta_type reference_deriv; // Its derivative
  const real_type r;
  std::atomic<bool> &stop;

public:
  struct result {
    delta_type center; // Of symmetry, and roughly the middle of the minibrot
    delta_type inverse_size; // s^(1-N), where s is the size of the minibrot
  };

  symmetry_finder(const std::vector<orbit_type> &reference,
                  const delta_type &reference_end,
                  const delta_type &reference_deriv, real_type r,
                  std::atomic<bool> &stop)
      : reference(reference), period(static_cast<int>(reference.size()) - 1),
        reference_end(reference_end), reference_deriv(reference_deriv), r(r),
        stop(stop) {}

  // Finds the minibrot, if it's in the view
  std::optional<result> find_minibrot() const {
    auto found = find_center();
    if (found && numbers::norm(found->center) <= r * r)
      return found;
    return std::nullopt;
  }

  // Finds the minibrot, if its surroundings are symmetrical
  std::optional<result> find_symmetry() const {
    if (auto found = find_minibrot()) {
      const auto table = mandelbrot::bilinear_table::create<N>(reference);
      for (double radius : test_radii)
        if (is_symmetrical(table, found->center, r * real_type(radius)))
          return found;
    }
    return std::nullopt;
  }

private:
  // Finds the nucleus of the minibrot by solving z_period = 0 using Newton's
  // method, and returns the center of symmetry around it.
  std::optional<result> find_center() const {
    if (numbers::norm(reference_deriv) == real_type(0))
      return std::nullopt;
    // The first step is from the reference orbit, which is already known
    delta_type c = normalize(delta_type{0, 0} - reference_end / reference_deriv);
    for (int step = 1; step < max_newton_steps && !stop; ++step) {
      delta_type epsilon{0, 0}, dz{0, 0}, A{1, 0};
      for (int i = 0; i < period; ++i) {
        delta_type z = to_delta(reference[i]) + epsilon;
        // Escaped a while ago. The corrections would be tiny, and look like a
        // solution. Stop before the exponent overflows.
        if (numbers::norm(z) > real_type(1e100))
          return std::nullopt;
        if (i > 0)
          A = normalize(A * (real_type(N) * numbers::pow<N - 1>(z)));
        dz = step_derivative<N>(z, dz);
        epsilon =
            normalize(calculation::step_epsilon(reference[i], epsilon, c));
        if (stop)
          return std::nullopt;
      }
      if (numbers::norm(dz) == real_type(0))
        return std::nullopt;

      delta_type correction =
          normalize((reference_end + epsilon) / dz);
      c = normalize(c - correction);

      if (numbers::norm(c) > real_type(4) * r * r)
        return std::nullopt; // Diverged
      if (numbers::norm(correction) <= real_type(1e-24) * r * r) {
        // It isn't a solution if the orbit has just escaped
        if (numbers::norm(reference_end + epsilon) > real_type(16))
          return std::nullopt;
        return center_of_symmetry(c, dz, A);
      }
    }
    return std::nullopt;
  }

  std::optional<result> center_of_symmetry(const delta_type &nucleus,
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
      return result{normalize(nucleus - delta_type{0.5, 0} / inverse_size),
                    inverse_size};
    else
      return result{nucleus, inverse_size};
  }

  // Tests whether there is a rotational symmetry at a given distance
  bool is_symmetrical(const mandelbrot::bilinear_table &table,
                      const delta_type &center,
                      const real_type &distance) const {
    int passed = 0;
    // Stop as soon as the result is known
    for (int i = 0; i < test_points && passed < required_points &&
                    i - passed <= test_points - required_points && !stop;
         ++i) {
      // Avoid the real axis, because it's not representative
      double angle = 2 * std::numbers::pi * (i + 0.3) / test_points / N;
      if (is_symmetrical(table, center, distance, angle))
        ++passed;
    }
    return passed >= required_points;
  }

  // The symmetry comes from raising z to the power of N just after the first
  // period. If there is a symmetry, then the orbits of the rotated points merge
  // there, and from then on they are the orbits of points close together.
  bool is_symmetrical(const mandelbrot::bilinear_table &table,
                      const delta_type &center, const real_type &distance,
                      double angle) const {
    auto point = [&](double a) {
      return normalize(center + delta_type{distance * real_type(std::cos(a)),
                                           distance * real_type(std::sin(a))});
    };
    const delta_type c1 = point(angle);
    const delta_type c2 = point(angle + 2 * std::numbers::pi / N);
    const real_type max_distance = distance * real_type(tolerance);

    // These can underflow, but only if they are too small to matter
    auto bound = [](const delta_type &a, const delta_type &b) {
      return std::max(mandelbrot::magnitude_bound(to_double(a)),
                      mandelbrot::magnitude_bound(to_double(b)));
    };
    const double max_c = bound(c1, c2);

    delta_type epsilon1{0, 0}, epsilon2{0, 0}, dz{0, 0};

    for (int n = 0, i = 0; n < 2 * period && !stop;) {
      // Both orbits take the same steps, so that they can be compared. Don't skip
      // anything after the first period, because the orbits could be close to each
      // other for only a few iterations.
      int length = 1;
      const auto *step =
          n < period ? table.lookup(i, bound(epsilon1, epsilon2), max_c,
                                    period - i, length)
                     : nullptr;
      if (step) {
        const delta_type A = to_delta(step->A), B = to_delta(step->B);
        dz = normalize(A * dz + B);
        epsilon1 = normalize(A * epsilon1 + B * c1);
        epsilon2 = normalize(A * epsilon2 + B * c2);
      } else {
        dz = step_derivative<N>(to_delta(reference[i]) + epsilon1, dz);
        epsilon1 =
            normalize(calculation::step_epsilon(reference[i], epsilon1, c1));
        epsilon2 =
            normalize(calculation::step_epsilon(reference[i], epsilon2, c2));
      }
      n += length;
      i += length;

      if (i == period) {
        // Go back to the beginning of the reference orbit
        epsilon1 = normalize(reference_end + epsilon1);
        epsilon2 = normalize(reference_end + epsilon2);
        i = 0;
      }

      if (n > period) {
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

// The orbit of the center of a view, calculated using high precision
template <int N, int Precision> class high_precision_orbit {
  using real = numbers::high_precision_real<Precision>;
  mandelbrot::basic_orbit<std::complex<real>,
                          mandelbrot::mandelbrot_calculation<N>>
      orbit;

public:
  explicit high_precision_orbit(const view_coords &coords)
      : orbit({real{coords.x}, real{coords.y}}) {
    // Only as precise as the view needs, because this is slow in deep views. The
    // extra bits are the same as for the reference orbits of images.
    constexpr int extra_bits = 100;
    const auto r = normalize(numbers::number_cast<real_type>(coords.r));
    orbit.set_precision(extra_bits - r.exponent());
  }

  static constexpr bool at_end() { return false; }

  // Advances by one iteration, where `dz` is the derivative after that
  delta_type next(const delta_type &dz) {
    // An error in z has the same effect as moving c by error/dz, so z needs fewer
    // bits as dz increases
    orbit.reduce_precision(std::max({0, int(normalize(dz.real()).exponent()),
                                     int(normalize(dz.imag()).exponent())}));
    ++orbit;
    return {numbers::number_cast<real_type>((*orbit).real()),
            numbers::number_cast<real_type>((*orbit).imag())};
  }
};

// The same, but relative to the reference orbit of an image, which is much faster
template <int N> class low_precision_orbit {
  using reference_type = fractals::mandelbrot_reference_orbit<N>;
  const reference_type &reference;
  mandelbrot::perturbation_orbit<orbit_type, delta_type,
                                 typename reference_type::values_type>
      orbit;

  low_precision_orbit(const reference_type &reference, const delta_type &delta)
      : reference(reference), orbit(*reference.values, delta) {}

public:
  // Returns nothing if the reference isn't suitable for the view
  static std::optional<low_precision_orbit>
  create(const view_coords &coords, const fractals::reference_orbit *base) {
    auto *reference = dynamic_cast<const reference_type *>(base);
    if (!reference || reference->values->size() < 2)
      return std::nullopt;

    // The reference stops when it's as close to 0 as the size of its image. It's then
    // too inaccurate for views that are outside of the image, or are much smaller.
    constexpr double min_ratio = 1.0 / 16;
    const auto r = numbers::number_cast<real_type>(coords.r),
               image_r = numbers::number_cast<real_type>(reference->coords.r);
    const delta_type offset = normalize(delta_type{
        numbers::number_cast<real_type>(coords.x - reference->coords.x),
        numbers::number_cast<real_type>(coords.y - reference->coords.y)});
    if (r > image_r || r < image_r * real_type(min_ratio) ||
        numbers::norm(offset) > reference->radius * reference->radius)
      return std::nullopt;
    return low_precision_orbit{*reference,
                               normalize(offset - reference->position)};
  }

  // Whether next() would go past the end of a reference that isn't complete
  bool at_end() const {
    return !reference.complete &&
           orbit.reference_iteration() + 2 >= int(reference.values->size());
  }

  delta_type next(const delta_type &) {
    ++orbit;
    return normalize(orbit.small_value());
  }
};

// Calls fn(finder, period) for each period that could have a minibrot in the view,
// which returns an optional value. Returns the first one that isn't empty.
template <int N, typename Fn> class minibrot_search {
public:
  using result_type = std::invoke_result_t<Fn, const symmetry_finder<N> &, int>;

  minibrot_search(const view_coords &coords, std::atomic<bool> &stop, Fn fn)
      : r(numbers::number_cast<real_type>(coords.r)),
        max_iterations(coords.max_iterations), stop(stop), fn(fn) {}

  // `orbit` is the orbit of the center of the view. If it ends too soon then
  // finished() is false, and calling this again with another one carries on from there.
  template <typename Orbit> result_type run(Orbit orbit) {
    std::vector<orbit_type> reference{{0, 0}};
    delta_type dz{0, 0};
    done = true;

    for (int n = 1; n <= max_iterations && !stop; ++n) {
      if (orbit.at_end()) {
        done = false;
        break;
      }
      dz = step_derivative<N>(to_delta(reference.back()), dz);
      const delta_type z = orbit.next(dz); // Can be too small for a double
      reference.push_back(to_double(z));

      if (mandelbrot::escaped(reference.back()))
        break;

      // The view is mapped to a disc of radius r.dz around z. If that contains 0
      // then we expect to find a minibrot with a period of n
      if (n > last_candidate && numbers::norm(z) < r * r * numbers::norm(dz)) {
        last_candidate = n;
        if (auto result = fn(symmetry_finder<N>(reference, z, dz, r, stop), n))
          return result;
        if (++candidates == max_candidates)
          break;
      }
    }
    return std::nullopt;
  }

  bool finished() const { return done; }

private:
  const real_type r;
  const int max_iterations;
  std::atomic<bool> &stop;
  Fn fn;
  int candidates = 0, last_candidate = 0;
  bool done = false;
};

template <int N, int Precision, typename Fn>
auto search(const view_coords &coords, std::atomic<bool> &stop,
            const fractals::reference_orbit *reference, Fn fn) {
  minibrot_search<N, Fn> search(coords, stop, fn);
  if (auto orbit = low_precision_orbit<N>::create(coords, reference)) {
    auto result = search.run(*orbit);
    if (result || search.finished())
      return result;
  }
  return search.run(high_precision_orbit<N, Precision>(coords));
}

view_coords move(view_coords coords, const delta_type &delta) {
  coords.x += numbers::number_cast<view_coords::value_type>(delta.real());
  coords.y += numbers::number_cast<view_coords::value_type>(delta.imag());
  return coords;
}

} // namespace

std::optional<fractals::view_coords>
fractals::find_rotational_center(const view_coords &coords, int power,
                                 std::atomic<bool> &stop,
                                 const std::shared_ptr<const reference_orbit> &reference) {
  return select_precision(coords, power, [&]<int N, int Precision>() {
    return search<N, Precision>(
        coords, stop, reference.get(),
        [&](const auto &finder, int) -> std::optional<view_coords> {
          if (auto found = finder.find_symmetry())
            return move(coords, found->center);
          return std::nullopt;
        });
  });
}

std::optional<fractals::minibrot>
fractals::find_minibrot(const view_coords &coords, int power, double max_size,
                        std::atomic<bool> &stop,
                        const std::shared_ptr<const reference_orbit> &reference) {
  return select_precision(coords, power, [&]<int N, int Precision>() {
    return search<N, Precision>(
        coords, stop, reference.get(),
        [&](const auto &finder, int period) -> std::optional<minibrot> {
          auto found = finder.find_minibrot();
          if (!found)
            return std::nullopt;
          const double ln_size = -0.5 / (N - 1) *
                                 log(normalize(
                                     numbers::norm(found->inverse_size)));
          if (ln_size > coords.radius().ln_r() + std::log(max_size))
            return std::nullopt;
          return minibrot{move(coords, found->center),
                          {ln_size, numbers::radius::from_ln{}},
                          period};
        });
  });
}
