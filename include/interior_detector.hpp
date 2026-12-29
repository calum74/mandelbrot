/*
  Detects points that are inside the set, without needing to iterate them all
  the way to the maximum number of iterations.

  If z -> z^n + c has an attracting cycle, then the orbit of its only critical
  point, 0, converges to that cycle (Fatou), so c is inside the set. Therefore we
  only need to find the cycle. We don't need to wait for the orbit to get there,
  which can take a very long time, for example in the seahorse valley.

  1. Look for a likely period: when |z| is almost as small as it has ever been,
     see if z has returned to almost the same place. This needs to be very cheap
     because it's done on every iteration.

  2. Look for a cycle with this period using Newton's method.

  3. Prove that the cycle is attracting. Take a small disc around it, and find a
     bound on the size of its image after one period. If the image lies within
     the original disc, then the disc contains an attracting cycle.

  This doesn't trade accuracy for speed: if there's no proof, we carry on
  iterating as normal.
*/

#pragma once
#include "numbers/complex_number.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>

namespace mandelbrot {

template <int Power> class interior_detector {
public:
  using value_type = std::complex<double>;

  interior_detector(int iteration, int max_iterations)
      : start{iteration}, max_iterations{max_iterations} {
    start_window(iteration);
  }

  // Call next_window() before going beyond this iteration
  int window_end() const { return end; }

  // Returns false if we have reached the maximum number of iterations
  bool next_window(int iteration) {
    if (iteration >= max_iterations)
      return false;
    start_window(iteration);
    return true;
  }

  // Call this with successive values of the orbit, although it's fine to miss
  // some. `norm` is the norm of *orbit. Returns true if the orbit will never
  // escape.
  template <typename Orbit>
  bool is_interior(const Orbit &orbit, double norm) {
    return norm <= threshold && is_interior_slow(orbit, norm);
  }

  // Call this if iterations were skipped, because they don't cost anything
  void iterations_skipped(int n) { skipped += n; }

private:
  const int start, max_iterations;

  // Start again after this iteration, to forget about values from before the
  // orbit settled down. Each window is twice as long, so will eventually exceed
  // the period.
  int end;

  // The smallest value in the current window
  value_type smallest;
  double smallest_norm;
  int smallest_iteration;

  // Slightly larger than smallest_norm
  double threshold;

  // The number of iterations spent on looking for cycles
  long long iterations_checked = 0;

  // The number of iterations that weren't calculated
  long long skipped = 0;

  void start_window(int iteration) {
    constexpr int min_window = 32;
    end = iteration +
          std::min(std::max(iteration - start, min_window),
                   std::max(max_iterations - iteration, 0));
    smallest_norm = threshold = std::numeric_limits<double>::infinity();
  }

  template <typename Orbit>
  bool is_interior_slow(const Orbit &orbit, double norm) {
    constexpr double max_difference = 0.1;
    const value_type z = *orbit;

    if (smallest_norm < std::numeric_limits<double>::infinity() &&
        numbers::norm(z - smallest) <= max_difference * max_difference * norm) {
      const int period = orbit.iteration() - smallest_iteration;
      // Limit the time wasted on points that turn out to be outside
      if (4 * (iterations_checked + 2LL * period) <=
              orbit.iteration() - start - skipped &&
          has_attracting_cycle(orbit, period))
        return true;
    }

    if (norm < smallest_norm) {
      smallest = z;
      smallest_norm = norm;
      smallest_iteration = orbit.iteration();
      threshold = norm * (1 + 2 * max_difference);
    }
    return false;
  }

  // Looks for an attracting cycle close to the current value of the orbit
  template <typename Orbit>
  bool has_attracting_cycle(Orbit orbit, int period) {
    constexpr int max_steps = 12;
    // Relative to z. This is much larger than any rounding errors.
    constexpr double precision = 1e-9;

    double previous_step = std::numeric_limits<double>::infinity();
    for (int i = 0; i < max_steps; ++i) {
      const value_type z0 = *orbit;
      value_type derivative = 1;
      auto z = orbit;
      for (int n = 0; n < period; ++n, ++z)
        derivative *= double(Power) * numbers::pow<Power - 1>(*z);
      iterations_checked += period;

      const value_type distance = *z - z0;
      const value_type step = distance / (value_type{1} - derivative);
      const double step_size = std::abs(step);

      if (step_size <= precision * std::abs(z0)) {
        const double d = std::abs(derivative);
        // Exclude anything that's too close to call
        if (!(d < 1 - 1e-6))
          return false;
        iterations_checked += period;
        return maps_into_itself(
            orbit, period, std::abs(distance),
            std::max(4 * std::abs(distance) / (1 - d),
                     precision * std::abs(z0)));
      }

      // Not converging. Also catches NaN.
      if (!(step_size < previous_step && step_size < std::abs(z0)))
        return false;
      previous_step = step_size;
      orbit.epsilon += step;
    }
    return false;
  }

  // Whether a disc around the current value maps into itself after one period.
  // `distance` is how far its center moves.
  template <typename Orbit>
  static bool maps_into_itself(Orbit z, int period, double distance,
                               double radius) {
    // If |e| <= r then |(z+e)^n - z^n| <= (|z|+r)^n - |z|^n
    double r = radius;
    for (int i = 0; i < period; ++i, ++z) {
      const double a = std::abs(*z), b = a + r;
      // The sum of a^j.b^(n-1-j), which avoids subtracting similar numbers
      double sum = 1, a_j = 1;
      for (int j = 1; j < Power; ++j) {
        a_j *= a;
        sum = sum * b + a_j;
      }
      r *= sum;
      if (!(r < 1))
        return false;
    }
    return distance + r <= radius;
  }
};

} // namespace mandelbrot
