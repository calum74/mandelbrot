/*
  Bilinear approximation (BLA), for skipping iterations anywhere in an orbit.

  Perturbation calculates the distance e to a reference orbit Z using

    e' = N.Z^(N-1).e + ... + e^N + d

  When e is much smaller than Z, only the linear terms matter. Linear steps can
  be combined, so any number of iterations can be replaced by a single

    e' = A.e + B.d

  The table contains steps of 2^i iterations, together with the largest e and d
  for which they are accurate. See doc/references.md for where this comes from.
*/

#pragma once
#include "numbers/complex_number.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <vector>

namespace mandelbrot {

// An upper bound on |c| that's quick to calculate
inline double magnitude_bound(const std::complex<double> &c) {
  return std::abs(c.real()) + std::abs(c.imag());
}

struct bilinear_step {
  std::complex<double> A, B;

  // The step is accurate if |e| <= max_epsilon and |d| <= max_delta
  double max_epsilon, max_delta;

  // A single iteration of z -> z^N + c from the point z. `tolerance` is the
  // relative error of each iteration.
  template <int N>
  static bilinear_step single(const std::complex<double> &z, double tolerance) {
    return {double(N) * numbers::pow<N - 1>(z), 1,
            tolerance * std::abs(z) / (N - 1),
            std::numeric_limits<double>::infinity()};
  }

  // This step followed by `next`
  bilinear_step then(const bilinear_step &next) const {
    const double a = std::abs(A), b = std::abs(B);
    bilinear_step result{next.A * A, next.A * B + next.B,
                         std::min(max_epsilon, next.max_epsilon / a),
                         std::min({max_delta, next.max_delta,
                                   next.max_epsilon / b})};
    if (!result.in_range())
      result.max_epsilon = 0;
    return result;
  }

  bool usable() const { return max_epsilon > 0; }

private:
  // Whether the step can be calculated using a double. If d is too small for a
  // double but e isn't, then d only matters if B is far larger than A.
  bool in_range() const {
    constexpr double smallest = std::numeric_limits<double>::min();
    const double a = std::abs(A), b = std::abs(B);
    // These also exclude NaN
    return std::isfinite(a) && std::isfinite(b) && a >= smallest &&
           b * 0x1p-150 <= a && max_epsilon >= smallest &&
           max_delta >= smallest;
  }
};

/*
  All of the steps for a reference orbit.

  Level i contains steps of min_length * 2^i iterations. Steps are aligned, so
  step k on this level starts at iteration 1 + k * min_length * 2^i of the
  reference. (Iteration 0 can't be approximated, because Z=0.)
*/
class bilinear_table {
public:
  // Shorter steps aren't worth looking for. Must be a power of 2.
  static constexpr int min_length = 4;

  // The relative error of each iteration. Other renderers use 2^-24, but this is
  // visibly wrong in chaotic areas. 2^-40 is almost as fast, and adds very few
  // errors. Measured using many views, see doc/references.md.
  static constexpr double default_tolerance = 0x1p-40;

  bilinear_table() = default;

  // `values` is the entire reference orbit, starting with 0.
  template <int N>
  static bilinear_table create(const std::vector<std::complex<double>> &values,
                               double tolerance = default_tolerance) {
    bilinear_table table;
    // The last value only has steps leading to it
    const std::size_t iterations = values.size() < 2 ? 0 : values.size() - 2;
    if (iterations < min_length)
      return table;

    std::vector<bilinear_step> level;
    level.reserve(iterations / min_length);
    for (std::size_t i = 1; i + min_length <= iterations + 1; i += min_length) {
      auto step = bilinear_step::single<N>(values[i], tolerance);
      for (int j = 1; j < min_length; ++j)
        step = step.then(bilinear_step::single<N>(values[i + j], tolerance));
      level.push_back(step);
    }

    while (true) {
      const bool usable = std::any_of(level.begin(), level.end(),
                                      [](auto &s) { return s.usable(); });
      if (!usable)
        break;
      table.levels.push_back(std::move(level));
      const auto &previous = table.levels.back();
      if (previous.size() < 2)
        break;
      level = {};
      level.reserve(previous.size() / 2);
      for (std::size_t i = 0; i + 1 < previous.size(); i += 2)
        level.push_back(previous[i].then(previous[i + 1]));
    }
    return table;
  }

  bool empty() const { return levels.empty(); }

  // Finds the longest step from iteration j of the reference orbit, that's at
  // most `max_length`. `epsilon` and `delta` are upper bounds on |e| and |d|.
  // Returns null if there isn't one, otherwise sets `length`. It's fine for
  // `epsilon` and `delta` to underflow to 0.
  const bilinear_step *lookup(int j, double epsilon, double delta,
                              int max_length, int &length) const {
    unsigned index = unsigned(j) - 1;
    if (index % min_length != 0)
      return nullptr;
    index /= min_length;

    const bilinear_step *result = nullptr;
    int next_length = min_length;
    for (auto &level : levels) {
      // A step is never valid if its first half isn't
      if (index >= level.size() || next_length > max_length ||
          !level[index].usable() ||
          !(epsilon <= level[index].max_epsilon &&
            delta <= level[index].max_delta))
        break;
      result = &level[index];
      length = next_length;
      if (index % 2 != 0 || next_length > max_length / 2)
        break;
      index /= 2;
      next_length *= 2;
    }
    return result;
  }

private:
  std::vector<std::vector<bilinear_step>> levels;
};

} // namespace mandelbrot
