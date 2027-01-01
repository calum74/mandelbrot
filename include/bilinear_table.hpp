/*
  Bilinear approximation (BLA), for skipping iterations anywhere in an orbit.

  Perturbation calculates the distance e to a reference orbit Z using

    e' = N.Z^(N-1).e + ... + e^N + d

  When e is much smaller than Z, only the linear terms matter. Linear steps can
  be combined, so any number of iterations can be replaced by a single

    e' = A.e + B.d

  The table contains steps of 2^i iterations, together with the largest e and d
  for which they are accurate. See doc/bilinear.md, which calls these epsilon and
  delta.
*/

#pragma once
#include "numbers/complex_number.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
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

  Near a minibrot, the reference orbit passes extremely close to 0, and other
  orbits can't skip over these iterations. This divides the orbit into long
  pieces that aren't aligned, so would need many steps. So there are also long
  steps, which start immediately after the reference orbit was close to 0. They
  can have any length.
*/
class bilinear_table {
public:
  // Shorter steps aren't worth looking for. Must be a power of 2.
  static constexpr int min_length = 4;

  // The relative error of each iteration. Other renderers use 2^-24, but this is
  // visibly wrong in chaotic areas. 2^-40 is almost as fast, and adds very few
  // errors. Measured using many views, see doc/performance.md.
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
    table.template create_long_steps<N>(values, tolerance);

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

  // Bit j%64 is set if there could be long steps from iteration j. The other steps
  // start from 1 + a multiple of min_length.
  std::uint64_t get_long_step_mask() const { return long_step_mask; }

  // Whether lookup() is likely to find a step. This is quicker, and is only wrong
  // if there is a long step, or `max_length` is very small.
  bool has_step(int j, double epsilon, double delta) const {
    if (long_step_mask >> (unsigned(j) % 64) & 1) [[unlikely]]
      return true;
    const unsigned index = unsigned(j) - 1;
    if (index % min_length != 0 || levels.empty() ||
        index / min_length >= levels[0].size())
      return false;
    const auto &step = levels[0][index / min_length];
    return step.usable() && epsilon <= step.max_epsilon &&
           delta <= step.max_delta;
  }

  // Finds the longest step from iteration j of the reference orbit, that's at
  // most `max_length`. `epsilon` and `delta` are upper bounds on |e| and |d|.
  // Returns null if there isn't one, otherwise sets `length`. It's fine for
  // `epsilon` and `delta` to underflow to 0.
  const bilinear_step *lookup(int j, double epsilon, double delta,
                              int max_length, int &length) const {
    if (long_step_mask >> (unsigned(j) % 64) & 1) [[unlikely]]
      if (auto *step = lookup_long_step(j, epsilon, delta, max_length, length))
        return step;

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

  struct long_step {
    bilinear_step step;
    int length;
  };

  struct long_step_list {
    int start;
    // In order of length. Longer steps are never valid for a larger epsilon or
    // delta.
    std::vector<long_step> steps;
  };

  std::vector<long_step_list> long_steps;

  // Bit i%64 is set if there are any long steps from iteration i. This makes
  // lookup() faster, because nearly all iterations don't have any.
  std::uint64_t long_step_mask = 0;

  // Not inlined, because this makes lookup() slower
  [[gnu::noinline]] const bilinear_step *
  lookup_long_step(int j, double epsilon, double delta, int max_length,
                   int &length) const {
    const auto list =
        std::find_if(long_steps.begin(), long_steps.end(),
                     [&](const long_step_list &l) { return l.start == j; });
    if (list == long_steps.end())
      return nullptr;
    const auto &steps = list->steps;
    const auto end = std::partition_point(
        steps.begin(), steps.end(), [&](const long_step &s) {
          return s.length <= max_length && epsilon <= s.step.max_epsilon &&
                 delta <= s.step.max_delta;
        });
    if (end == steps.begin())
      return nullptr;
    length = end[-1].length;
    return &end[-1].step;
  }

  template <int N>
  void create_long_steps(const std::vector<std::complex<double>> &values,
                         double tolerance) {
    // How close to 0 counts as close
    constexpr double max_value = 1e-5;
    // Limits the time, because each start needs the rest of the orbit
    constexpr int max_starts = 8;
    int remaining = 200000;
    // Store another step whenever the largest epsilon decreases by this much
    constexpr double ratio = 1.0 / 64;

    const int last = static_cast<int>(values.size()) - 1;
    std::vector<int> starts;
    for (int i = 1; i < last - min_length; ++i)
      if (magnitude_bound(values[i]) < max_value)
        starts.push_back(i);
    // Otherwise the usual steps are good enough
    if (starts.empty())
      return;
    // The closest are the most important
    std::sort(starts.begin(), starts.end(), [&](int a, int b) {
      return magnitude_bound(values[a]) < magnitude_bound(values[b]);
    });
    starts.insert(starts.begin(), 0);
    if (starts.size() > max_starts)
      starts.resize(max_starts);

    for (int start : starts) {
      if (remaining <= 0)
        break;
      const int first = start + 1;
      std::vector<long_step> steps;
      auto step = bilinear_step::single<N>(values[first], tolerance);
      double stored = step.max_epsilon;
      int i = first + 1;
      for (; i < last && remaining > 0; ++i, --remaining) {
        const auto next =
            step.then(bilinear_step::single<N>(values[i], tolerance));
        if (!(next.max_epsilon >= stored * ratio) || !next.usable()) {
          if (i - first >= min_length)
            steps.push_back({step, i - first});
          stored = next.max_epsilon;
        }
        if (!next.usable())
          break;
        step = next;
      }
      if (i >= last || remaining <= 0)
        steps.push_back({step, i - first});
      long_steps.push_back({first, std::move(steps)});
      long_step_mask |= std::uint64_t(1) << (first % 64);
    }
  }
};

} // namespace mandelbrot
