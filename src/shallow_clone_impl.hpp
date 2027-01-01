/*
  Locates a similar but shallower view.

  The image around the nucleus c0 of a minibrot (with period P) is determined by
  the orbit of c0. If we can find another nucleus c1 whose orbit is the same
  except that p iterations have been skipped at step j, that is

    z_n(c1) ~ z_n(c0)      for n < j
    z_n(c1) ~ z_n+p(c0)    for n >= j

  then c1 has period P-p and a similar image. To first order,

    c1 = c0 + (z_j+p - z_j) / (dz_j/dc)

  which we then refine by solving z_P-p(c1) = 0. See doc/shallow_clones.md.

  This works best when z_j+p is close to z_j, meaning that the orbit is lingering
  around a repelling cycle of period p. The match is never exact because c1 != c0.

  Ideally p=1, but this isn't always possible. For example, near a period 3
  minibrot the orbit can spend a long time visiting 3 separate regions in turn,
  and during that time p must be a multiple of 3.

  If the view is near another minibrot (with a lower period), then the orbit of c0
  repeats almost the same steps several times before it returns to 0. In that case
  we need to skip the same iterations in each repetition.

  The scale: close to the nucleus, successive returns to 0 are

    w_1 = B.d,  w_k+1 = A.w_k^N       (see rotational_center.cpp)

  so in order for the m-th return of both images to be the same,

    d1/d0 = (B0/B1).(A0/A1)^e         e = (1 - N^(1-m)) / (N-1)

  where m is the number of times that the orbits in the view stay together for
  long enough to skip all of the iterations.

  This is slow to compile because there is a clone_finder for each power and
  precision, so the powers are shared between shallow_clone_*.cpp.
*/

#pragma once
#include "shallow_clone.hpp"
#include "mandelbrot_calculation.hpp"
#include "orbit.hpp"
#include "select_precision.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

namespace fractals::detail {
template <int Power>
std::optional<shallow_clone> find_shallow_clone(const view_coords &coords,
                                                std::atomic<bool> &stop);
} // namespace fractals::detail

namespace {
using fractals::shallow_clone;
using fractals::view_coords;

using orbit_type = std::complex<double>;
// Deltas and derivatives can be outside of the range of a double
using real_type = numbers::high_exponent_double;
using delta_type = std::complex<real_type>;

constexpr int max_nuclei = 10;
constexpr int max_skipped = 64; // The most iterations to skip
constexpr int max_skips = 4;    // How many places to try skipping them
constexpr int max_newton_steps = 30;

// How far apart the orbits can be, where we skip iterations and elsewhere
constexpr double max_skip_distance = 0.3;
constexpr double max_mismatch = 0.1;

// How close steps are if they are repetitions, relative to the skip distance
constexpr double repetition_distance = 0.1;

// How many points to compare in the two views, and the lowest acceptable
// correlation between their escape times
constexpr int sample_points = 150;
constexpr double min_correlation = 0.6;

delta_type normalize(const delta_type &x) {
  return {numbers::normalize(x.real()), numbers::normalize(x.imag())};
}

double log_abs(const delta_type &x) {
  return 0.5 * numbers::log(numbers::normalize(numbers::norm(x)));
}

orbit_type to_double(const delta_type &x) {
  return {x.real().to_double(), x.imag().to_double()};
}

template <int N, int Precision> class clone_finder {
  using high_precision_real = numbers::high_precision_real<Precision>;
  using high_precision_type = std::complex<high_precision_real>;
  using calculation = mandelbrot::mandelbrot_calculation<N>;
  using orbit = mandelbrot::basic_orbit<high_precision_type, calculation>;

  const view_coords &coords;
  const high_precision_type view_center;
  const real_type r;
  std::atomic<bool> &stop;

  struct nucleus {
    high_precision_type c;
    int period;
    delta_type A, B; // dz_period/dz_1 and dz_period/dc
  };

  // The orbit of the original nucleus
  struct entry {
    high_precision_type z;
    orbit_type low_z;
    delta_type B;        // dz/dc
    double log_A, log_B; // log |dz/dz_1|, log |dz/dc|
  };
  using orbit_entries = std::vector<entry>;

  // Iterations that could be skipped
  struct skip {
    std::vector<int> steps; // Skip p iterations at each of these, in order
    int p;
    double distance; // |z_j+p - z_j|
  };

public:
  clone_finder(const view_coords &coords, std::atomic<bool> &stop)
      : coords(coords), view_center{high_precision_real{coords.x},
                                    high_precision_real{coords.y}},
        r(numbers::number_cast<real_type>(coords.r)), stop(stop) {}

  std::optional<shallow_clone> find() const {
    orbit reference(view_center);
    delta_type z{0, 0}, dz{0, 0};
    int candidates = 0;

    for (int n = 1; n <= coords.max_iterations && !stop; ++n) {
      dz = step_derivative(z, dz);
      ++reference;
      z = to_delta(*reference);
      if (mandelbrot::escaped(to_double(z)))
        break;

      // The view is mapped to a disc of radius r.dz around z. If that contains
      // 0 then we expect to find a minibrot with a period of n
      if (n > 1 && numbers::norm(z) < r * r * numbers::norm(dz)) {
        auto c0 = find_nucleus(view_center, n);
        if (c0 && numbers::norm(to_delta(c0->c - view_center)) <= r * r)
          if (auto clone = find_clone(*c0))
            return clone;
        if (++candidates == max_nuclei)
          break;
      }
    }
    return std::nullopt;
  }

private:
  static delta_type to_delta(const high_precision_type &z) {
    return normalize({numbers::number_cast<real_type>(z.real()),
                      numbers::number_cast<real_type>(z.imag())});
  }

  static high_precision_type to_high_precision(const delta_type &z) {
    return {numbers::number_cast<high_precision_real>(z.real()),
            numbers::number_cast<high_precision_real>(z.imag())};
  }

  static delta_type step_derivative(const delta_type &z, const delta_type &dz) {
    return normalize(calculation::derivative(z, dz));
  }

  // dz_n+1/dz_n
  static delta_type multiplier(const delta_type &z) {
    return normalize(real_type(N) * numbers::pow<N - 1>(z));
  }

  // Solves z_period(c) = 0 using Newton's method. This needs high precision
  // because the solution can be a long way away relative to the view.
  std::optional<nucleus> find_nucleus(high_precision_type c, int period) const {
    for (int step = 0; step < max_newton_steps; ++step) {
      orbit o(c);
      delta_type z{0, 0}, A{1, 0}, B{0, 0};
      for (int n = 0; n < period; ++n) {
        if (stop)
          return std::nullopt;
        if (n > 0)
          A = normalize(A * multiplier(z));
        B = step_derivative(z, B);
        ++o;
        z = to_delta(*o);
        if (mandelbrot::escaped(to_double(z)))
          return std::nullopt;
      }
      // A=0 means that the period is really a factor of `period`
      if (numbers::norm(B) == real_type(0) || numbers::norm(A) == real_type(0))
        return std::nullopt;

      auto correction = normalize(z / B);
      c = c - to_high_precision(correction);
      if (numbers::norm(correction) <= real_type(1e-24) * r * r)
        return nucleus{c, period, A, B};
    }
    return std::nullopt;
  }

  std::optional<shallow_clone> find_clone(const nucleus &c0) const {
    const auto entries = get_orbit(c0);
    // Skip as few iterations as possible
    for (int p = 1; p <= max_skipped && p < c0.period - 1; ++p)
      for (auto &s : find_skips(entries, p)) {
        if (stop)
          return std::nullopt;
        const auto map = get_step_map(c0.period, s);
        auto c1 = find_clone_nucleus(c0, entries, s, map);
        if (c1 && is_similar(*c1, entries, s, map))
          if (auto clone = make_clone(
                  c0, *c1, entries, entries[s.steps.back() + s.p].log_A))
            return clone;
      }
    return std::nullopt;
  }

  // Gets z_0 ... z_period
  orbit_entries get_orbit(const nucleus &c0) const {
    orbit_entries result;
    result.reserve(c0.period + 1);
    orbit o(c0.c);
    delta_type A{1, 0}, B{0, 0};
    for (int n = 0; n <= c0.period && !stop; ++n, ++o) {
      auto z = to_delta(*o);
      result.push_back({*o, to_double(z), B, log_abs(A),
                        n > 0 ? log_abs(B) : 0.0});
      if (n > 0)
        A = normalize(A * multiplier(z));
      B = step_derivative(z, B);
    }
    return result;
  }

  // Finds the best places to skip p iterations, best first
  std::vector<skip> find_skips(const orbit_entries &entries, int p) const {
    struct candidate {
      int j;
      double distance;
    };
    std::vector<candidate> candidates;
    const int end = int(entries.size()) - 1 - p;
    auto distance = [&](int j) {
      return j > 0 && j < end
                 ? std::abs(entries[j + p].low_z - entries[j].low_z)
                 : INFINITY;
    };
    // Only use the closest approach each time the orbit lingers, because the
    // iterations on either side give the same clone
    for (int j = 1; j < end; ++j) {
      double d = distance(j);
      if (d < max_skip_distance && d <= distance(j - 1) && d < distance(j + 1))
        candidates.push_back({j, d});
    }
    std::ranges::stable_sort(candidates, {}, &candidate::distance);

    std::vector<skip> result;
    for (auto &c : candidates) {
      if (result.size() >= max_skips || stop)
        break;
      const double tolerance = repetition_distance * c.distance;
      auto is_repetition = [&](int j) {
        return std::abs(entries[j].low_z - entries[c.j].low_z) <= tolerance &&
               std::abs(entries[j + p].low_z - entries[c.j + p].low_z) <=
                   tolerance;
      };
      // Have we already seen a repetition of this one?
      if (std::ranges::any_of(result, [&](const skip &s) {
            return std::ranges::binary_search(s.steps, c.j);
          }))
        continue;

      std::vector<int> steps;
      for (int j = 1; j < end; ++j)
        if (is_repetition(j) && (steps.empty() || j >= steps.back() + p))
          steps.push_back(j);
      result.push_back({steps, p, c.distance});
      if (steps.size() > 1)
        result.push_back({{c.j}, p, c.distance});
    }
    return result;
  }

  // Gets the step of the original orbit for each step of the clone
  static std::vector<int> get_step_map(int period, const skip &s) {
    std::vector<int> map;
    auto next = s.steps.begin();
    for (int n = 0; n <= period; ++n) {
      if (next != s.steps.end() && n == *next) {
        n += s.p;
        ++next;
      }
      map.push_back(n);
    }
    return map;
  }

  // The final iterations are so sensitive to c that Newton's method would
  // diverge from our first estimate. Instead, match the orbit at step j, and
  // then extend the match in stages.
  std::optional<nucleus> find_clone_nucleus(const nucleus &c0,
                                            const orbit_entries &entries,
                                            const skip &s,
                                            const std::vector<int> &map) const {
    const int end = int(map.size()) - 1;
    const int j = s.steps[0];
    const auto dc = normalize(to_delta(entries[j + s.p].z - entries[j].z) /
                              entries[j].B);
    if (numbers::norm(dc) == real_type(0))
      return std::nullopt;
    auto c = c0.c + to_high_precision(dc);

    // After matching step n, the error in c is about dc/(dz_n/dc), so we can
    // extend the match until the derivative has increased by about 1/dc.
    const double max_growth = std::clamp(-log_abs(dc) - 3.0, 1.0, 30.0);

    for (int n = j; n < end;) {
      if (!match(c, n, entries[map[n]].z))
        return std::nullopt;
      const double limit = entries[map[n]].log_B + max_growth;
      double highest = -INFINITY;
      int next = n + 1;
      for (int i = n + 1; i <= end; ++i) {
        double log_B = entries[map[i]].log_B;
        if (log_B > limit)
          break;
        if (log_B >= highest || i == end) {
          highest = log_B;
          next = i;
        }
      }
      n = next;
    }
    return find_nucleus(c, end);
  }

  // Moves c so that z_n(c) = target. This is only approximate.
  bool match(high_precision_type &c, int n,
             const high_precision_type &target) const {
    for (int step = 0; step < max_newton_steps; ++step) {
      orbit o(c);
      delta_type B{0, 0};
      for (int i = 0; i < n; ++i) {
        if (stop)
          return false;
        auto z = to_delta(*o);
        if (mandelbrot::escaped(to_double(z)))
          return false;
        B = step_derivative(z, B);
        ++o;
      }
      auto error = to_delta(*o - target);
      if (numbers::norm(B) == real_type(0))
        return false;
      c = c - to_high_precision(normalize(error / B));
      // Convergence is quadratic
      if (numbers::norm(error) < real_type(1e-14))
        return true;
    }
    return false;
  }

  // Checks that the orbit of the clone really does just skip some iterations
  bool is_similar(const nucleus &c1, const orbit_entries &entries,
                  const skip &s, const std::vector<int> &map) const {
    orbit o(c1.c);
    for (int n = 1; n < c1.period; ++n) {
      if (stop)
        return false;
      ++o;
      auto z = to_double(to_delta(*o));
      // The mismatch is greatest just before skipping
      if (std::abs(z - entries[map[n]].low_z) > max_mismatch + s.distance)
        return false;
    }
    return true;
  }

  // Counts how many times the orbits in the view skip iterations before
  // they separate. `log_dz` is log |dz/dz_1| at the end of the skip.
  int count_skips(const nucleus &c0, double log_dz) const {
    const double log_A = log_abs(c0.A);
    const double log_first = log_abs(c0.B) + numbers::log(r);
    double log_w = log_first; // Size of the view at each return to 0
    int m = 1;
    // The limit is for views inside the minibrot, that never separate
    while (m < 50 && log_dz + N * log_w < 0) {
      log_w = std::max(log_A + N * log_w, log_first);
      ++m;
    }
    return m;
  }

  std::optional<shallow_clone> make_clone(const nucleus &c0, const nucleus &c1,
                                          const orbit_entries &entries,
                                          double log_dz) const {
    const auto A = to_double(normalize(c0.A / c1.A));
    const auto B = to_double(normalize(c0.B / c1.B));
    // The nucleus isn't necessarily at the center of the view
    const auto offset = to_delta(view_center - c0.c);

    const auto times0 = get_escape_times(entries, offset, {1, 0});
    const auto clone_entries = get_orbit(c1);

    // count_skips() is only an estimate, so see what fits best
    const int estimate = count_skips(c0, log_dz);
    orbit_type best_transform;
    int depth_offset = 0;
    double best = min_correlation;
    for (int m = std::max(1, estimate - 1); m <= estimate + 1 && !stop; ++m) {
      const double exponent = (1 - std::pow(N, 1 - m)) / (N - 1);
      const auto transform = B * std::pow(A, exponent);
      const double scale = std::abs(transform);
      if (!std::isfinite(scale) || scale <= 1)
        continue;
      const auto times1 = get_escape_times(clone_entries, offset, transform);
      double c = rank_correlation(times0, times1);
      if (c > best) {
        best = c;
        best_transform = transform;
        depth_offset = get_depth_offset(times0, times1);
      }
    }
    if (best == min_correlation || stop)
      return std::nullopt;

    auto center =
        c1.c + to_high_precision(normalize(offset * to_delta(best_transform)));
    const double scale = std::abs(best_transform);
    auto result = coords;
    result.x = view_coords::value_type{center.real()};
    result.y = view_coords::value_type{center.imag()};
    result.r = coords.r * scale;
    result.rotation = std::remainder(
        coords.rotation + std::arg(best_transform), 2 * std::numbers::pi);
    result.depth_offset = coords.depth_offset + depth_offset;
    return shallow_clone{result, scale, std::arg(best_transform),
                         c0.period - c1.period};
  }

  static delta_type to_delta(const orbit_type &z) {
    return {real_type(z.real()), real_type(z.imag())};
  }

  // Gets the number of iterations at a sample of points in the view, relative
  // to a nucleus. `offset` is the center of the view before it is transformed.
  std::vector<double> get_escape_times(const orbit_entries &entries,
                                       const delta_type &offset,
                                       const orbit_type &transform) const {
    const int period = int(entries.size()) - 1;
    std::vector<double> result;
    for (int i = 0; i < sample_points && !stop; ++i) {
      // Spread the points evenly over a disc
      const auto point = std::polar(std::sqrt((i + 0.5) / sample_points),
                                    i * std::numbers::pi * (3 - std::sqrt(5)));
      const auto delta = normalize(
          (offset + to_delta(point) * delta_type{r, 0}) * to_delta(transform));

      delta_type epsilon{0, 0};
      int n = 0;
      for (int j = 0; n < coords.max_iterations && !stop; ++n) {
        epsilon = normalize(
            calculation::step_epsilon(entries[j].low_z, epsilon, delta));
        ++j;
        const auto z = normalize(to_delta(entries[j].low_z) + epsilon);
        if (mandelbrot::escaped(to_double(z)))
          break;
        // Go back to the beginning of the orbit when it's more accurate
        if (j == period || numbers::norm(z) < numbers::norm(epsilon)) {
          epsilon = z;
          j = 0;
        }
      }
      result.push_back(n);
    }
    return result;
  }

  // Finds how much deeper the original view is. This is usually the number of
  // iterations that were skipped, but it's more if they were skipped repeatedly.
  int get_depth_offset(const std::vector<double> &a,
                       const std::vector<double> &b) const {
    std::vector<double> differences;
    for (std::size_t i = 0; i < a.size() && i < b.size(); ++i)
      if (a[i] < coords.max_iterations && b[i] < coords.max_iterations)
        differences.push_back(a[i] - b[i]);
    if (differences.empty())
      return 0;
    auto middle = differences.begin() + differences.size() / 2;
    std::ranges::nth_element(differences, middle);
    return std::max(0, int(*middle));
  }

  // Compares the order of the values, because escape times have outliers
  static double rank_correlation(const std::vector<double> &a,
                                 const std::vector<double> &b) {
    if (a.size() != sample_points || b.size() != sample_points)
      return 0; // Stopped
    auto ranks = [](const std::vector<double> &v) {
      auto sorted = v;
      std::ranges::sort(sorted);
      std::vector<double> result;
      for (double x : v) {
        auto [first, last] = std::ranges::equal_range(sorted, x);
        result.push_back((first - sorted.begin()) + (last - sorted.begin()) -
                         double(sample_points));
      }
      return result;
    };
    const auto ra = ranks(a), rb = ranks(b); // The mean is 0
    double aa = 0, bb = 0, ab = 0;
    for (int i = 0; i < sample_points; ++i) {
      aa += ra[i] * ra[i];
      bb += rb[i] * rb[i];
      ab += ra[i] * rb[i];
    }
    return aa > 0 && bb > 0 ? ab / std::sqrt(aa * bb) : 0;
  }
};
} // namespace

template <int Power>
std::optional<fractals::shallow_clone>
fractals::detail::find_shallow_clone(const view_coords &coords,
                                     std::atomic<bool> &stop) {
  return select_precision<Power>(coords, [&]<int N, int Precision>() {
    return clone_finder<N, Precision>(coords, stop).find();
  });
}
