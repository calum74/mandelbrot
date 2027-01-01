/*
  Calculates many unrelated pixels at the same time, using SIMD.

  Each iteration depends on the previous one, so a single pixel spends most of
  its time waiting for the results of earlier instructions. Instead, we iterate
  several pixels in lanes. They don't need to be neighbours, or to be at the
  same iteration, because each lane has its own position in the reference orbit.

  This does the same as iterate_until_escaped(). The usual iterations are in
  loops that the compiler can vectorize. Everything else is rare, so is handled
  one lane at a time: escaping, looking for cycles, and using the
  bilinear_table.

  Neighbouring pixels often start from the same iteration, and stay at the same
  position in the reference orbit for a long time. Until they separate, they are
  calculated together, which is faster because they use the same values of the
  reference orbit, and the same steps from the bilinear_table, so steps are also
  vectorized. Each pixel still calculates all of its own iterations.

  In shallow views, a double is accurate enough without using perturbation. It's
  much faster to calculate z -> z^N + c, which doesn't need to load the reference
  orbit, or test whether to go back to its start. The state of a lane is still
  valid as a perturbation from the start of the reference orbit, where Z=0, so
  everything else is the same. The bilinear_table can't be used, but doesn't make
  much difference in these views.
*/

#pragma once
#include "orbit.hpp"

#include <array>
#include <atomic>
#include <cstdint>
#include <limits>
#include <optional>
#include <vector>

namespace mandelbrot {

// A pixel that is part of the way through its orbit
struct batch_pixel {
  using C = std::complex<double>;
  int x, y;
  int n, j; // The iteration, and the iteration of the reference orbit
  C epsilon, delta;
  C derivative; // See orbit_derivative
  int start;    // The first iteration that wasn't shared
};

constexpr int pixel_lane_count = 4;

/*
  The state of all of the lanes, and the loop that iterates them. This is
  separate because it only depends on the power, so only needs to be compiled
  once.
*/
template <int N, bool Extended> struct pixel_lanes {
  static constexpr int Lanes = pixel_lane_count;
  using array = std::array<double, Lanes>;
  using mask = std::array<std::int64_t, Lanes>; // 0 or -1

  // The smallest epsilon that a pixel can reach, which is the same as in
  // iterate_until_escaped()
  static constexpr double min_epsilon = 0x1p-850;

  // A quick test for whether there could be a step in the bilinear_table, which
  // is only accurate if its first iteration is.
  static constexpr double linear_norm =
      1.01 * bilinear_table::default_tolerance *
      bilinear_table::default_tolerance / ((N - 1) * (N - 1));

  // The reference orbit, and the index of its last value
  const std::complex<double> *values;
  std::int64_t last;
  const bilinear_table *steps_table;
  double pixel_size, max_norm;

  // The value of the reference orbit, epsilon, and their sum
  alignas(64) array Zr, Zi, er, ei, zr, zi;
  // delta, the derivative, |z|^2, and when to call the interior_detector
  alignas(64) array dr, di, vr, vi, norms, thresholds;
  // An upper bound on |delta|
  alignas(64) array max_deltas;
  // Before the last iteration
  alignas(64) array old_er, old_ei, old_vr, old_vi;
  alignas(64) mask j, old_j, alive, event;
  // The position of the pixel. Only used by iterate_directly().
  alignas(64) array cr, ci;

  // Performs iterations until something needs to be checked. Returns how many.
  int iterate(int limit);

  // The same, but every lane must be at the same position in the reference orbit.
  // Uses the bilinear_table, for steps of up to `max_length` iterations in total.
  // Also stops when the lanes are at different positions. Returns the number of
  // iterations including those that were skipped.
  int iterate_together(int limit, int max_length);
  // Set by iterate_together()
  bool separated; // Whether the lanes are at different positions
  bool too_small; // Whether it stopped before a result that's too small
  int skipped;    // How many iterations were skipped

  // The same as iterate(), without using the reference orbit. Every lane must be at its start,
  // so epsilon is z.
  int iterate_directly(int limit);
};

/*
  ReferenceOrbit is a bilinear_orbit_values. If `Extended`, then epsilon could
  become too small for a double.
*/
template <typename ReferenceOrbit, bool Extended>
class pixel_batch : pixel_lanes<ReferenceOrbit::calculation::order, Extended> {
  using C = std::complex<double>;
  using orbit_type = perturbation_orbit<C, C, ReferenceOrbit>;
  static constexpr int N = ReferenceOrbit::calculation::order;
  static constexpr int Lanes = pixel_lane_count;

  // Don't look for cycles until a pixel has done this many iterations. Most
  // pixels escape sooner, and looking for cycles interrupts all of the lanes.
  static constexpr int min_interior_iterations = 256;

  using base = pixel_lanes<N, Extended>;
  using base::alive;
  using base::ci;
  using base::cr;
  using base::di;
  using base::dr;
  using base::ei;
  using base::er;
  using base::event;
  using base::iterate;
  using base::iterate_directly;
  using base::iterate_together;
  using base::j;
  using base::last;
  using base::linear_norm;
  using base::max_deltas;
  using base::max_norm;
  using base::min_epsilon;
  using base::norms;
  using base::old_ei;
  using base::old_er;
  using base::old_j;
  using base::old_vi;
  using base::old_vr;
  using base::pixel_size;
  using base::separated;
  using base::skipped;
  using base::thresholds;
  using base::too_small;
  using base::values;
  using base::vi;
  using base::vr;
  using base::Zi;
  using base::zi;
  using base::Zr;
  using base::zr;

public:
  // The smallest epsilon that a pixel can start with
  static constexpr double min_start = 0x1p-800;

  // Pixels are calculated without perturbation if they are at least
  // `min_direct_pixel` apart
  pixel_batch(const ReferenceOrbit &reference, double pixel_size,
              int max_iterations, double max_norm, double min_direct_pixel)
      : reference{reference}, table{reference.get_bilinear_table()},
        max_iterations{max_iterations},
        direct{!Extended && pixel_size >= min_direct_pixel &&
               reference.size() > 1} {
    this->values = reference.data();
    this->steps_table = &table;
    this->last = static_cast<std::int64_t>(reference.size()) - 1;
    this->pixel_size = pixel_size;
    this->max_norm = max_norm;
  }

  enum class outcome {
    escaped,
    interior,   // Never escapes
    unfinished, // Needs to be continued using more precision
    carry_on    // Only used internally
  };

  // Calls fn(pixel, z, outcome) for each pixel in any order, where `pixel` has
  // been advanced to z.
  template <typename Fn>
  void calculate(const std::vector<batch_pixel> &pixels,
                 const std::atomic<bool> &stop, const Fn &fn) {
    finished.clear();
    if (direct)
      calculate_separately(pixels, stop);
    else {
      calculate_together(pixels, stop);
      calculate_separately(separate, stop);
    }
    for (const auto &f : finished)
      fn(f.pixel, f.z, f.result);
  }

private:
  struct finished_pixel {
    batch_pixel pixel;
    C z;
    outcome result;
  };

  std::vector<finished_pixel> finished;

  // Pixels that aren't at the same position as their neighbours
  std::vector<batch_pixel> separate;

  // Each lane has its own position in the reference orbit
  void calculate_separately(const std::vector<batch_pixel> &pixels,
                            const std::atomic<bool> &stop) {
    std::size_t next = 0;
    int active = 0;

    auto load = [&](int i) {
      if (next < pixels.size()) {
        set(i, pixels[next++]);
        lanes[i].detector.emplace(lanes[i].pixel.n, max_iterations);
        alive[i] = -1;
        ++active;
      } else {
        // An unused lane still iterates, but nobody looks at it
        set(i, {});
        alive[i] = 0;
      }
    };

    // Handles everything unusual about the current position of a lane
    auto service = [&](int i) {
      while (alive[i]) {
        const auto result = check(i);
        if (result == outcome::carry_on)
          return;
        finished.push_back({get(i), {zr[i], zi[i]}, result});
        --active;
        load(i);
      }
    };

    for (int i = 0; i < Lanes; ++i) {
      load(i);
      service(i);
    }

    while (active > 0 && !stop) {
      // Stop before the end of a window, or to check `stop`
      int limit = 4096;
      for (int i = 0; i < Lanes; ++i)
        if (alive[i])
          limit = std::min(limit,
                           lanes[i].detector->window_end() - lanes[i].pixel.n);
      const int steps = direct ? iterate_directly(limit) : iterate(limit);
      for (int i = 0; i < Lanes; ++i)
        lanes[i].pixel.n += steps;
      for (int i = 0; i < Lanes; ++i)
        if (alive[i] &&
            (event[i] || lanes[i].pixel.n >= lanes[i].detector->window_end()))
          service(i);
    }
  }

  // Calculates consecutive pixels that start from the same place, until they
  // separate. Then they are added to `separate`.
  void calculate_together(const std::vector<batch_pixel> &pixels,
                          const std::atomic<bool> &stop) {
    separate.clear();
    for (std::size_t first = 0, count; first < pixels.size() && !stop;
         first += count) {
      const auto &p = pixels[first];
      count = 1;
      while (count < Lanes && first + count < pixels.size() &&
             pixels[first + count].n == p.n && pixels[first + count].j == p.j)
        ++count;
      if (count == 1)
        separate.push_back(p);
      else
        calculate_group(&p, static_cast<int>(count), stop);
    }
  }

  void calculate_group(const batch_pixel *pixels, int count,
                       const std::atomic<bool> &stop) {
    int active = count;
    for (int i = 0; i < Lanes; ++i) {
      if (i < count) {
        set(i, pixels[i]);
        lanes[i].detector.emplace(pixels[i].n, max_iterations);
        alive[i] = -1;
      } else
        retire(i, pixels[0].j);
    }

    // When there are fewer pixels than this, it's faster to combine them with
    // others
    constexpr int min_active = 2;
    bool first = true;
    while (!stop) {
      // Check all of the lanes before the first iteration
      for (int i = 0; i < Lanes; ++i) {
        if (!alive[i] ||
            !(first || event[i] ||
              lanes[i].pixel.n >= lanes[i].detector->window_end()))
          continue;
        const auto result = check_together(i);
        if (result != outcome::carry_on) {
          finished.push_back({get(i), {zr[i], zi[i]}, result});
          retire(i, static_cast<int>(j[i]));
          --active;
        }
      }
      if (active < min_active || (!first && (separated || too_small)))
        break;
      first = false;

      int limit = 4096, n = 0;
      for (int i = 0; i < Lanes; ++i)
        if (alive[i]) {
          n = lanes[i].pixel.n;
          limit = std::min(limit, lanes[i].detector->window_end() - n);
        }
      const int iterations = iterate_together(limit, max_iterations - n);
      for (int i = 0; i < Lanes; ++i)
        if (alive[i]) {
          lanes[i].pixel.n += iterations;
          lanes[i].detector->iterations_skipped(skipped);
        }
    }
    for (int i = 0; i < Lanes; ++i)
      if (alive[i]) {
        if (!first && too_small)
          finished.push_back({get(i), {zr[i], zi[i]}, outcome::unfinished});
        else
          separate.push_back(get(i));
      }
  }

  // Makes a lane follow the reference orbit, so that it never separates from the
  // others
  void retire(int i, int position) {
    batch_pixel unused{};
    unused.j = position;
    set(i, unused);
    alive[i] = 0;
    thresholds[i] = -1;
  }

  // The same as check(), without using the bilinear_table to skip iterations
  outcome check_together(int i) {
    const auto &p = lanes[i].pixel;
    auto &detector = *lanes[i].detector;
    if (norms[i] > max_norm)
      return outcome::escaped;
    if (p.n >= detector.window_end() && !detector.next_window(p.n))
      return outcome::interior;
    const bool detect = p.n - p.start >= min_interior_iterations;
    if (detect && detector.is_candidate(norms[i])) {
      const orbit_type orbit{
          reference, p.delta, p.n, static_cast<int>(j[i]), {er[i], ei[i]}};
      if (detector.is_interior(orbit, norms[i]))
        return outcome::interior;
    }
    thresholds[i] = detect ? detector.candidate_threshold() : -1;
    return outcome::carry_on;
  }

  const ReferenceOrbit &reference;
  const bilinear_table &table;
  const int max_iterations;
  const bool direct; // Whether to use iterate_directly()

  struct lane {
    batch_pixel pixel; // Only x, y, n, start and delta are up to date
    std::optional<interior_detector<N>> detector;
  };
  std::array<lane, Lanes> lanes;

  void set(int i, const batch_pixel &p) {
    lanes[i].pixel = p;
    dr[i] = p.delta.real();
    di[i] = p.delta.imag();
    max_deltas[i] = magnitude_bound(p.delta);
    thresholds[i] = std::numeric_limits<double>::infinity();
    if (direct) {
      // The first value of the reference orbit is its position
      const C c = values[1] + p.delta;
      cr[i] = c.real();
      ci[i] = c.imag();
      move(i, p.n, 0, values[p.j] + p.epsilon, p.derivative);
    } else
      move(i, p.n, p.j, p.epsilon, p.derivative);
  }

  // Moves a lane to a different position
  void move(int i, int n, int new_j, const C &epsilon, const C &derivative) {
    lanes[i].pixel.n = n;
    j[i] = old_j[i] = new_j;
    er[i] = old_er[i] = epsilon.real();
    ei[i] = old_ei[i] = epsilon.imag();
    vr[i] = old_vr[i] = derivative.real();
    vi[i] = old_vi[i] = derivative.imag();
    const C Z = values[new_j], z = Z + epsilon;
    Zr[i] = Z.real();
    Zi[i] = Z.imag();
    zr[i] = z.real();
    zi[i] = z.imag();
    norms[i] = numbers::norm(z);
  }

  batch_pixel get(int i) const {
    auto p = lanes[i].pixel;
    p.j = static_cast<int>(j[i]);
    p.epsilon = {er[i], ei[i]};
    p.derivative = {vr[i], vi[i]};
    return p;
  }

  bool underflows(int i) const {
    return norms[i] < 1e-280 ||
           (Extended && std::abs(er[i]) + std::abs(ei[i]) < min_epsilon);
  }

  // Uses the bilinear_table as many times as possible
  outcome check(int i) {
    auto &p = lanes[i].pixel;
    auto &detector = *lanes[i].detector;
    bool skipped = false;
    while (true) {
      if (underflows(i) && p.n > p.start) {
        // Go back to before it was inaccurate. n is the same if it's a new
        // pixel. iterate_directly() is always accurate, and doesn't change j.
        if (old_j[i] != j[i])
          move(i, p.n - 1, static_cast<int>(old_j[i]), {old_er[i], old_ei[i]},
               {old_vr[i], old_vi[i]});
        return outcome::unfinished;
      }
      if (norms[i] > max_norm)
        return outcome::escaped;
      if (p.n >= detector.window_end() && !detector.next_window(p.n))
        return outcome::interior;

      const bool detect = p.n - p.start >= min_interior_iterations;
      const bool candidate = detect && detector.is_candidate(norms[i]);
      // A step often goes back to the start of the reference orbit, and the next
      // step is usually only one iteration later. It's much quicker to do this
      // iteration here than to interrupt the other lanes again.
      const bool restarted = skipped && j[i] == 0;
      if (candidate || restarted || is_linear(i)) {
        orbit_type orbit{
            reference, p.delta, p.n, static_cast<int>(j[i]), {er[i], ei[i]}};
        if (candidate && detector.is_interior(orbit, norms[i]))
          return outcome::interior;
        int length;
        const auto *step = table.lookup(
            orbit.reference_iteration(), magnitude_bound(orbit.epsilon),
            max_deltas[i], max_iterations - p.n, length);
        if (step || restarted) {
          orbit_derivative<C> derivative(pixel_size, {vr[i], vi[i]});
          const auto before = get(i);
          if (step) {
            derivative.skip(*step);
            orbit.skip(*step, length);
            detector.iterations_skipped(length - 1);
          } else {
            derivative.step(orbit);
            ++orbit;
          }
          skipped = step;
          move(i, orbit.iteration(), orbit.reference_iteration(), orbit.epsilon,
               *derivative);
          if (underflows(i)) {
            move(i, before.n, before.j, before.epsilon, before.derivative);
            return outcome::unfinished;
          }
          continue;
        }
      }
      // This is updated at the end of each window at the latest
      thresholds[i] = detect ? detector.candidate_threshold() : -1;
      return outcome::carry_on;
    }
  }

  bool is_linear(int i) const {
    return er[i] * er[i] + ei[i] * ei[i] <=
           linear_norm * (Zr[i] * Zr[i] + Zi[i] * Zi[i]);
  }
};

} // namespace mandelbrot
