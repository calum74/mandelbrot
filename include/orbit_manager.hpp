// Chooses, calculates and reuses reference orbits, see doc/theory.md.

#pragma once
#include "orbit.hpp"
#include <algorithm>
#include <cstdint>
#include <future>
#include <memory>
#include <optional>

namespace mandelbrot {

/*
The orbit manager calculates the reference orbit of each view.

The reference orbit has a high precision, so can take a long time to calculate.
In order to keep the UI responsive, when the view changes we carry on using the
previous reference orbit if possible, and calculate a new one in the background.

Orbits end when they reach their period, which is often long before the maximum
number of iterations. The period depends on the radius of the view, so when
zooming in, an orbit could need to be longer. It could also need to be more
precise, because orbits are only as precise as they need to be.
*/
template <complex OrbitType, complex DeltaType,
          IteratedOrbit HighPrecisionReferenceOrbit>
class orbit_manager {
  using stored_type =
      stored_bilinear_orbit<OrbitType, HighPrecisionReferenceOrbit>;

  using radius_type = typename stored_type::real;

  struct reference_orbit {
    reference_orbit(const HighPrecisionReferenceOrbit &init, int max_iterations,
                    const radius_type &radius, std::atomic<bool> &stop)
        : delta{}, parts{get_parts(init)},
          orbit{init, max_iterations, radius, stop} {}

    DeltaType delta; // Relative to the center of the view
    int parts;       // See with_precision()
    stored_type orbit;
  };

  using reference_ptr = std::shared_ptr<reference_orbit>;

public:
  // Limits the memory used by orbits that are only calculated in case the next
  // view needs them. Each iteration needs about 40 bytes, including its table.
  static constexpr int max_spare_iterations = 1 << 23;

  // These don't depend on the type of the high-precision orbit
  using orbit_values = typename stored_type::values_type;
  using relative_orbit = perturbation_orbit<OrbitType, DeltaType, orbit_values>;

  // A reference orbit that can be used after the view has changed
  struct shared_reference {
    std::shared_ptr<const orbit_values> values; // Never changes
    DeltaType delta;    // Relative to the center of the view
    radius_type radius; // The distance to the corner of the view
    bool complete;      // It escaped or ended at its period
  };

  // Changes the view, reusing the current reference orbit if possible, which is
  // fast. `delta` is the distance from the previous center, `max_delta` is the
  // position of the corner of the view, and `init` is the orbit of its center.
  // Not threadsafe.
  void new_view(DeltaType delta, DeltaType max_delta,
                const HighPrecisionReferenceOrbit &init, int max_iterations,
                std::atomic<bool> &stop) {
    stop_orbits_thread();
    shared.reset();

    if (latest)
      latest->delta = latest->delta - delta;

    // The distance to the corner of the view
    const radius_type radius = numbers::normalize(
        number_cast<radius_type>(magnitude(max_delta)));

    // Heuristically, the previous reference orbit is suitable if it
    // - is within the current view
    // - has escaped, is sufficiently long, or ends at its period
    // - is sufficiently precise
    const bool reuse =
        latest && numbers::norm(latest->delta) <= numbers::norm(max_delta) &&
        (has_escaped(*latest) || latest->orbit.size() >= max_iterations ||
         latest->orbit.is_period(radius)) &&
        latest->parts >= get_parts(with_precision(init, radius));

    if (!reuse) {
      auto reference = calculate(init, max_iterations, radius, stop);
      // If we were stopped, we still have the old orbit for the next view
      if (stop)
        return;
      latest = std::move(reference);
    }

    in_use = {latest};
    current = latest.get();

    // Do this before starting the thread, which changes `latest`. Copy `delta` because
    // the next view changes it.
    shared = {std::shared_ptr<const orbit_values>(latest, &latest->orbit),
              latest->delta, radius,
              has_escaped(*latest) || latest->orbit.is_period(radius)};

    orbits_thread = std::async([this, init, max_iterations, radius, reuse] {
      update_orbits(init, max_iterations, radius, reuse);
    });
  }

  ~orbit_manager() { stop_orbits_thread(); }

  // The reference orbit that the current view started with, or nothing if new_view()
  // was stopped. Must not be called at the same time as new_view().
  const std::optional<shared_reference> &get_shared_reference() const {
    return shared;
  }

  // Returns the orbit for the point `delta` (relative to the center).
  // Threadsafe.
  relative_orbit lookup(const DeltaType &delta) const {
    const reference_orbit &reference = *current;
    return {reference.orbit, delta - reference.delta};
  }

  // Calls fn(orbit, delta), where `delta` is the position of the current
  // reference orbit relative to the center. Threadsafe.
  template <typename Fn> void with_reference(Fn fn) const {
    const reference_orbit &reference = *current;
    const orbit_values &values = reference.orbit;
    fn(values, reference.delta);
  }

private:
  // The best reference orbit for the next view. This could be longer than
  // `current`.
  reference_ptr latest;

  // The reference orbit for the current view, which is in `in_use`.
  std::atomic<const reference_orbit *> current = nullptr;

  // All of the reference orbits that lookup() has returned for this view
  std::vector<reference_ptr> in_use;

  std::optional<shared_reference> shared;

  std::atomic<bool> stop_thread = false;
  std::future<void> orbits_thread;

  void stop_orbits_thread() {
    if (orbits_thread.valid()) {
      stop_thread = true;
      orbits_thread.wait();
      stop_thread = false;
    }
  }

  // Limits the precision of an orbit to what's needed by a view
  static HighPrecisionReferenceOrbit
  with_precision(HighPrecisionReferenceOrbit orbit, const radius_type &radius) {
    // At least as many as numbers::valid_precision(). They are needed for the
    // position of each pixel, and because errors accumulate.
    constexpr int extra_bits = 100;
    if constexpr (requires { orbit.set_precision(0); })
      orbit.set_precision(extra_bits - numbers::normalize(radius).exponent());
    return orbit;
  }

  // The size of the numbers, or 0 if it can't be changed
  static int get_parts(const HighPrecisionReferenceOrbit &orbit) {
    if constexpr (requires { orbit.get_parts(); })
      return orbit.get_parts();
    else
      return 0;
  }

  // An upper bound on |c|, that can't underflow
  static auto magnitude(const DeltaType &c) {
    auto abs = [](const auto &x) { return x < decltype(x)(0) ? -x : x; };
    return abs(c.real()) + abs(c.imag());
  }

  static bool has_escaped(const reference_orbit &reference) {
    return escaped(
        reference.orbit[static_cast<int>(reference.orbit.size()) - 1]);
  }

  static reference_ptr calculate(const HighPrecisionReferenceOrbit &init,
                                 int max_iterations, const radius_type &radius,
                                 std::atomic<bool> &stop) {
    return std::make_shared<reference_orbit>(with_precision(init, radius),
                                             max_iterations, radius, stop);
  }

  // Runs in the background
  void update_orbits(const HighPrecisionReferenceOrbit &init,
                     int max_iterations, const radius_type &radius,
                     bool reused) {
    // 1) Replace the orbit from the previous view, because the next view might
    // not contain it.
    if (reused) {
      auto reference = calculate(init, max_iterations, radius, stop_thread);
      if (stop_thread)
        return;
      latest = reference;
      in_use.push_back(reference);
      current = reference.get();
    }

    // 2) If the orbit hasn't escaped, make it extra long (*2) so that we can
    // reuse it in the next view, even if that has more iterations or is smaller.
    // The current view doesn't need this, so do it last. Extend a copy because
    // this isn't threadsafe.
    const radius_type next_radius = radius * radius_type(1.0 / 16);
    if (latest->parts < get_parts(with_precision(init, next_radius))) {
      auto reference = calculate(init, max_iterations, next_radius, stop_thread);
      if (!stop_thread)
        latest = std::move(reference);
      return;
    }
    // Copying an orbit that's already too long would also use too much memory
    if (has_escaped(*latest) || latest->orbit.size() >= max_spare_iterations)
      return;
    auto longer = std::make_shared<reference_orbit>(*latest);
    longer->orbit.extend(
        static_cast<int>(std::min<std::int64_t>(std::int64_t(max_iterations) * 2,
                                                max_spare_iterations)),
        next_radius, stop_thread);
    // If it was cut short then the next view couldn't reuse it, so keep the
    // orbit that we already have.
    if (!stop_thread &&
        (has_escaped(*longer) || longer->orbit.size() >= max_iterations ||
         longer->orbit.is_period(next_radius)))
      latest = std::move(longer);
  }
};

} // namespace mandelbrot
