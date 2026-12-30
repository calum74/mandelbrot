#pragma once
#include "orbit.hpp"
#include <future>
#include <memory>

namespace mandelbrot {

/*
The orbit manager calculates the reference orbit of each view.

The reference orbit has a high precision, so can take a long time to calculate.
In order to keep the UI responsive, when the view changes we carry on using the
previous reference orbit if possible, and calculate a new one in the background.
*/
template <complex OrbitType, complex DeltaType,
          IteratedOrbit HighPrecisionReferenceOrbit>
class orbit_manager {
  using stored_type =
      stored_bilinear_orbit<OrbitType, HighPrecisionReferenceOrbit>;

  struct reference_orbit {
    reference_orbit(const HighPrecisionReferenceOrbit &init, int max_iterations,
                    std::atomic<bool> &stop)
        : delta{}, orbit{init, max_iterations, stop} {}

    DeltaType delta; // Relative to the center of the view
    stored_type orbit;
  };

  using reference_ptr = std::shared_ptr<reference_orbit>;

public:
  // These don't depend on the type of the high-precision orbit
  using orbit_values = typename stored_type::values_type;
  using relative_orbit = perturbation_orbit<OrbitType, DeltaType, orbit_values>;

  // Changes the view, reusing the current reference orbit if possible, which is
  // fast. `delta` is the distance from the previous center, `max_delta` is the
  // position of the corner of the view, and `init` is the orbit of its center.
  // Not threadsafe.
  void new_view(DeltaType delta, DeltaType max_delta,
                const HighPrecisionReferenceOrbit &init, int max_iterations,
                std::atomic<bool> &stop) {
    stop_orbits_thread();

    if (latest)
      latest->delta = latest->delta - delta;

    // Heuristically, the previous reference orbit is suitable if it
    // - is within the current view
    // - has escaped, or is sufficiently long
    const bool reuse =
        latest && numbers::norm(latest->delta) <= numbers::norm(max_delta) &&
        (has_escaped(*latest) || latest->orbit.size() >= max_iterations);

    if (!reuse) {
      auto reference = calculate(init, max_iterations, stop);
      // If we were stopped, we still have the old orbit for the next view
      if (stop)
        return;
      latest = std::move(reference);
    }

    in_use = {latest};
    current = latest.get();

    orbits_thread = std::async([this, init, max_iterations, reuse] {
      update_orbits(init, max_iterations, reuse);
    });
  }

  ~orbit_manager() { stop_orbits_thread(); }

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

  std::atomic<bool> stop_thread = false;
  std::future<void> orbits_thread;

  void stop_orbits_thread() {
    if (orbits_thread.valid()) {
      stop_thread = true;
      orbits_thread.wait();
      stop_thread = false;
    }
  }

  static bool has_escaped(const reference_orbit &reference) {
    return escaped(
        reference.orbit[static_cast<int>(reference.orbit.size()) - 1]);
  }

  static reference_ptr calculate(const HighPrecisionReferenceOrbit &init,
                                 int max_iterations, std::atomic<bool> &stop) {
    return std::make_shared<reference_orbit>(init, max_iterations, stop);
  }

  // Runs in the background
  void update_orbits(const HighPrecisionReferenceOrbit &init,
                     int max_iterations, bool reused) {
    // 1) Replace the orbit from the previous view, because the next view might
    // not contain it.
    if (reused) {
      auto reference = calculate(init, max_iterations, stop_thread);
      if (stop_thread)
        return;
      latest = reference;
      in_use.push_back(reference);
      current = reference.get();
    }

    // 2) If the orbit hasn't escaped, make it extra long (*2) so that we can
    // reuse it in the next view, even if that has more iterations. The current
    // view doesn't need this, so do it last. Extend a copy because this isn't
    // threadsafe.
    if (has_escaped(*latest))
      return;
    auto longer = std::make_shared<reference_orbit>(*latest);
    longer->orbit.extend(max_iterations * 2, stop_thread);
    if (!stop_thread)
      latest = std::move(longer);
  }
};

} // namespace mandelbrot
