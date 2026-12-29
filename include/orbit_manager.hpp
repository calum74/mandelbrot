#pragma once
#include "orbit.hpp"
#include "rendering_sequence.hpp"
#include <future>
#include <memory>

namespace mandelbrot {

/*
The orbit manager is used to compute a group of reference orbits.

In order to keep the UI responsive, it computes reference orbits in the
background, and automatically selects the best reference orbit. As more orbits
are computed, so better and better reference orbits are returned.

A "better" reference orbit is closer to the point being computed, so is likely
to be able to skip more iterations.
*/
template <complex OrbitType, complex DeltaType, complex TermType,
          std::size_t Terms, int TermPrecision1, int TermPrecision2,
          IteratedOrbit HighPrecisionReferenceOrbit>
class orbit_manager {

  using cluster_type = taylor_series_cluster<OrbitType, DeltaType, TermType,
                                             HighPrecisionReferenceOrbit, Terms,
                                             TermPrecision1, TermPrecision2>;

  using primary_orbit_type = typename cluster_type::primary_orbit_type;

  using secondary_orbit_type = typename cluster_type::secondary_orbit_type;
  using relative_orbit = typename cluster_type::relative_orbit;

  struct secondary_orbit {
    secondary_orbit(DeltaType delta, secondary_orbit_type &&orbit)
        : delta(delta), orbit(std::move(orbit)) {}
    DeltaType delta;
    secondary_orbit_type orbit;
    std::atomic<int> iterations_skipped_cache = 0;
  };

  using secondary_reference_type =
      typename cluster_type::secondary_reference_type;

private:
  // Calculates an orbit relative to the primary orbit.
  static std::shared_ptr<secondary_orbit>
  make_series(const primary_orbit_type &primary, DeltaType delta,
              int max_iterations, bool bilinear, std::atomic<bool> &stop) {
    auto series = std::make_shared<secondary_orbit>(
        delta, secondary_orbit_type{secondary_reference_type{primary, delta},
                                    max_iterations, stop});
    if (bilinear && !stop)
      series->orbit.create_bilinear_table();
    return series;
  }

  // Seeds the orbit_manager completely from scratch.
  // In this case, the entire reference orbit needs to be computed
  // and the series for this orbit. This could be a bit slow.
  // Returns the reference orbit, or null if stopped.
  // Not threadsafe
  std::unique_ptr<primary_orbit_type>
  initialize(const HighPrecisionReferenceOrbit &init, int max_iterations,
             std::atomic<bool> &stop) {

    auto new_primary =
        std::make_unique<primary_orbit_type>(init, max_iterations, stop);
    if (stop)
      return nullptr;

    auto series = make_series(*new_primary, DeltaType{}, max_iterations,
                              bilinear, stop);
    if (stop)
      return nullptr;

    orbit_storage.clear();
    primary_series = std::move(series);
    return new_primary;
  }

public:
  // Starts the orbit manager by reusing the current reference orbit. This
  // is fast. delta is the delta from the previous center. `use_bilinear` is
  // whether to create tables to skip more iterations. Not threadsafe
  void new_view(DeltaType delta, DeltaType maxDelta, int maxSecondaryOrbits,
                const HighPrecisionReferenceOrbit &init, int max_iterations,
                std::atomic<bool> &stop, bool use_bilinear = false) {

    try_stop_orbits_thread();
    bilinear = use_bilinear;

    // Determine whether the previous reference orbit is suitable as a temporary
    // reference orbit. Heuristically, the orbit
    // - must be within the current view
    // - has escaped, or
    // - has not escaped, and is sufficiently long
    std::unique_ptr<primary_orbit_type> new_primary;
    if (!primary_series ||
        numbers::norm(primary_series->delta - delta) >
            numbers::norm(maxDelta) ||
        (!escaped(primary_series->orbit[static_cast<int>(primary_series->orbit.size()) - 1]) &&
         primary_series->orbit.size() < max_iterations)) {
      // Unfortunately, recycling the primary orbit isn't always feasible
      // std::cout << "Info: synchronously recalculating primary orbit\n";
      new_primary = initialize(init, max_iterations, stop);
      if (!new_primary) {
        // We still have the old orbit, but the center has moved
        if (primary_series)
          primary_series->delta = primary_series->delta - delta;
        return;
      }
      delta = DeltaType{0};
    }

    // In case this was off when the orbit was calculated
    if (bilinear)
      primary_series->orbit.create_bilinear_table();

    orbit_storage.clear();
    orbit_storage.push_back(primary_series);

    auto new_primary_series = std::make_shared<secondary_orbit>(
        primary_series->delta - delta, std::move(primary_series->orbit));
    orbit_storage.push_back(new_primary_series);

    std::vector<std::atomic<secondary_orbit *>> new_lookup(
        maxSecondaryOrbits == 0 ? 1 : maxSecondaryOrbits * maxSecondaryOrbits);

    primary_series = new_primary_series;
    std::fill(new_lookup.begin(), new_lookup.end(), new_primary_series.get());

    orbit_lookup.swap(new_lookup);

    this->max_delta = maxDelta;
    lookup_width = maxSecondaryOrbits;
    lookup_height = maxSecondaryOrbits;

    orbits_thread = std::async(
        [init, max_iterations, primary = std::move(new_primary), this]() mutable {
          thread_fn(init, std::move(primary), max_iterations,
                    stop_orbits_thread);
        });
  }

  ~orbit_manager() { try_stop_orbits_thread(); }

private:
  void try_stop_orbits_thread() {
    if (orbits_thread.valid()) {
      stop_orbits_thread = true;
      orbits_thread.wait();
      stop_orbits_thread = false;
    }
  }

  std::atomic<bool> stop_orbits_thread;
  std::future<void> orbits_thread;

  // This is a "slow" function that is intended to be in a thread and
  // gradually populates the orbits. In the meantime, the orbit manager is
  // fully usable but may return a slightly less optimals orbits (=slower)
  // until the orbits are fully populated.
  //
  // init is the true reference orbit at the center of the image
  // primary is the stored values of init, if we already have them, or null
  // maxDelta is the maximum delta we are expecting (in the positive
  // direction) maxSecondary orbits maximum number of secondary orbits we
  // should compute.
  //
  // For now, only one thread function is available.
  // Threadsafe in one thread
  void thread_fn(const HighPrecisionReferenceOrbit &init,
                 std::unique_ptr<primary_orbit_type> primary,
                 int max_iterations, std::atomic<bool> &stop) {

    // 1) Compute new primary reference orbit, unless it's already in use
    if (!primary) {
      primary = std::make_unique<primary_orbit_type>(init, max_iterations, stop);
      if (stop)
        return;

      auto series =
          make_series(*primary, DeltaType{}, max_iterations, bilinear, stop);
      if (stop)
        return;

      primary_series = series;
      orbit_storage.push_back(series);
      std::fill(orbit_lookup.begin(), orbit_lookup.end(), series.get());
    }

    // 2) Populate secondary reference orbits
    make_secondary_orbits(*primary, max_iterations, stop);

    // 3) If the primary orbit hasn't escaped, make it extra long (*2) so that we
    // can recycle it in the next view, even if that has more iterations. The
    // current view doesn't need this, so do it last.
    if (stop || escaped((*primary)[static_cast<int>(primary->size()) - 1]))
      return;

    primary->extend(max_iterations * 2, stop);
    if (stop)
      return;

    auto series =
        make_series(*primary, DeltaType{}, max_iterations * 2, bilinear, stop);
    if (!stop)
      primary_series = std::move(series);
  }

  void make_secondary_orbits(const primary_orbit_type &primary,
                             int max_iterations, std::atomic<bool> &stop) {
    if (lookup_width == 0 || lookup_height == 0)
      return;

    fractals::rendering_sequence rs(lookup_width, lookup_height, 16);
    int x, y, stride;
    bool stride_changed;
    while (!stop && rs.next(x, y, stride, stride_changed)) {
      // Construct a new orbit at the center of the cell (x,y).
      // The grid covers -max_delta to max_delta, see lookup().
      using DeltaReal = typename DeltaType::value_type;
      DeltaType orbit_delta{
          max_delta.real() *
              number_cast<DeltaReal>(2.0 * (x + 0.5) / lookup_width - 1.0),
          max_delta.imag() *
              number_cast<DeltaReal>(2.0 * (y + 0.5) / lookup_height - 1.0)};

      auto series = make_series(primary, orbit_delta, max_iterations, bilinear,
                                stop);
      if (stop)
        return;
      orbit_storage.push_back(series);

      for (int j = 0; j < stride && y + j < lookup_height; ++j)
        for (int i = 0; i < stride && i + x < lookup_width; ++i) {
          orbit_lookup[x + i + (y + j) * lookup_width] = series.get();
        }
    }
  }

public:
  // Returns the orbit for the point delta (relative to the center)
  // The orbit has already been fast-forwarded.
  // Threadsafe
  relative_orbit lookup(DeltaType delta, int max_iterations, bool allow_skip) const {
    // Find the cell corresponding to delta
    int x = 0.5 * lookup_width *
            (1.0 + number_cast<double>(delta.real() / max_delta.real()));
    int y = 0.5 * lookup_height *
            (1.0 + number_cast<double>(delta.imag() / max_delta.imag()));

    if (x >= lookup_width)
      x = lookup_width - 1;
    if (x < 0)
      x = 0;
    if (y >= lookup_height)
      y = lookup_height - 1;
    if (y < 0)
      y = 0;

    // Threadsafe because we are doing an atomic read of the orbit_lookup.
    // The underlying objects are guaranteed to be valid.
    auto index = x + y * lookup_width;
    assert(index >= 0);
    assert(index < orbit_lookup.size());
    secondary_orbit *local_reference = orbit_lookup.at(x + y * lookup_width);

    int skipped = local_reference->iterations_skipped_cache;
    auto result = local_reference->orbit.make_relative_orbit(
        delta - local_reference->delta, max_iterations, skipped, allow_skip);
    if(allow_skip)
      local_reference->iterations_skipped_cache = skipped;
    return result;
  }

private:
  std::shared_ptr<secondary_orbit> primary_series;

  // Only changes when orbits_thread isn't running
  bool bilinear = false;

  // How orbits are indexed
  // Orbits are stored in a grid.
  // Deltas are mapped to grid positions
  // As secondary orbits are added, they replace orbits in the grid
  std::vector<std::shared_ptr<secondary_orbit>> orbit_storage;
  std::vector<std::atomic<secondary_orbit *>> orbit_lookup;

  int lookup_width, lookup_height;
  DeltaType max_delta;
};

} // namespace mandelbrot