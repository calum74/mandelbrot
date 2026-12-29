#pragma once
#include "numbers/radius.hpp"

#include <cstddef>
#include <cstdint>

namespace fractals {
// For reporting on what happened during rendering a view
struct calculation_metrics {
  bool last_action_was_a_scroll;

  // These metrics are always reported
  numbers::radius radius;
  double min_depth;
  double max_depth;
  double p999, p9999;
  int p9999_x, p9999_y;
  std::uint64_t points_calculated;

  // How many of `points_calculated` were copied from a symmetrical pixel
  std::uint64_t points_copied;
  std::uint64_t non_black_points;
  double seconds_per_point;

  // The maximum depth found by this calculation, even if it was interrupted.
  // 0 if no depth was found.
  double discovered_depth;

  // The range of depths in the image when the calculation finished or was
  // interrupted. This includes pixels kept from the previous view that haven't
  // been visited yet. 0 if there are no depths.
  double displayed_min_depth;
  double displayed_max_depth;

  bool fully_evaluated; // True if the calculation evaluated every point

  // These metrics are reported only on successful completion
  double average_iterations;
  double average_skipped_iterations;
  double render_time_seconds;
};
} // namespace fractals
