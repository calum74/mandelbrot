// How much of an image has been calculated, for displaying a progress bar.

#pragma once
#include "numbers/radius.hpp"

#include <cstdint>
#include <optional>

namespace fractals {
// A snapshot of a calculation that may still be running
struct calculation_progress {
  bool calculating = false;

  // True if zooming, including any pauses between the steps of an animation
  bool animating = false;

  // Includes points that were filled in or reused, so that `points_completed`
  // reaches `points_total` at the end of the calculation.
  std::uint64_t points_completed = 0;
  std::uint64_t points_total = 0;

  // Time spent calculating points, excluding any initial setup
  double elapsed_seconds = 0;

  double min_depth = 0;
  double max_depth = 0;

  // The radius on display, scaled by the progress of the current zoom
  numbers::radius radius;
};

// Returns nothing if there isn't enough data for an estimate yet
std::optional<double> estimated_seconds_remaining(const calculation_progress &);
} // namespace fractals
