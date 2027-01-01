// Estimates the time remaining.

#include "calculation_progress.hpp"

std::optional<double>
fractals::estimated_seconds_remaining(const calculation_progress &p) {
  if (p.points_total == 0)
    return std::nullopt;
  if (p.points_completed >= p.points_total)
    return 0.0;
  if (p.elapsed_seconds < 0.25 || p.points_completed * 100 < p.points_total)
    return std::nullopt;

  return p.elapsed_seconds * (p.points_total - p.points_completed) /
         p.points_completed;
}
