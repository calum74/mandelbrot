#pragma once
#include "fractal.hpp"
#include "view_coords.hpp"

#include <atomic>
#include <functional>
#include <limits>
#include <span>
#include <vector>

namespace fractals {

// The value of a point, and how much it increases per column and per row. The
// slope is NaN if it's unknown.
struct sloping_value {
  double value = 0;
  float dx = std::numeric_limits<float>::quiet_NaN();
  float dy = std::numeric_limits<float>::quiet_NaN();
};

// How to calculate the pixels in calculate_tiles()
enum class tile_method {
  // Neighbouring pixels share as many iterations as possible
  shared,
  // Each pixel is calculated separately from the beginning. This is slower, but
  // is otherwise the same, so is useful for comparison.
  separate
};

struct calculated_point {
  int x, y;
  sloping_value value;
};

/*
  The calculation of a fractal, where we can compute each (x,y) point
  independently and perhaps in parallel.

  A virtual function call per point may seem excessive, but it's usually
  negligible overhead relative to computing each point.
*/
class fractal_calculation {
public:
  using view_coords = fractals::view_coords;
  virtual ~fractal_calculation() = default;

  // Compute the point at the pixel position (x,y).
  virtual double calculate(int x, int y) const = 0;

  // As above, but also finds the slope if possible.
  virtual sloping_value calculate_slope(int x, int y) const {
    return {calculate(x, y)};
  }

  // Calculates an image one tile at a time, which can be faster than calculating
  // each point. `needed` has one element per pixel, in rows, and is 0 for pixels
  // that should be skipped. `fn` is called from several threads with the points
  // of each tile, in any order. Does nothing if `stop` is already set. Returns false
  // without calling `fn` if this isn't implemented.
  virtual bool calculate_tiles(
      std::span<const char> needed, int threads, const std::atomic<bool> &stop,
      const std::function<void(std::span<const calculated_point>)> &fn,
      tile_method method = tile_method::shared) const {
    return false;
  }

  // Gets the average number of iterations, for fractals where this makes sense.
  virtual double average_iterations() const;

  // Gets the average number of skipped iterations, for fractals where this
  // makes sense.
  virtual double average_skipped() const;

  virtual void initialize(const view_coords &c, int x, int y,
                          std::atomic<bool> &stop) = 0;

  // Moves all points by a fraction of a pixel, until the next call to
  // `initialize()`. Must not be called while calculating points.
  virtual void set_grid_shift(double x, double y) {}

  // Finds how far (in pixels) we need to move the point (x2,y2) so that it has
  // the same value as (x1,y1), because their orbits merge. Returns infinity if
  // they are unrelated, or if this isn't implemented. Ignores the grid shift.
  virtual double distance_between_matches(double x1, double y1, double x2,
                                          double y2,
                                          std::atomic<bool> &stop) const {
    return std::numeric_limits<double>::infinity();
  }
};

/*
  A fractal that can be calculated in a point-wise fashion.
*/
class fractal_calculation_factory {
public:
  virtual ~fractal_calculation_factory() = default;

  virtual std::string name() const = 0;

  virtual std::string family() const = 0;

  // Creates and initializes a new calculation.
  // Called once for each generated fractal image.
  virtual std::shared_ptr<fractal_calculation>
  create(const view_coords &c, int x, int y, std::atomic<bool> &stop) const = 0;

  // Retrieve the initial coordinates for this fractal.
  virtual view_coords initial_coords() const = 0;

  // Queries whether the given coordinates are valid for this fractal type.
  virtual bool valid_for(const view_coords &c) const = 0;

  // The value of n if this fractal is z -> z^n + c, otherwise 0.
  virtual int power() const { return 0; }
};

} // namespace fractals