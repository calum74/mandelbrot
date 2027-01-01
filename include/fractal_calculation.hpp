/*
  The interfaces for calculating a fractal. A `fractal` creates a
  `fractal_calculation_factory`, which creates a `fractal_calculation` for each
  image. See test/circle.cpp for how to implement them.
*/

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

  // Calculates the depth of the pixel (x,y), or 0 if it's in the set. Threadsafe.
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

  // The average number of iterations of the points calculated so far, where
  // points that don't escape count as 0. Returns 0 if this isn't implemented.
  virtual double average_iterations() const;

  // How many of average_iterations() weren't calculated individually, because they
  // were skipped by an approximation or shared with the rest of a tile.
  virtual double average_skipped() const;

  // Prepares to calculate an image that is w x h pixels, for example by
  // calculating a reference orbit. Returns early if `stop` is set.
  virtual void initialize(const view_coords &c, int w, int h,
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
  Creates the calculation for each image of a fractal.
*/
class fractal_calculation_factory {
public:
  virtual ~fractal_calculation_factory() = default;

  virtual std::string name() const = 0;

  virtual std::string family() const = 0;

  // Creates and initializes the calculation of an image that is w x h pixels.
  // This can return the same object as last time, in order to reuse its reference
  // orbit, so the previous calculation must have finished.
  virtual std::shared_ptr<fractal_calculation>
  create(const view_coords &c, int w, int h, std::atomic<bool> &stop) const = 0;

  // Retrieve the initial coordinates for this fractal.
  virtual view_coords initial_coords() const = 0;

  // Queries whether the given coordinates are valid for this fractal type.
  virtual bool valid_for(const view_coords &c) const = 0;

  // The value of n if this fractal is z -> z^n + c, otherwise 0.
  virtual int power() const { return 0; }
};

} // namespace fractals
