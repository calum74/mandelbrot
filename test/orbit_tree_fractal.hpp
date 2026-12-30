// Fractals that always use the orbit_tree, for experiments and benchmarks.
// Applications should use fractal_calculation::calculate_tiles() instead.

#pragma once
#include "fractal.hpp"
#include "orbit_tree.hpp"

namespace fractals {

struct orbit_tree_settings {
  int terms = 16; // 4, 8, 12, 16 or 24
  mandelbrot::orbit_tree_options options;

  // From the last image that was calculated
  mandelbrot::orbit_tree_statistics statistics;
};

// For experiments. Not threadsafe: don't change these while calculating.
orbit_tree_settings &get_orbit_tree_settings();

// Calculates z -> z^power + c. Returns null if the power isn't supported.
const fractal *orbit_tree_fractal(int power);

} // namespace fractals
