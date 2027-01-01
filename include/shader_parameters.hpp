// The settings of a `shader`, which are saved in bookmarks.

#pragma once

namespace fractals {

/*
    Options that control the rendering of the fractal.
*/
struct shader_parameters {
  int colour_scheme = 168; // Any integer used to seed the random number generator
  double colour_gradient = 30; // Iterations per colour
  double colour_offset = 0;    // Added to the position in the palette
  bool auto_gradient = true;   // See shader::maybeUpdateRange()

  // The brightness is ambient_brightness, plus up to source_brightness depending on
  // the angle between the surface and the light
  bool shading = true;
  double ambient_brightness = 0.8;
  double source_brightness = 1.3;
  double source_direction_radians = 0.70 * 2 * 3.14;   // 0 to 2π
  double source_elevation_radians = 0.75 * 0.5 * 3.14; // 0 to π/2 (overhead)
};
} // namespace fractals
