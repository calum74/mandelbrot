// The position and colours of a view as text, for saving it in a file.

#pragma once
#include <string>
#include <iostream>
#include "shader_parameters.hpp"

namespace fractals {

// View parameters completely determine the image (except for the screen dimensions)
struct view_parameters {
  std::string x, y, r; // As decimal numbers, see view_coords
  int max_iterations;
  double rotation = 0; // In degrees, see view_coords::rotation
  int depth_offset = 0; // See view_coords::depth_offset
  std::string algorithm; // The name of the fractal
  std::string title; // User-defined string

  shader_parameters shader;
};

// Each line contains a name and a value. Unknown names are ignored.
std::istream &operator>>(std::istream &is, view_parameters &params);
std::ostream &operator<<(std::ostream &is, const view_parameters &params);
} // namespace fractals
