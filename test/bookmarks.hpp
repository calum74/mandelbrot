// Reads the bookmarks of mandelbrot-qt, for benchmarks.

#pragma once

#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "registry.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using bookmark = std::map<std::string, std::string>;

// Just enough to read a list of objects containing strings and numbers
inline std::vector<bookmark> read_bookmarks(std::istream &is) {
  std::vector<bookmark> result;
  std::string key;
  bool have_key = false;
  auto value = [&](const std::string &s) {
    if (have_key)
      result.back()[key] = s;
    else
      key = s;
    have_key = !have_key;
  };
  for (char ch; is >> ch;) {
    if (ch == '{')
      result.emplace_back();
    else if (ch == '"') {
      std::string s;
      std::getline(is, s, '"');
      value(s);
    } else if (std::isdigit(ch) || ch == '-') {
      std::string s(1, ch);
      while (is && std::string("0123456789+-.eE").find(is.peek()) !=
                       std::string::npos)
        s += char(is.get());
      value(s);
    }
  }
  return result;
}

inline const fractals::fractal *find_fractal(const std::string &name) {
  for (auto *f :
       {&mandelbrot_fractal, &mandelbrot3_fractal, &mandelbrot4_fractal,
        &mandelbrot5_fractal, &mandelbrot6_fractal, &mandelbrot7_fractal})
    if (f->name() == name)
      return f;
  return nullptr;
}

inline fractals::view_coords get_coords(bookmark &b) {
  fractals::view_coords coords;
  std::stringstream(b["Re"]) >> coords.x;
  std::stringstream(b["Im"]) >> coords.y;
  std::stringstream(b["Radius"]) >> coords.r;
  coords.max_iterations = std::atoi(b["Iterations"].c_str());
  return coords;
}
