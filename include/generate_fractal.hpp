// Creates a fractal that supports every precision, up to view_coords::precision.

#pragma once

#include "make_fractal.hpp"

namespace fractals {
    // `Fractal::precision<N>::type` is the implementation using numbers with N
    // fractional bits. See mandelbrot_generator in mandelbrot.cpp.
    template <typename Fractal>
    detail::MultiPrecisionFractal<
        typename Fractal::template precision<50>::type, typename Fractal::template precision<128>::type,
        typename Fractal::template precision<256>::type, typename Fractal::template precision<640>::type,
        typename Fractal::template precision<1024>::type, typename Fractal::template precision<1596>::type,
        typename Fractal::template precision<2048>::type, typename Fractal::template precision<4096>::type,
        typename Fractal::template precision<8192>::type, typename Fractal::template precision<16384>::type,
        typename Fractal::template precision<view_coords::precision>::type>
    generate_fractal(const char *name, const char * family) {
      return {name, family};
    }
    
    template <typename Fractal>
    auto generate_fractal(const char *name) {
      return generate_fractal<Fractal>(name, name);
    }    
}
