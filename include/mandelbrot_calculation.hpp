/*
  A single iteration of the Mandelbrot set z -> z^N + c, for orbits, for the
  distance between two orbits, and for the derivative of an orbit.

  This is a "strategy pattern" that we'll plug into the various orbital
  algorithms, so that they work for any power. See doc/theory.md.
*/

#pragma once

#include "numbers/complex_number.hpp"

namespace mandelbrot {
using namespace numbers;

// Whether the orbit certainly tends to infinity, because |z| >= 2. This only holds
// for values of c that are also within this radius.
template <complex C> bool escaped(const C &c) {
  return numbers::norm(c) >= typename C::value_type(4);
}

template <int N> struct mandelbrot_calculation;

namespace detail {
// The sum of choose(N,k) z^k e^(N-k) for k = J to N-1
template <int N, int J> struct calculate_epsilon {
  template <complex OrbitType, complex DeltaType>
  static DeltaType eval(const OrbitType &z, const DeltaType &e) {
    return choose<N, J>() * DeltaType(pow<J>(z)) * pow<N - J>(e) +
           calculate_epsilon<N, J + 1>::eval(z, e);
  }
};

template <int N> struct calculate_epsilon<N, N> {
  template <complex OrbitType, complex DeltaType>
  static DeltaType eval(const OrbitType &z, const DeltaType &e) {
    return {0, 0};
  }
};

} // namespace detail

// Any integer N >= 2 is possible
template <int N> struct mandelbrot_calculation {

  static constexpr int order = N;

  // The general form of the calculation z -> z^N + c
  template <complex C> static C step(const C &z, const C &c) {
    return pow<N>(z) + c;
  }

  // The same, using only the first n parts of each number
  template <complex C>
    requires has_variable_precision<typename C::value_type>
  static C step(const C &z, const C &c, int n) {
    const C p = pow<N>(z, n);
    return {add(p.real(), c.real(), n), add(p.imag(), c.imag(), n)};
  }

  // The distance e between two orbits after the next iteration, where z is the
  // first orbit and d is the distance between their values of c. This is
  // (z+e)^N - z^N + d, but without the rounding errors of subtracting similar
  // numbers.
  template <complex OrbitType, complex DeltaType>
  static DeltaType step_epsilon(const OrbitType &z, const DeltaType &e,
                                const DeltaType &d) {
    return d + detail::calculate_epsilon<N, 0>::eval(z, e);
  }

  // The derivative dz/dc after the next iteration. This is called B in
  // doc/theory.md.
  template <complex C> static C derivative(const C &z, const C &previous) {
    return choose<N, 1>() * pow<N - 1>(z) * previous + C{1, 0};
  }
}; // mandelbrot_calculation

} // namespace mandelbrot
