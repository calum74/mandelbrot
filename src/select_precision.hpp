// Runs an algorithm using a number that's precise enough for a view.

#pragma once
#include "view_coords.hpp"

#include <cmath>

namespace fractals {
namespace detail {
template <int N, int Precision, int... Precisions, typename Fn>
auto select_precision(int required, Fn &&fn) {
  if constexpr (sizeof...(Precisions) > 0) {
    if (required > Precision)
      return select_precision<N, Precisions...>(required, fn);
  }
  return fn.template operator()<N, Precision>();
}
} // namespace detail

/*
  Calls fn.operator()<Power, Precision>(), where Precision is the lowest number
  of bits that can represent points in the view.
*/
template <int Power, typename Fn>
auto select_precision(const view_coords &coords, Fn &&fn)
    -> decltype(fn.template operator()<Power, 128>()) {
  if (coords.r <= 0)
    return {};

  int required = 64 - coords.radius().ln_r() / std::log(2.0);
  return detail::select_precision<Power, 128, 256, 640, 1024, 2048, 4096, 8192,
                                  16384, view_coords::precision>(required, fn);
}

/*
  The same, but selects the power at runtime.

  Returns a default value if the power isn't supported.
*/
template <typename Fn>
auto select_precision(const view_coords &coords, int power, Fn &&fn)
    -> decltype(fn.template operator()<2, 128>()) {
  auto select = [&]<int N>() { return select_precision<N>(coords, fn); };

  switch (power) {
  case 2:
    return select.template operator()<2>();
  case 3:
    return select.template operator()<3>();
  case 4:
    return select.template operator()<4>();
  case 5:
    return select.template operator()<5>();
  case 6:
    return select.template operator()<6>();
  case 7:
    return select.template operator()<7>();
  default:
    return {};
  }
}
} // namespace fractals
