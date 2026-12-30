// Selects the implementation for each power. See shallow_clone_impl.hpp.

#include "shallow_clone.hpp"

namespace fractals::detail {
// Defined in shallow_clone_*.cpp
template <int Power>
std::optional<shallow_clone> find_shallow_clone(const view_coords &coords,
                                                std::atomic<bool> &stop);
} // namespace fractals::detail

std::optional<fractals::shallow_clone>
fractals::find_shallow_clone(const view_coords &coords, int power,
                             std::atomic<bool> &stop) {
  switch (power) {
  case 2:
    return detail::find_shallow_clone<2>(coords, stop);
  case 3:
    return detail::find_shallow_clone<3>(coords, stop);
  case 4:
    return detail::find_shallow_clone<4>(coords, stop);
  case 5:
    return detail::find_shallow_clone<5>(coords, stop);
  case 6:
    return detail::find_shallow_clone<6>(coords, stop);
  case 7:
    return detail::find_shallow_clone<7>(coords, stop);
  default:
    return std::nullopt;
  }
}
