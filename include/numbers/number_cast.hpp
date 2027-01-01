// Conversions between all types of numbers, using number_cast<To>(from).

#pragma once
#include "number_traits.hpp"

namespace numbers
{
  // Specialize this to implement a conversion
  template <typename To, typename From>
  struct number_cast_t;

  // The result is rounded or truncated if `To` is less precise. It can underflow.
  template <number To, number From>
  To number_cast(const From & from) { return number_cast_t<To, From>::cast(from); }

  template<native_floating_point To, real From>
  struct number_cast_t<To, From>
  {
    static To cast(const From &from) { return to_double(from); }
  };
} // namespace numbers
