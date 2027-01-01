/*
  Selects a type of number from its required precision and range.

  Instead of saying "I want a double", we can say real_number<Digits, MinExp,
  MaxExp>, where Digits is the number of bits of precision, and the exponents are
  powers of 2. The result is the smallest suitable type out of float, double, long
  double (if it's larger than a double on this platform), high_exponent_real, and
  high_precision_real, which has no exponent so needs both to be 0.
*/

#pragma once
#include <limits>
#include "high_precision_real.hpp"
#include "high_exponent_real.hpp"

namespace numbers
{
  // Implements real_number
  template <int Digits, int MinExp, int MaxExp>
  struct make_real;

  template <int Digits, int MinExp, int MaxExp>
    requires(Digits <= std::numeric_limits<float>::digits &&
             MinExp >= std::numeric_limits<float>::min_exponent &&
             MaxExp <= std::numeric_limits<float>::max_exponent)
  struct make_real<Digits, MinExp, MaxExp>
  {
    using type = float;
  };

  template <int Digits, int MinExp, int MaxExp>
    requires((Digits > std::numeric_limits<float>::digits || MinExp<std::numeric_limits<float>::min_exponent || MaxExp> std::numeric_limits<float>::max_exponent) &&
             Digits <= std::numeric_limits<double>::digits &&
             MinExp >= std::numeric_limits<double>::min_exponent and
             MaxExp <= std::numeric_limits<double>::max_exponent)
  struct make_real<Digits, MinExp, MaxExp>
  {
    using type = double;
  };

  template <int Digits, int MinExp, int MaxExp>
    requires(Digits > std::numeric_limits<double>::digits &&
             Digits <= std::numeric_limits<long double>::digits &&
             MinExp >= std::numeric_limits<long double>::min_exponent and
             MaxExp <= std::numeric_limits<long double>::max_exponent)
  struct make_real<Digits, MinExp, MaxExp>
  {
    using type = long double;
  };

  // Whether a view with radius d can use this type, so that neighbouring pixels are
  // different numbers. See also valid_precision() for high_precision_real.
  inline bool valid_precision(double d) { return d >= 1e7 * std::numeric_limits<double>::epsilon(); }

  inline double inverse(double d) { return 1 / d; }

  inline double normalize(double d) { return d; }
  inline float normalize(float f) { return f; }

  template <int Digits, int MinExp, int MaxExp>
  using real_number = typename make_real<Digits, MinExp, MaxExp>::type;

  template <int Digits>
    requires(Digits > std::numeric_limits<long double>::digits)
  struct make_real<Digits, 0, 0>
  {
    using type = high_precision_real<Digits>;
  };

  template <int Digits, int MinExp, int MaxExp>
    requires(Digits > std::numeric_limits<double>::digits && Digits <= std::numeric_limits<long double>::digits &&
             (MinExp<std::numeric_limits<long double>::min_exponent || MaxExp>
                  std::numeric_limits<long double>::max_exponent))
  struct make_real<Digits, MinExp, MaxExp>
  {
    using type = high_exponent_real<long double, int>;
  };

  template <int Digits, int MinExp, int MaxExp>
    requires(Digits <= std::numeric_limits<double>::digits &&
             (MinExp<std::numeric_limits<double>::min_exponent || MaxExp>
                  std::numeric_limits<double>::max_exponent))
  struct make_real<Digits, MinExp, MaxExp>
  {
    using type = high_exponent_real<double, int>;
  };

}
