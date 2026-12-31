/*
  Naive implementation of high-precision arithmetic in C++.

  Multiplication is quadratic for small numbers, and uses Karatsuba's algorithm
  for large numbers, see limb_arithmetic.hpp. The other algorithms are not
  particularly efficient.
*/

#pragma once

#include "limb_arithmetic.hpp"
#include "number_cast.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <type_traits>

namespace numbers
{

  /*
      A simple high-precision number implementation.
      The number of integer bits is 64 (part_type), and the number of fractional
      bits is FractionalBits.
  */
  template <int FractionalBits>
    requires(FractionalBits >= 0)
  class high_precision_real
  {
  public:
    using part_type = std::uint64_t;
    static constexpr int part_bits = sizeof(part_type) * 8; // 8 bits per byte
    static constexpr int parts = 1 + (FractionalBits + part_bits - 1) / part_bits;
    using size_type = int;

    // Initialize to 0
    high_precision_real() : sign(false), part{} {}

    // Initialize from an integer
    high_precision_real(int n) : sign(n < 0), part{}
    {
      part[0] = negative() ? -n : n;
    }

    // Initialize from another high_precision_real, truncates or pads the extra
    // bits
    template <int M>
    high_precision_real(const high_precision_real<M> &other)
        : sign(other.negative())
    {
      for (int i = 0; i < size(); ++i)
      {
        part[i] = i >= other.size() ? 0 : other[i];
      }
    }

    high_precision_real &operator*=(const high_precision_real &b)
    {
      // This could be implemented more efficiently
      return *this = *this * b;
    }

    high_precision_real(double d) : sign(d < 0)
    {
      if (negative())
        d = -d;
      for (int i = 0; i < parts; ++i)
      {
        double ip;
        d = std::modf(d, &ip);
        part[i] = ip;
        d *= std::pow(2.0, part_bits);
      }
    }

    high_precision_real &operator+=(const high_precision_real &b)
    {
      // This could be implemented more efficiently
      return *this = *this + b;
    }

    high_precision_real &operator-=(const high_precision_real &b)
    {
      // This could be implemented more efficiently
      return *this = *this - b;
    }

    double to_double() const
    {
      // Only the first 3 parts from the first one that isn't 0 can matter
      int first = 0;
      while (first < size() - 1 && !part[first])
        ++first;
      double value = 0;
      for (int i = std::min(first + 2, size() - 1); i >= first; --i)
        value = value * 0x1p-64 + part[i];
      value = std::ldexp(value, -part_bits * first);
      return negative() ? -value : value;
    }

    // Access to the parts
    // [0] is the integer component, [1:] are the fractional parts
    part_type &operator[](int i) { return part[i]; }
    const part_type &operator[](int i) const { return part[i]; }

    // The total number of parts
    constexpr size_type size() const { return parts; }

    // Get/set if the number is negative
    bool negative() const { return sign; }
    bool &negative() { return sign; }

  private:
    // The sign of the number: 0 = positive, 1 = negative
    bool sign;

    // Fixed-point binary, with part[0] representing the integer component,
    // and part[1:] representing the fractional parts
    part_type part[parts];
  };

  namespace detail
  {
    template <int N>
    void raw_lshift(const high_precision_real<N> &a,
                    high_precision_real<N> &result)
    {
      int carry = 0;
      constexpr int part_bits = high_precision_real<N>::part_bits;
      for (int i = a.size() - 1; i >= 0; --i)
      {
        int new_carry = (a[i] & (1ull << (part_bits - 1))) != 0;
        result[i] = (a[i] << 1) | carry;
        carry = new_carry;
      }
    }

    template <int N>
    void raw_rshift(const high_precision_real<N> &a,
                    high_precision_real<N> &result)
    {
      using part_type = typename high_precision_real<N>::part_type;
      constexpr int part_bits = high_precision_real<N>::part_bits;
      part_type carry = 0;
      for (int i = 0; i < a.size(); ++i)
      {
        part_type new_carry = (a[i] & 1) ? (1ull << (part_bits - 1)) : 0;
        result[i] = (a[i] >> 1) | carry;
        carry = new_carry;
      }
    }

    template <int N>
    int raw_cmp(const high_precision_real<N> &a, const high_precision_real<N> &b,
                int n = high_precision_real<N>::parts);

    template <int N>
    int cmp(const high_precision_real<N> &a, const high_precision_real<N> &b)
    {
      if (is_zero(a) && is_zero(b))
        return 0;
      if (a.negative() && !b.negative())
        return -1;
      if (!a.negative() && b.negative())
        return 1;
      return a.negative() ? -raw_cmp(a, b) : raw_cmp(a, b);
    }

    template <int N>
    void raw_add(const high_precision_real<N> &a, const high_precision_real<N> &b,
                 high_precision_real<N> &result,
                 int n = high_precision_real<N>::parts)
    {
      limb carry = 0;
      for (int i = n - 1; i >= 0; i--)
        result[i] = add_carry(a[i], b[i], carry);
    }

    // The result is truncated, and can be too small by a few units in the last
    // part. Only uses the first n parts.
    template <int N, typename Size = std::integral_constant<
                         int, high_precision_real<N>::parts>>
    void raw_mul(const high_precision_real<N> &a, const high_precision_real<N> &b,
                 high_precision_real<N> &result, Size size = {})
    {
      constexpr int max = high_precision_real<N>::parts;
      const int n = size;
      const int k = high_mul_square_size(n);

      // Convert to least-significant first
      limb x[max], y[max], product[2 * max],
          scratch[karatsuba_scratch_size(high_mul_square_size(max)) + 1];
      for (int i = 0; i < n; ++i)
      {
        x[i] = a[n - 1 - i];
        y[i] = b[n - 1 - i];
      }

      high_mul(product, x, y, n, k, scratch);

      // There are 2(n-1) fractional limbs in the product, of which we keep n-1.
      // The top limb is integer overflow.
      for (int i = 0; i < n; ++i)
        result[i] = product[2 * (n - 1) - i];
    }

    // The same, for a size that's only known at runtime. The smallest sizes are
    // much faster if the compiler knows the size.
    template <int Size, int N>
    void raw_mul_variable(const high_precision_real<N> &a,
                          const high_precision_real<N> &b,
                          high_precision_real<N> &result, int n)
    {
      if constexpr (Size <= 6 && Size <= high_precision_real<N>::parts)
      {
        if (n == Size)
          raw_mul(a, b, result, std::integral_constant<int, Size>{});
        else
          raw_mul_variable<Size + 1>(a, b, result, n);
      }
      else
        raw_mul(a, b, result, n);
    }

    // a *= b, ignoring the sign. The integer part can overflow.
    template <int N>
    void raw_mul_small(high_precision_real<N> &a, limb b)
    {
      limb carry = 0;
      for (int i = a.size() - 1; i >= 0; i--)
      {
        limb high;
        limb low = mul_wide(a[i], b, high);
        low += carry;
        carry = high + (low < carry);
        a[i] = low;
      }
    }

    // a /= b, ignoring the sign and rounding down.
    template <int N>
    void raw_div_small(high_precision_real<N> &a, std::uint32_t b)
    {
      // Halves are used because there is no portable 128-bit division
      std::uint64_t remainder = 0;
      for (int i = 0; i < a.size(); i++)
      {
        const std::uint64_t high = (remainder << 32) | (a[i] >> 32);
        const std::uint64_t low = ((high % b) << 32) | (a[i] & 0xffffffffull);
        a[i] = ((high / b) << 32) | (low / b);
        remainder = low % b;
      }
    }

    template <int N>
    int raw_cmp(const high_precision_real<N> &a, const high_precision_real<N> &b,
                int n)
    {
      for (int i = 0; i < n; ++i)
      {
        if (a[i] < b[i])
          return -1;
        if (a[i] > b[i])
          return 1;
      }
      return 0;
    }

    template <int N>
    void raw_sub(const high_precision_real<N> &a, const high_precision_real<N> &b,
                 high_precision_real<N> &result,
                 int n = high_precision_real<N>::parts)
    {
      limb borrow = 0;
      for (int i = n - 1; i >= 0; i--)
        result[i] = sub_borrow(a[i], b[i], borrow);
    }

    template <int N>
    void raw_shiftleft(const high_precision_real<N> &a, high_precision_real<N> &b,
                       int n)
    {
      using part_type = typename high_precision_real<N>::part_type;
      constexpr int part_bits = high_precision_real<N>::part_bits;
      part_type extra = 0;
      int m = n / part_bits;
      n = n % part_bits;
      for (int i = a.size() - 1; i >= 0; i--)
      {
        if (i + m < a.size())
        {
          b[i] = (a[i + m] << n) | extra;
          extra = n == 0 ? 0 : a[i + m] >> (part_bits - n);
        }
        else
          b[i] = 0;
      }
    }

    template <int N>
    void raw_shiftright(const high_precision_real<N> &a, high_precision_real<N> &b,
                        int n)
    {
      using part_type = typename high_precision_real<N>::part_type;
      part_type extra = 0;
      constexpr int part_bits = high_precision_real<N>::part_bits;
      int m = n / part_bits;
      n = n % part_bits;
      for (int i = 0; i < a.size(); i++)
      {
        if (i - m >= 0)
        {
          b[i] = a[i - m] >> n | extra;
          extra = n == 0 ? 0 : a[i - m] << (part_bits - n);
        }
        else
          b[i] = 0;
      }
    }
  } // namespace detail

  template <int N>
  high_precision_real<N> operator/(const high_precision_real<N> &a, double d)
  {
    return a * (1.0 / d);
  }

  template <int N>
  high_precision_real<N> operator/(const high_precision_real<N> &a, int n)
  {
    if (n == 2)
    {
      high_precision_real<N> result;
      detail::raw_rshift(a, result);
      result.negative() = a.negative();
      return result;
    }
    else
      return a * (1.0 / n);
  }

  template <int N>
  bool operator<(const high_precision_real<N> &a,
                 const high_precision_real<N> &b)
  {
    return detail::cmp(a, b) < 0;
  }

  template <int N>
  bool operator>=(const high_precision_real<N> &a,
                  const high_precision_real<N> &b)
  {
    return detail::cmp(a, b) >= 0;
  }

  template <int N>
  bool operator>=(const high_precision_real<N> &a, int b)
  {
    // TODO: Doesn't handle negative cases properly
    if (a.negative())
      return false;
    return a[0] >= b;
  }

  template <int N>
  bool operator<(const high_precision_real<N> &a, int b)
  {
    // TODO: Doesn't handle negative cases properly
    if (a.negative)
      return false;
    return a.fraction[0] < b;
  }

  template <int N>
  bool operator<=(const high_precision_real<N> &a, int b)
  {
    // TODO: Doesn't handle negative cases properly
    if (a.negative())
      return true;
    if (a[0] < b)
      return true;
    if (a[0] > b)
      return false;
    for (int i = 1; i < a.size(); i++)
      if (a[i])
        return false;
    return true;
  }

  template <int N>
  high_precision_real<N> operator-(high_precision_real<N> b)
  {
    if (!is_zero(b))
      b.negative() = !b.negative();
    return b;
  }

  template <int N>
  int count_leading_zeros(const high_precision_real<N> &n)
  {
    int c = 0;
    for (int i = 0; i < n.size(); ++i, c += 64)
    {
      if (n[i])
      {
        for (std::uint64_t b = (std::uint64_t)1 << 63; b; c++, b >>= 1)
        {
          if (b & n[i])
          {
            return c;
          }
        }
      }
    }
    return c;
  }

  // Calculates 1/d.
  //
  // No longer needed: only used by the Mandeldrop and the tests.
  template <int N>
  high_precision_real<N> inverse(const high_precision_real<N> &d)
  {

    // See
    // https://en.wikipedia.org/wiki/Division_algorithm#Newton%E2%80%93Raphson_division

    // Step 1: Scale d such that it's beween 0.5 and less than 1
    // 1a, find out the number of leading zeros of b
    int m = count_leading_zeros(d) - 64;
    auto D2 = d << m; // Shift d left or right
    D2.negative() = false;

    // Step 2: Compute X = 48/17 − 32/17 × D'
    high_precision_real<N> X = high_precision_real<N>{48.0 / 17.0} -
                               D2 * high_precision_real<N>{32.0 / 17.0};
    int iterations = std::ceil(std::log2(64 * N / std::log2(17)));
    high_precision_real<N> one = 1;
    for (int i = 0; i < iterations; ++i)
    {
      X = X + X * (one - D2 * X);
    }
    auto result = X << m;
    result.negative() = d.negative();
    return result;
  }

  template <int N>
  bool operator==(const high_precision_real<N> &a,
                  const high_precision_real<N> &b)
  {
    return detail::cmp(a, b) == 0;
  }

  template <int N>
  bool is_zero(const high_precision_real<N> &a)
  {
    for (int i = 0; i < a.size(); ++i)
      if (a[i])
        return false;
    return true;
  }

  // This is much faster than multiplying two high_precision_reals. The result is
  // exact, except that it's rounded towards 0.
  template <int N>
  high_precision_real<N> operator*(const high_precision_real<N> &a, double b)
  {
    constexpr int parts = high_precision_real<N>::parts;
    constexpr int part_bits = high_precision_real<N>::part_bits;

    // |b| = mantissa * 2^exponent
    int exponent = 0;
    const auto mantissa = static_cast<detail::limb>(
        std::ldexp(std::frexp(std::abs(b), &exponent), 53));
    exponent -= 53;

    // product[0] is the overflow from the integer part
    detail::limb product[parts + 1], carry = 0;
    for (int i = parts - 1; i >= 0; --i)
    {
      detail::limb high;
      detail::limb low = detail::mul_wide(a[i], mantissa, high);
      low += carry;
      carry = high + (low < carry);
      product[i + 1] = low;
    }
    product[0] = carry;

    // Shift right by 64*whole + bits, where 0 <= bits < 64
    const int whole = (-exponent) >> 6;
    const int bits = (-exponent) & (part_bits - 1);
    auto get = [&](int i) { return i >= 0 && i <= parts ? product[i] : 0; };

    high_precision_real<N> result;
    for (int i = 0; i < parts; ++i)
    {
      const int from = i + 1 - whole;
      result[i] = get(from) >> bits;
      if (bits > 0)
        result[i] |= get(from - 1) << (part_bits - bits);
    }
    result.negative() = a.negative() != (b < 0) && !is_zero(result);
    return result;
  }

  template <int N>
  high_precision_real<N> operator*(int a, const high_precision_real<N> &b)
  {
    if (a == 2)
    {
      high_precision_real<N> result;
      detail::raw_lshift(b, result);
      result.negative() = b.negative();
      return result;
    }
    else
    {
      return high_precision_real<N>{a} * b;
    }
  }

  template <int N>
  high_precision_real<N> operator*(const high_precision_real<N> &a,
                                   const high_precision_real<N> &b)
  {
    high_precision_real<N> result;
    detail::raw_mul(a, b, result);
    result.negative() = a.negative() != b.negative();
    if (is_zero(result))
      result.negative() = false;
    return result;
  }

  template <int N>
  high_precision_real<N> operator+(const high_precision_real<N> &a,
                                   const high_precision_real<N> &b)
  {
    high_precision_real<N> result;

    if (a.negative() == b.negative())
    {
      result.negative() = a.negative();
      detail::raw_add(a, b, result);
    }
    else
    {
      int c = detail::raw_cmp(a, b);
      if (c < 0)
      {
        // a<b:
        detail::raw_sub(b, a, result);
        result.negative() = b.negative();
      }
      else if (c > 0)
      {
        // a>b
        detail::raw_sub(a, b, result);
        result.negative() = a.negative();
      }
      // else: result = 0
    }

    return result;
  }

  template <int N>
  high_precision_real<N> operator-(const high_precision_real<N> &a,
                                   const high_precision_real<N> &b)
  {
    high_precision_real<N> result;

    if (a.negative() != b.negative())
    {
      result.negative() = a.negative();
      detail::raw_add(a, b, result);
    }
    else
    {
      int c = detail::raw_cmp(a, b);
      if (c < 0)
      {
        // a<b:
        detail::raw_sub(b, a, result);
        result.negative() = !a.negative();
      }
      else if (c > 0)
      {
        // a>b
        detail::raw_sub(a, b, result);
        result.negative() = a.negative();
      }
      // else: 0
    }

    return result;
  }

  /*
    Arithmetic using only the first n parts of each number. The other parts of the
    result are 0. This is for calculations that don't need all of the precision of
    the type, because multiplication is quadratic.
  */
  template <int N>
  high_precision_real<N> multiply(const high_precision_real<N> &a,
                                  const high_precision_real<N> &b, int n)
  {
    high_precision_real<N> result;
    detail::raw_mul_variable<3>(a, b, result, n);
    result.negative() = a.negative() != b.negative() && !is_zero(result);
    return result;
  }

  // a*a, which is faster than multiply(a, a, n) unless n is large
  template <int N>
  high_precision_real<N> square(const high_precision_real<N> &a, int n)
  {
    constexpr int max = high_precision_real<N>::parts;
    high_precision_real<N> result;
    detail::limb x[max], product[2 * max];
    for (int i = 0; i < n; ++i)
      x[i] = a[n - 1 - i];
    detail::high_square(product, x, n);
    for (int i = 0; i < n; ++i)
      result[i] = product[2 * (n - 1) - i];
    return result;
  }

  // a+b, or a-b if `subtract`
  template <int N>
  high_precision_real<N> add(const high_precision_real<N> &a,
                             const high_precision_real<N> &b, int n,
                             bool subtract = false)
  {
    high_precision_real<N> result;
    const bool b_negative = b.negative() != subtract;
    if (a.negative() == b_negative)
    {
      detail::raw_add(a, b, result, n);
      result.negative() = b_negative && !is_zero(result);
    }
    else if (const int c = detail::raw_cmp(a, b, n); c < 0)
    {
      detail::raw_sub(b, a, result, n);
      result.negative() = b_negative;
    }
    else if (c > 0)
    {
      detail::raw_sub(a, b, result, n);
      result.negative() = a.negative();
    }
    return result;
  }

  // Whether to choose the precision of a calculation at runtime. Small types are
  // so fast that it isn't worthwhile.
  template <typename T>
  constexpr bool has_variable_precision = false;

  template <int N>
  constexpr bool has_variable_precision<high_precision_real<N>> = N > 256;

  // The number of parts needed for this many fractional bits
  template <int N>
  constexpr int parts_needed(const high_precision_real<N> &, int bits)
  {
    constexpr int part_bits = high_precision_real<N>::part_bits;
    return std::clamp(1 + (bits + part_bits - 1) / part_bits, 3,
                      high_precision_real<N>::parts);
  }

  template <int N>
  std::ostream &operator<<(std::ostream &os, high_precision_real<N> n)
  {

    if (n.negative())
      os << '-';

    if (os.flags() & std::ios_base::hex)
    {
      os << "0x";
      // TODO: Hex mode
    }

    os << n[0] << '.';

    if (os.flags() & std::ios_base::hex)
    {
      // TODO: Hex output
      os << "<todo>";
    }
    else
    {
      int digits = (n.size() - 1) * high_precision_real<N>::part_bits *
                   0.301; // 0.301 = std::log(2) / std::log(10);

      if (digits > os.precision())
        digits = static_cast<int>(os.precision());

      // Each step gets the next 18 digits, which fit into a part
      constexpr int step = 18;
      for (int i = 0; i < digits; i += step)
      {
        n[0] = 0;
        detail::raw_mul_small(n, 1000000000000000000ull);
        auto text = std::to_string(n[0]);
        text.insert(0, step - text.size(), '0');
        os.write(text.data(), std::min(step, digits - i));
      }
    }

    return os;
  }

  // No longer needed: only used by the tests.
  template <int N>
  void make_tenth(high_precision_real<N> &tenth)
  {
    tenth.negative() = false;
    tenth[0] = 0;
    tenth[1] = 0x1999999999999999ull;
    for (int i = 2; i < tenth.size() - 1; ++i)
    {
      tenth[i] = 0x9999999999999999ull;
    }
    if (tenth.size() > 2)
      tenth[tenth.size() - 1] = 0x999999999999999aull;
  }

  // The time is proportional to the number of digits multiplied by the number of
  // parts. The result is truncated, and is accurate to about one unit in the
  // last part.
  template <int N>
  std::istream &operator>>(std::istream &is, high_precision_real<N> &n)
  {
    n = {};
    const bool negative = is.peek() == '-';
    if (negative)
      is.get();

    // All of the digits, before and after the decimal point
    std::string digits;
    auto read_digits = [&]
    {
      while (is.peek() >= '0' && is.peek() <= '9')
        digits.push_back(static_cast<char>(is.get()));
    };

    read_digits();
    int point = static_cast<int>(digits.size()); // Digits before the point
    if (is.peek() == '.')
    {
      is.get();
      read_digits();
    }
    if (is.peek() == 'e')
    {
      int power = 0;
      is.get();
      is >> power;
      // Anything outside of this range is 0 or overflows
      constexpr int max_power = 1000000;
      point += std::clamp(power, -max_power, max_power);
    }

    // The fraction, starting from the least significant digits
    constexpr int step = 9; // Must fit into 32 bits
    const int size = static_cast<int>(digits.size());
    const int begin = std::max(point, 0);
    for (int end = size; end > begin;)
    {
      const int start = std::max(begin, end - step);
      std::uint32_t value = 0, scale = 1;
      for (int i = start; i < end; ++i)
      {
        value = value * 10 + (digits[i] - '0');
        scale *= 10;
      }
      n[0] = value; // This was 0
      detail::raw_div_small(n, scale);
      end = start;
    }

    // Leading zeros in the fraction
    for (int zeros = -point; zeros > 0 && !is_zero(n); zeros -= step)
    {
      std::uint32_t scale = 1;
      for (int i = 0; i < std::min(zeros, step); ++i)
        scale *= 10;
      detail::raw_div_small(n, scale);
    }

    for (int i = 0; i < point; ++i)
      n[0] = n[0] * 10 + (i < size ? digits[i] - '0' : 0);

    n.negative() = negative;
    return is;
  }

  template <int N>
  int count_fractional_zeros(const high_precision_real<N> &n)
  {
    int c = 0;
    using part_type = typename high_precision_real<N>::part_type;
    const int part_bits = high_precision_real<N>::part_bits;
    for (int i = 1; i < n.size(); ++i, c += part_bits)
    {
      if (n[i])
      {
        for (part_type b = (part_type)1 << (part_bits - 1); b; c++, b >>= 1)
        {
          if (b & n[i])
          {
            return c;
          }
        }
      }
    }
    return 0;
  }

  template <int N>
  high_precision_real<N> operator<<(const high_precision_real<N> &n, int shift)
  {
    high_precision_real<N> result;
    result.negative() = n.negative();
    if (shift > 0)
      detail::raw_shiftleft(n, result, shift);
    else if (shift < 0)
      detail::raw_shiftright(n, result, -shift);
    else
      result = n;
    return result;
  }

  template <int N>
  high_precision_real<N> operator>>(const high_precision_real<N> &n, int shift)
  {
    return n << -shift;
  }

  template <int N>
  bool valid_precision(const high_precision_real<N> &n)
  {
    for (int i = 0; i < n.size() - 2; ++i)
    {
      if (n[i])
        return true;
    }
    // Ensure we have at least 64+32 = 96 bits
    // We must have something in the top 32-bits
    return n[n.size() - 2] & 0xffffffff00000000ull;
  }

  // No longer needed: only used by the Mandeldrop, which isn't offered by the
  // applications.
  template <int N>
  bool valid_precision_for_inverse(const high_precision_real<N> &n)
  {
    for (int i = 0; i < n.size() - 2; ++i)
    {
      if (n[i])
        return true;
    }
    // Ensure we have at least 64+48 = 112 bits
    // We must have something in the top 48-bits
    return n[n.size() - 2] & 0xffffffffff000000ull;
  }

  template <int N, int M>
  struct number_cast_t<
      high_precision_real<N>, high_precision_real<M>>
  {
    static high_precision_real<N> cast(const high_precision_real<M> &src)
    {
      return src;
    }
  };

  template <int N, native_floating_point From>
  struct number_cast_t<
      high_precision_real<N>, From>
  {
    static high_precision_real<N> cast(From src)
    {
      return {src};
    }
  };

  template <int N, non_native_floating_point From>
  struct number_cast_t<
      high_precision_real<N>, From>
  {
    static high_precision_real<N> cast(From src)
    {
      auto p = mantissa_exponent(src);
      return high_precision_real<N>{p.first}<<p.second;
    }
  };


  template <native_floating_point To, int N>
  struct number_cast_t<To, 
      high_precision_real<N>>
  {
    static To cast(const high_precision_real<N> &src)
    {
      return to_double(src);
    }
  };

  template<int N>
  double to_double(const high_precision_real<N> &src) { return src.to_double(); }

  template <int N>
  std::pair<double, int> mantissa_exponent(const high_precision_real<N> &x)
  {
    if (x[0] == 0)
    {
      int e = count_fractional_zeros(x);
      return {(double)(x << e).to_double(), -e};
    }
    else
    {
      return {x.to_double(), 0};
    }
  }

  template <int N>
  std::uint64_t *begin(high_precision_real<N> &x)
  {
    return x.begin();
  }

  template <int N>
  const std::uint64_t *begin(const high_precision_real<N> &x)
  {
    return x.begin();
  }

  template <int N>
  std::uint64_t *end(high_precision_real<N> &x)
  {
    return x.end();
  }

  template <int N>
  const std::uint64_t *end(const high_precision_real<N> &x)
  {
    return x.end();
  }

  template <int N>
  std::size_t size(const high_precision_real<N> &x)
  {
    return x.size();
  }

  template <int N>
  std::size_t int_size(const high_precision_real<N> &x)
  {
    return 1;
  }

  template <int N>
  double log(const high_precision_real<N> &n)
  {
    auto p = mantissa_exponent(n);
    return std::log(p.first) + std::log(2) * p.second;
  }

  template <int N>
  struct number_traits<high_precision_real<N>>
  {
    static constexpr bool is_number = true;
    static constexpr bool is_native = false;
    static constexpr bool is_floating_point = false;
    static constexpr bool is_real = true;
    using value_type = typename high_precision_real<N>::part_type;
  };
}

static_assert(numbers::number<numbers::high_precision_real<512>>);
static_assert(numbers::real<numbers::high_precision_real<512>>);
static_assert(numbers::fixed_point<numbers::high_precision_real<512>>);
