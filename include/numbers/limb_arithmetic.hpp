/*
  Arithmetic on unsigned multi-word integers, used to implement
  high_precision_real.

  Numbers are arrays of 64-bit limbs, least-significant limb first. (Note that
  this is the opposite order to high_precision_real.) Unless stated otherwise,
  output arrays must not overlap input arrays.
*/

#pragma once

#include <cstdint>

#if defined _MSC_VER
#include <intrin.h>
#if defined _M_ARM64
#pragma intrinsic(__umulh)
#else
#pragma intrinsic(_umul128)
#endif
#endif

namespace numbers::detail
{
  using limb = std::uint64_t;

  // Returns the low limb of a*b, and stores the high limb in `high`.
  inline limb mul_wide(limb a, limb b, limb &high)
  {
#if defined _MSC_VER
#if defined _M_ARM64
    high = __umulh(a, b);
    return a * b;
#else
    return _umul128(a, b, &high);
#endif
#else
    __uint128_t m = (__uint128_t)a * b;
    high = m >> 64;
    return m;
#endif
  }

  // Returns a+b+carry. `carry` must be 0 or 1, and is updated.
  inline limb add_carry(limb a, limb b, limb &carry)
  {
    limb s = a + b;
    limb c = s < a;
    limb r = s + carry;
    carry = c | (r < s);
    return r;
  }

  // Returns a-b-borrow. `borrow` must be 0 or 1, and is updated.
  inline limb sub_borrow(limb a, limb b, limb &borrow)
  {
    limb d = a - b;
    limb c = a < b;
    limb r = d - borrow;
    borrow = c | (d < borrow);
    return r;
  }

  // r[0..n) += a[0..n) * b, returning the limb carried out.
  inline limb limbs_addmul(limb *r, const limb *a, int n, limb b)
  {
    limb carry = 0;
    for (int i = 0; i < n; ++i)
    {
      limb high;
      limb low = mul_wide(a[i], b, high);
      // This can't overflow, because (B-1)*(B-1) + 2*(B-1) = B*B-1
      low += carry;
      high += low < carry;
      r[i] += low;
      carry = high + (r[i] < low);
    }
    return carry;
  }

  // r[0..rn) += a[0..an), where rn >= an, returning the carry out.
  // r and a may be the same array.
  inline limb limbs_add(limb *r, int rn, const limb *a, int an)
  {
    limb carry = 0;
    int i = 0;
    for (; i < an; ++i)
      r[i] = add_carry(r[i], a[i], carry);
    for (; carry && i < rn; ++i)
      carry = ++r[i] == 0;
    return carry;
  }

  // r[0..an) = |a[0..an) - b[0..bn)|, where an >= bn.
  // Returns true if a < b.
  inline bool limbs_abs_diff(limb *r, const limb *a, int an, const limb *b, int bn)
  {
    limb borrow = 0;
    for (int i = 0; i < an; ++i)
      r[i] = sub_borrow(a[i], i < bn ? b[i] : 0, borrow);
    if (!borrow)
      return false;

    // Negate
    limb carry = 1;
    for (int i = 0; i < an; ++i)
      r[i] = add_carry(~r[i], 0, carry);
    return true;
  }

  // r[0..2n) = a[0..n) * b[0..n), using the quadratic algorithm.
  inline void schoolbook_mul(limb *r, const limb *a, const limb *b, int n)
  {
    for (int i = 0; i < n; ++i)
      r[i] = 0;
    for (int i = 0; i < n; ++i)
      r[n + i] = limbs_addmul(r + i, a, n, b[i]);
  }

  // The smallest number of limbs for which karatsuba_mul() subdivides.
  // Below this, the additions cost more than the multiplications they save.
  // Measured using test/bench_multiply.cpp.
  inline constexpr int karatsuba_threshold = 16;

  // The number of limbs of workspace needed by karatsuba_mul().
  // Each level uses 2h limbs, where h=ceil(n/2), then recurses to size h.
  constexpr int karatsuba_scratch_size(int n, int threshold = karatsuba_threshold)
  {
    int size = 0;
    while (n >= threshold && n >= 2)
    {
      n = (n + 1) / 2;
      size += 2 * n;
    }
    return size;
  }

  /*
    r[0..2n) = a[0..n) * b[0..n), using Karatsuba's algorithm.

    Splits a = a1*X + a0 and b = b1*X + b0, where X = 2^(64h), and calculates

      a*b = z2*X^2 + (z2 + z0 - (a1-a0)*(b1-b0))*X + z0
      z2 = a1*b1, z0 = a0*b0

    which needs 3 half-size multiplications instead of 4. This subtractive form
    is used because |a1-a0| always fits into h limbs, whereas a1+a0 may not.

    The result is exact. `scratch` must have space for
    karatsuba_scratch_size(n, threshold) limbs.
  */
  inline void karatsuba_mul(limb *r, const limb *a, const limb *b, int n,
                            limb *scratch, int threshold = karatsuba_threshold)
  {
    if (n < threshold || n < 2)
      return schoolbook_mul(r, a, b, n);

    const int h = (n + 1) / 2; // Size of the low part
    const int l = n - h;       // Size of the high part, h or h-1
    limb *next_scratch = scratch + 2 * h;

    // m = |a0-a1| * |b0-b1|, using r as temporary storage for the differences
    limb *m = scratch;
    bool negative = limbs_abs_diff(r, a, h, a + h, l);
    negative ^= limbs_abs_diff(r + h, b, h, b + h, l);
    karatsuba_mul(m, r, r + h, h, next_scratch, threshold);

    karatsuba_mul(r, a, b, h, next_scratch, threshold);
    karatsuba_mul(r + 2 * h, a + h, b + h, l, next_scratch, threshold);

    // Calculate the middle term z0 + z2 -/+ m in m, with the top limb in `top`.
    // The middle term is a0*b1 + a1*b0, so is never negative.
    limb top;
    if (negative)
    {
      top = limbs_add(m, 2 * h, r, 2 * h);
      top += limbs_add(m, 2 * h, r + 2 * h, 2 * l);
    }
    else
    {
      // m = z0 - m, which may wrap around
      limb borrow = 0;
      for (int i = 0; i < 2 * h; ++i)
        m[i] = sub_borrow(r[i], m[i], borrow);
      top = limbs_add(m, 2 * h, r + 2 * h, 2 * l) - borrow;
    }

    // r += middle * X
    limbs_add(r + h, 2 * n - h, m, 2 * h);
    if (3 * h < 2 * n) // Otherwise top=0, because the product always fits
      limbs_add(r + 3 * h, 2 * n - 3 * h, &top, 1);
  }

  // The smallest number of limbs for which high_mul() uses Karatsuba.
  // This is larger than karatsuba_threshold because high_mul() already avoids
  // almost half of the work, so there is less to be saved.
  // Measured using test/bench_multiply.cpp.
  inline constexpr int high_mul_karatsuba_threshold = 24;

  // The size of the most-significant square that high_mul() calculates using
  // Karatsuba, or 0 to only use the quadratic algorithm.
  constexpr int high_mul_square_size(int n)
  {
    return n >= high_mul_karatsuba_threshold ? 2 * n / 3 : 0;
  }

  /*
    Calculates the most-significant limbs of a[0..n) * b[0..n).

    r must have space for 2n limbs. On return, r[n-1..2n) approximates the most
    significant n+1 limbs of the product. It is never too large, and is too small
    by less than n units of r[n-1]. r[0..n-1) are unspecified.

    The partial products a[i]*b[j] with i+j < n-2 are too small to matter, so are
    skipped, leaving a triangle. The k most-significant limbs of a and b form a
    square inside this triangle which is calculated using Karatsuba, and the two
    remaining corners are calculated using the quadratic algorithm. This is faster
    than using Karatsuba to calculate the entire product.

    `scratch` must have space for karatsuba_scratch_size(k) limbs.
  */
  inline void high_mul(limb *r, const limb *a, const limb *b, int n, int k,
                       limb *scratch)
  {
    const int m = n - k;
    for (int i = 0; i < 2 * n; ++i)
      r[i] = 0;

    if (k > 0)
      karatsuba_mul(r + 2 * m, a + m, b + m, k, scratch);

    for (int i = 0; i < n; ++i)
    {
      const int begin = i < n - 2 ? n - 2 - i : 0;
      const int end = i < m ? n : m; // Exclude the square
      if (begin < end)
      {
        limb carry = limbs_addmul(r + i + begin, b + begin, end - begin, a[i]);
        limbs_add(r + i + end, 2 * n - i - end, &carry, 1);
      }
    }
  }

  // (s2,s1,s0) += a*b
  inline void add_product(limb &s0, limb &s1, limb &s2, limb a, limb b)
  {
#if defined _MSC_VER
    limb high, carry = 0;
    const limb low = mul_wide(a, b, high);
    s0 = add_carry(s0, low, carry);
    s1 = add_carry(s1, high, carry);
    s2 += carry;
#else
    // GCC is much slower using add_carry()
    __uint128_t s = (__uint128_t)s1 << 64 | s0;
    s2 += __builtin_add_overflow(s, (__uint128_t)a * b, &s);
    s0 = s;
    s1 = s >> 64;
#endif
  }

  // Whether z^2 is faster using 3 calls to high_square() than 2 to high_mul().
  // Larger sizes benefit from Karatsuba. Measured using test/bench_multiply.cpp.
  constexpr bool use_high_square(int n) { return n >= 7 && n < 100; }

  /*
    Calculates the most-significant limbs of a[0..n) * a[0..n), for n >= 2.

    The result has the same format and accuracy as high_mul(), but
    a[i]*a[j] = a[j]*a[i] is only calculated once. Each limb of the result is
    completed before the next one, so that the sum stays in registers.
  */
  inline void high_square(limb *r, const limb *a, int n)
  {
    limb s0 = 0, s1 = 0, s2 = 0; // The sum
    for (int column = n - 2; column < 2 * n - 1; ++column)
    {
      // The sum of a[i]*a[j], where i+j = column and i<j
      limb t0 = 0, t1 = 0, t2 = 0;
      int i = column < n ? 0 : column - n + 1, j = column - i;
      for (; i < j; ++i, --j)
        add_product(t0, t1, t2, a[i], a[j]);
      // Double it
      t2 = t2 << 1 | t1 >> 63;
      t1 = t1 << 1 | t0 >> 63;
      t0 <<= 1;

      if (i == j)
        add_product(t0, t1, t2, a[i], a[i]);

      limb carry = 0;
      s0 = add_carry(s0, t0, carry);
      s1 = add_carry(s1, t1, carry);
      s2 += t2 + carry;

      r[column] = s0;
      s0 = s1;
      s1 = s2;
      s2 = 0;
    }
    r[2 * n - 1] = s0;
  }
}
