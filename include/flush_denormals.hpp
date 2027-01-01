// Makes the current thread treat denormal numbers as 0, until this is destroyed.
//
// Arithmetic on denormal numbers can be over 100 times slower. In deep views, they
// are common when squaring a tiny epsilon, but they are never significant,
// because anything that matters switches to an extended exponent long before.
//
// Does nothing on unsupported processors.

#pragma once

#if defined(__SSE2__) || defined(_M_X64)
#include <xmmintrin.h>
#endif
#include <cstdint>

namespace mandelbrot {

class flush_denormals {
public:
  flush_denormals() : previous{get()} { set(previous | flags); }
  ~flush_denormals() { set(previous); }
  flush_denormals(const flush_denormals &) = delete;
  flush_denormals &operator=(const flush_denormals &) = delete;

private:
#if defined(__SSE2__) || defined(_M_X64)
  static constexpr unsigned flags = 0x8040; // Both results and operands
  static unsigned get() { return _mm_getcsr(); }
  static void set(unsigned x) { _mm_setcsr(x); }
  unsigned previous;
#elif defined(__aarch64__) && defined(__GNUC__)
  static constexpr std::uint64_t flags = 1 << 24;
  static std::uint64_t get() {
    std::uint64_t x;
    asm volatile("mrs %0, fpcr" : "=r"(x));
    return x;
  }
  static void set(std::uint64_t x) { asm volatile("msr fpcr, %0" : : "r"(x)); }
  std::uint64_t previous;
#else
  static constexpr int flags = 0;
  static int get() { return 0; }
  static void set(int) {}
  int previous;
#endif
};

} // namespace mandelbrot
