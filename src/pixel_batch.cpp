// The loop that iterates several pixels at once. See pixel_batch.hpp.

#include "pixel_batch.hpp"

namespace {
std::int64_t to_mask(bool b) { return -std::int64_t(b); }

// Four numbers that are kept in one or two registers. GCC and Clang don't always
// vectorize loops over arrays, and storing the lanes one at a time before loading
// them all is very slow.
#if defined(__GNUC__)
#if !defined(__clang__)
// Without AVX, it warns that other files could pass these types differently
#pragma GCC diagnostic ignored "-Wpsabi"
#endif
typedef double doubles [[gnu::vector_size(8 * mandelbrot::pixel_lane_count)]];
typedef std::int64_t masks [[gnu::vector_size(8 * mandelbrot::pixel_lane_count)]];

masks less(doubles a, doubles b) { return a < b; }
masks less_equal(doubles a, doubles b) { return a <= b; }
doubles choose(masks m, doubles a, doubles b) { return m ? a : b; }
#else
template <typename T> struct lanes {
  T values[mandelbrot::pixel_lane_count];
  T operator[](int i) const { return values[i]; }
  T &operator[](int i) { return values[i]; }
};
using doubles = lanes<double>;
using masks = lanes<std::int64_t>;

template <typename Result, typename Fn> Result for_lanes(Fn fn) {
  Result result;
  for (int i = 0; i < mandelbrot::pixel_lane_count; ++i)
    result[i] = fn(i);
  return result;
}

doubles operator+(const doubles &a, const doubles &b) {
  return for_lanes<doubles>([&](int i) { return a[i] + b[i]; });
}
doubles operator-(const doubles &a, const doubles &b) {
  return for_lanes<doubles>([&](int i) { return a[i] - b[i]; });
}
doubles operator*(const doubles &a, const doubles &b) {
  return for_lanes<doubles>([&](int i) { return a[i] * b[i]; });
}
doubles operator*(double a, const doubles &b) {
  return for_lanes<doubles>([&](int i) { return a * b[i]; });
}
masks operator|(const masks &a, const masks &b) {
  return for_lanes<masks>([&](int i) { return a[i] | b[i]; });
}
masks operator&(const masks &a, const masks &b) {
  return for_lanes<masks>([&](int i) { return a[i] & b[i]; });
}
masks less(const doubles &a, const doubles &b) {
  return for_lanes<masks>([&](int i) { return to_mask(a[i] < b[i]); });
}
masks less_equal(const doubles &a, const doubles &b) {
  return for_lanes<masks>([&](int i) { return to_mask(a[i] <= b[i]); });
}
doubles choose(const masks &m, const doubles &a, const doubles &b) {
  return for_lanes<doubles>([&](int i) { return m[i] ? a[i] : b[i]; });
}
#endif

static_assert(mandelbrot::pixel_lane_count == 4);

template <typename Lanes, typename T>
Lanes load(const std::array<T, mandelbrot::pixel_lane_count> &x) {
  Lanes result = {x[0], x[1], x[2], x[3]};
  return result;
}

template <typename T, typename Lanes>
void store(std::array<T, mandelbrot::pixel_lane_count> &x, const Lanes &v) {
  x = {v[0], v[1], v[2], v[3]};
}

doubles fill(double x) {
  doubles result = {x, x, x, x};
  return result;
}

bool any(const masks &m) { return (m[0] | m[1] | m[2] | m[3]) != 0; }
} // namespace

/*
  The state is copied to local variables, so that it can be kept in registers.

  Going back to the start of the reference orbit is a branch, even though it could
  use masks instead. This matters because the next value of the reference orbit
  can't be loaded until we know where it is. The processor nearly always predicts
  this correctly, so it starts the next iteration before finishing this one.
*/
template <int N, bool Extended>
int mandelbrot::pixel_lanes<N, Extended>::iterate(int limit) {
  auto er = load<doubles>(this->er), ei = load<doubles>(this->ei),
       vr = load<doubles>(this->vr), vi = load<doubles>(this->vi),
       Zr = load<doubles>(this->Zr), Zi = load<doubles>(this->Zi),
       zr = load<doubles>(this->zr), zi = load<doubles>(this->zi);
  const auto dr = load<doubles>(this->dr), di = load<doubles>(this->di),
             thresholds = load<doubles>(this->thresholds),
             pixel = fill(pixel_size), largest = fill(max_norm),
             smallest = fill(1e-280), zero = fill(0);
  const auto alive = load<masks>(this->alive);
  std::int64_t j0 = j[0], j1 = j[1], j2 = j[2], j3 = j[3];
  const auto *const values = this->values;
  const auto last = this->last;

  for (int steps = 1;; ++steps) {
    const auto x = er, y = ei, vx = vr, vy = vi;
    const std::int64_t i0 = j0, i1 = j1, i2 = j2, i3 = j3;

    doubles ax, ay; // epsilon is multiplied by this
    doubles bx, by; // The derivative is multiplied by this
    if constexpr (N == 2) {
      ax = Zr + Zr + x;
      ay = Zi + Zi + y;
      bx = zr + zr;
      by = zi + zi;
    } else {
      // (z^N - Z^N) / (z - Z) = z^(N-1) + z^(N-2).Z + ... + Z^(N-1)
      auto px = zr, py = zi; // A power of z
      ax = zr + Zr;
      ay = zi + Zi;
      for (int k = 2; k < N; ++k) {
        const auto qx = px * zr - py * zi, qy = px * zi + py * zr;
        const auto sx = ax * Zr - ay * Zi + qx, sy = ax * Zi + ay * Zr + qy;
        px = qx;
        py = qy;
        ax = sx;
        ay = sy;
      }
      bx = double(N) * px;
      by = double(N) * py;
    }
    er = ax * x - ay * y + dr;
    ei = ax * y + ay * x + di;
    vr = bx * vx - by * vy + pixel;
    vi = bx * vy + by * vx;

    const auto &Z0 = values[++j0], &Z1 = values[++j1], &Z2 = values[++j2],
               &Z3 = values[++j3];
    Zr = doubles{Z0.real(), Z1.real(), Z2.real(), Z3.real()};
    Zi = doubles{Z0.imag(), Z1.imag(), Z2.imag(), Z3.imag()};
    zr = Zr + er;
    zi = Zi + ei;
    const auto norms = zr * zr + zi * zi, epsilon_norms = er * er + ei * ei;

    // Go back to the start of the reference orbit if that's closer, or at the end
    const auto closer = less(norms, epsilon_norms);
    if (any(closer) || j0 == last || j1 == last || j2 == last || j3 == last)
        [[unlikely]] {
      const auto rebase = closer | masks{to_mask(j0 == last), to_mask(j1 == last),
                                         to_mask(j2 == last), to_mask(j3 == last)};
      er = choose(rebase, zr, er);
      ei = choose(rebase, zi, ei);
      Zr = choose(rebase, zero, Zr);
      Zi = choose(rebase, zero, Zi);
      j0 &= ~rebase[0];
      j1 &= ~rebase[1];
      j2 &= ~rebase[2];
      j3 &= ~rebase[3];
    }

    auto unusual = less(largest, norms) | less_equal(norms, thresholds) |
                   less(norms, smallest);
    // Only stop if there's really a step. Often there isn't, because steps don't
    // start at every iteration, and stopping takes longer than several
    // iterations.
    const auto linear =
        less_equal(epsilon_norms, linear_norm * (Zr * Zr + Zi * Zi));
    if (any(linear)) [[unlikely]] {
      const std::int64_t js[] = {j0, j1, j2, j3};
      for (int i = 0; i < Lanes; ++i)
        if (linear[i] && steps_table->has_step(
                             static_cast<int>(js[i]),
                             std::abs(er[i]) + std::abs(ei[i]), max_deltas[i]))
          unusual[i] = -1;
    }
    if constexpr (Extended)
      unusual = unusual | less(choose(less(er, zero), zero - er, er) +
                                   choose(less(ei, zero), zero - ei, ei),
                               fill(min_epsilon));
    unusual = unusual & alive;
    if (any(unusual) || steps >= limit) {
      store(this->er, er);
      store(this->ei, ei);
      store(this->vr, vr);
      store(this->vi, vi);
      store(this->Zr, Zr);
      store(this->Zi, Zi);
      store(this->zr, zr);
      store(this->zi, zi);
      store(this->norms, norms);
      store(event, unusual);
      store(old_er, x);
      store(old_ei, y);
      store(old_vr, vx);
      store(old_vi, vy);
      j = {j0, j1, j2, j3};
      old_j = {i0, i1, i2, i3};
      return steps;
    }
  }
}

template <int N, bool Extended>
int mandelbrot::pixel_lanes<N, Extended>::iterate_directly(int limit) {
  for (int steps = 1;; ++steps) {
    old_er = er;
    old_ei = ei;
    old_vr = vr;
    old_vi = vi;

    for (int i = 0; i < Lanes; ++i) {
      const double x = er[i], y = ei[i];
      double px = x, py = y; // z^(N-1)
      for (int k = 2; k < N; ++k) {
        const double qx = px * x - py * y;
        py = px * y + py * x;
        px = qx;
      }
      const double vx = vr[i], vy = vi[i];
      vr[i] = N * (px * vx - py * vy) + pixel_size;
      vi[i] = N * (px * vy + py * vx);
      const double zx = px * x - py * y + cr[i], zy = px * y + py * x + ci[i];
      er[i] = zx;
      ei[i] = zy;
      norms[i] = zx * zx + zy * zy;
    }

    std::int64_t any = 0;
    for (int i = 0; i < Lanes; ++i) {
      const std::int64_t unusual = to_mask(norms[i] > max_norm) |
                                   to_mask(norms[i] <= thresholds[i]) |
                                   to_mask(norms[i] < 1e-280);
      event[i] = unusual & alive[i];
      any |= event[i];
    }
    if (any || steps >= limit) {
      zr = er;
      zi = ei;
      return steps;
    }
  }
}

template struct mandelbrot::pixel_lanes<2, false>;
template struct mandelbrot::pixel_lanes<2, true>;
template struct mandelbrot::pixel_lanes<3, false>;
template struct mandelbrot::pixel_lanes<3, true>;
template struct mandelbrot::pixel_lanes<4, false>;
template struct mandelbrot::pixel_lanes<4, true>;
template struct mandelbrot::pixel_lanes<5, false>;
template struct mandelbrot::pixel_lanes<5, true>;
template struct mandelbrot::pixel_lanes<6, false>;
template struct mandelbrot::pixel_lanes<6, true>;
template struct mandelbrot::pixel_lanes<7, false>;
template struct mandelbrot::pixel_lanes<7, true>;
