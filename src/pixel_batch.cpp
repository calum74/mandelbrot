// The loop that iterates several pixels at once. See pixel_batch.hpp.

#include "pixel_batch.hpp"

namespace {
std::int64_t to_mask(bool b) { return -std::int64_t(b); }
} // namespace

template <int N, bool Extended>
int mandelbrot::pixel_lanes<N, Extended>::iterate(int limit) {
  alignas(64) array epsilon_norms;
  for (int steps = 1;; ++steps) {
    old_er = er;
    old_ei = ei;
    old_vr = vr;
    old_vi = vi;
    old_j = j;

    for (int i = 0; i < Lanes; ++i) {
      const double zx = zr[i], zy = zi[i], x = er[i], y = ei[i];
      double ax, ay; // epsilon is multiplied by this
      double bx, by; // The derivative is multiplied by this
      if constexpr (N == 2) {
        ax = 2 * Zr[i] + x;
        ay = 2 * Zi[i] + y;
        bx = 2 * zx;
        by = 2 * zy;
      } else {
        // (z^N - Z^N) / (z - Z) = z^(N-1) + z^(N-2).Z + ... + Z^(N-1)
        const double Zx = Zr[i], Zy = Zi[i];
        double px = zx, py = zy; // A power of z
        ax = zx + Zx;
        ay = zy + Zy;
        for (int k = 2; k < N; ++k) {
          const double qx = px * zx - py * zy, qy = px * zy + py * zx;
          const double sx = ax * Zx - ay * Zy + qx, sy = ax * Zy + ay * Zx + qy;
          px = qx;
          py = qy;
          ax = sx;
          ay = sy;
        }
        bx = N * px;
        by = N * py;
      }
      er[i] = ax * x - ay * y + dr[i];
      ei[i] = ax * y + ay * x + di[i];
      const double vx = vr[i], vy = vi[i];
      vr[i] = bx * vx - by * vy + pixel_size;
      vi[i] = bx * vy + by * vx;
    }

    for (int i = 0; i < Lanes; ++i) {
      const auto Z = values[++j[i]];
      Zr[i] = Z.real();
      Zi[i] = Z.imag();
    }

    // Go back to the start of the reference orbit if that's closer, or at the
    // end. These loops are separate, and use masks instead of bools, because
    // otherwise they aren't vectorized.
    alignas(64) mask rebase;
    for (int i = 0; i < Lanes; ++i) {
      const double x = Zr[i] + er[i], y = Zi[i] + ei[i];
      zr[i] = x;
      zi[i] = y;
      norms[i] = x * x + y * y;
      epsilon_norms[i] = er[i] * er[i] + ei[i] * ei[i];
    }
    for (int i = 0; i < Lanes; ++i)
      rebase[i] = to_mask(norms[i] < epsilon_norms[i]) | to_mask(j[i] == last);
    for (int i = 0; i < Lanes; ++i) {
      er[i] = rebase[i] ? zr[i] : er[i];
      ei[i] = rebase[i] ? zi[i] : ei[i];
      Zr[i] = rebase[i] ? 0 : Zr[i];
      Zi[i] = rebase[i] ? 0 : Zi[i];
      j[i] &= ~rebase[i];
    }

    std::int64_t any = 0;
    for (int i = 0; i < Lanes; ++i) {
      const double reference_norm = Zr[i] * Zr[i] + Zi[i] * Zi[i];
      std::int64_t unusual =
          to_mask(norms[i] > max_norm) | to_mask(norms[i] <= thresholds[i]) |
          to_mask(norms[i] < 1e-280) |
          to_mask(epsilon_norms[i] <= linear_norm * reference_norm);
      if constexpr (Extended)
        unusual |= to_mask(std::abs(er[i]) + std::abs(ei[i]) < min_epsilon);
      event[i] = unusual & alive[i];
      any |= event[i];
    }
    if (any || steps >= limit)
      return steps;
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
