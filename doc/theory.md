# Theory

This page explains how to calculate one point of the Mandelbrot set quickly and
accurately, at any depth. The other pages build on it, to skip iterations
([bilinear approximation](bilinear.md)) and to share them between pixels
([the orbit tree](orbit_tree.md)).

Statements called theorems are proved here. The proofs are for exact arithmetic, so
they don't include rounding errors unless they say so. Anything that is only
argued, or only measured, is described that way.

## Notation

The same symbols are used on every page.

| Symbol | Meaning |
|---|---|
| $N$ | The power of the fractal $z \to z^N + c$, where $N \ge 2$. The usual Mandelbrot set is $N = 2$. |
| $M$ | The maximum number of iterations |
| $R$ | The escape radius, which is 256 |
| $c$ | The position of the *reference orbit* |
| $z_j$ | The value of the reference orbit at iteration $j$ |
| $L$ | The last iteration of the reference orbit |
| $\delta$ | The distance of a point from the reference, so the point is $c + \delta$ |
| $z'_n$ | The orbit of the point $c + \delta$ |
| $\varepsilon$ | The distance of an orbit from the reference orbit, so $z'_n = z_j + \varepsilon$ |
| $h$ | The distance between neighbouring pixels |
| $r$ | The radius of a view or of a tile |
| $A$, $B$ | The coefficients of a linear step $\varepsilon \to A\varepsilon + B\delta$ |
| $a_k$ | The terms of the series for a tile |

All of these are complex numbers, except for $N, M, R, L, h, r$ and the iterations
$j$ and $n$. An arrow $\leftarrow$ means assignment, where everything on the right
is an old value.

In the code, `power` and `order` are $N$, `epsilon` is $\varepsilon$, `delta` is
$\delta$, and `max_norm` is $R^2$.

## Escape time

The orbit of a point $c$ is

$$
z_0 = 0, \qquad z_{n+1} = z_n^N + c
$$

The point is in the set if its orbit is bounded. Once $|z_n| > 2$ and
$|z_n| \ge |c|$, the orbit tends to infinity, because

$$
|z_{n+1}| \ge |z_n|^N - |c| \ge |z_n|(|z_n|^{N-1} - 1)
$$

and the last factor is greater than 1. In this case we say that it *escapes*. We
iterate until $|z_n| > R$, or until $n = M$, when we assume that the point is in the
set. Using $R = 256$ instead of 2 costs a few more iterations, but makes the next
step more accurate.

### Smooth depth

The number of iterations is an integer, which would give bands of colour. Far from
0, $c$ is insignificant, so each iteration raises $|z|$ to the power $N$, which
multiplies $\log|z|$ by $N$. So $n - \log_N\log|z_n|$ hardly depends on which $n$ we
stop at. We define the *depth* of a point that escapes at iteration $n$ as

$$
n + 1 - \log_N \log_2 |z_n|^2
$$

and the depth of a point in the set as 0.

### Slope

To draw shadows, we need to know how the depth changes between neighbouring pixels.
Let $v_n = dz_n/dc$ be the derivative of the orbit. Differentiating the iteration
gives

$$
v_0 = 0, \qquad v_{n+1} = N z_n^{N-1} v_n + 1 \tag{1}
$$

Moving the point by a small $x$ changes $\log|z_n|$ by $\mathrm{Re}(x v_n / z_n)$,
so it changes the depth by

$$
-\frac{1}{\log|z_n| \log N} \mathrm{Re}\left(\frac{x v_n}{z_n}\right)
$$

In deep views $v_n$ is too large for a `double`, so we calculate $h v_n$ instead, by
replacing the $+1$ in (1) with $+h$.

**Code:** `mandelbrot_calculation::step()` and `derivative()` in
[mandelbrot_calculation.hpp](../include/mandelbrot_calculation.hpp),
`orbit_derivative` in [orbit.hpp](../include/orbit.hpp), and `calculate_slope()` in
[mandelbrot.cpp](../src/mandelbrot.cpp).

## Perturbation

Neighbouring pixels in a view of radius $10^{-100}$ differ in the hundredth decimal
place. A `double` only has 16 digits, and arithmetic with enough digits is slow.
*Perturbation* only uses slow arithmetic for a single point, the reference, and
calculates all other points by their distance from it.

**Theorem 1.** If $z'_n = z_j + \varepsilon$, then
$z'_{n+1} = z_{j+1} + \varepsilon_\text{next}$, where

$$
\varepsilon_\text{next} = \sum_{m=1}^N \binom{N}{m} z_j^{N-m} \varepsilon^m + \delta \tag{2}
$$

*Proof.* By the binomial theorem,

$$
z'_{n+1} = (z_j + \varepsilon)^N + c + \delta
= z_j^N + c + \sum_{m=1}^N \binom{N}{m} z_j^{N-m} \varepsilon^m + \delta
$$

and $z_j^N + c = z_{j+1}$. $\square$

For $N = 2$ this is $\varepsilon \leftarrow 2z_j\varepsilon + \varepsilon^2 + \delta$.

There are no subtractions of nearly equal numbers, so $\varepsilon$ and $\delta$ can
be `double`s. The reference orbit must be calculated using high precision, but it
can be rounded to `double`s afterwards, as we will show in Theorem 3.

Note that Theorem 1 doesn't need $n = j$.

**Code:** `mandelbrot_calculation::step_epsilon()`, and `perturbation_orbit` in
[orbit.hpp](../include/orbit.hpp).

## Rebasing

There are two problems with (2):

- The reference orbit ends at $z_L$, because it escapes or reaches $M$, but other
  orbits can be longer.
- If $z_j$ and $\varepsilon$ almost cancel out, then $z_j + \varepsilon$ has lost
  most of its precision. This causes visible errors, known as *glitches*.

Both are solved by *rebasing*, which was proposed by
[Zhuoran](references.md#perturbation-and-rebasing). After each iteration,

$$
\text{if } j = L \text{ or } |z_j + \varepsilon| < |\varepsilon| \text{ then }
\varepsilon \leftarrow z_j + \varepsilon, \quad j \leftarrow 0 \tag{3}
$$

In other words, we go back to the start of the reference orbit.

**Theorem 2.** If $z'_n = z_j + \varepsilon$ is true at the start, then it's still
true after any sequence of iterations (2) and rebasing (3).

*Proof.* Theorem 1 covers iterations. Rebasing replaces $z_j + \varepsilon$ by
$z_0 + (z_j + \varepsilon)$, which is the same because $z_0 = 0$. $\square$

An orbit starts with $n = j = 0$ and $\varepsilon = 0$, which satisfies this because
$z'_0 = z_0 = 0$.

**Theorem 3.** If (3) doesn't rebase, and the stored value of $z_j$ has a relative
error of at most $\eta$, then this changes the value of $z_j + \varepsilon$ by at
most $2\eta|z_j + \varepsilon|$.

*Proof.* Let $w = z_j + \varepsilon$. The change is at most
$\eta|z_j| = \eta|w - \varepsilon| \le \eta(|w| + |\varepsilon|) \le 2\eta|w|$,
because $|\varepsilon| \le |w|$. $\square$

So storing the reference orbit as `double`s is as good as rounding the orbit itself.

**Code:** `perturbation_orbit::maybe_reset_reference()`. There, $j$ also goes back to
0 if $|z_j| \ge 2$, but that's always the last value.

## Precision

### The range of a `double`

The smallest `double` is about $10^{-308}$. Below this, $\delta$ and $\varepsilon$
use `high_exponent_real`, which is a `double` with a separate 32-bit exponent. This
is several times slower, but $\varepsilon$ usually grows with each iteration. So
`iterate_until_escaped()` changes to ordinary `double`s once $|\varepsilon|$ is above
about $2^{-800}$, and changes back if it falls below about $2^{-850}$. By then,
anything that underflows is smaller than $2^{-1022}$, so is insignificant.

A value of the reference orbit can also be too small for a `double`: in one view
with a radius of $10^{-943}$, it returns to within $10^{-407}$ of 0. Rounding this
to 0 would be a relative error of 1 in Theorem 3, and gives the wrong image. So
`small_orbit_values` stores these few values with an extended exponent.

### The precision of the reference

The position $c$ needs enough bits to tell neighbouring pixels apart. The library
has an implementation for each of 11 different precisions, from 50 to 33,344 bits
after the point, and uses the first one that leaves at least 96 bits below the
radius of the view. (The first one uses `double`, and is for radii above 2.2e-9.)

Most values $z_j$ need less precision than $c$. From (1), an error $e$ in $z_j$ has
the same effect on the following iterations as moving $c$ by $e/v_j$. As $|v_j|$
typically grows from 1 to about $1/r$, the number of bits needed falls during the
orbit. `stored_bilinear_orbit::reduce_precision()` uses this to save time. This is
an argument and not a proof, so it's tested by
[accuracy_tests.cpp](../test/accuracy_tests.cpp).

### Stopping at the period

The reference orbit doesn't need to continue until $M$. Orbits of points within $r$
of $c$ are within about $r|v_j|$ of $z_j$. If

$$
|z_j| < 2r|v_j| \tag{4}
$$

then some points in or near the view have orbits that pass through 0 at iteration
$j$. We call this the *period* of the view, because if one of those points is a
nucleus (see [symmetry](symmetry.md)) then $j$ is its period. The reference orbit
can stop here. Theorem 2 shows that this is always correct. It also doesn't lose
precision, because orbits are about as far from the reference as the reference is
from 0, so rebasing is due for many of them anyway.

Stopping early is a large saving when there are millions of iterations but the
period is only a few thousand.

**Code:** `stored_bilinear_orbit::is_period()` in
[orbit.hpp](../include/orbit.hpp). [orbit_manager.hpp](../include/orbit_manager.hpp)
decides when a reference orbit can be used again for the next view.
