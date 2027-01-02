# The orbit tree

The *orbit tree* calculates a whole image by dividing it into tiles, where all of the
points in a tile share their iterations. It's the default way to calculate an image.

[Perturbation](theory.md) and [bilinear approximation](bilinear.md) make each pixel
faster, but still start every pixel from the beginning. Neighbouring pixels have
almost the same orbit for most of its length, so most of this work is repeated.

This page uses the [notation](theory.md#notation) of the theory page. See
[performance](performance.md#the-orbit-tree) for measurements, and
[below](#origins) for where the idea comes from.

**Code:** [orbit_tree.hpp](../include/orbit_tree.hpp). Individual pixels are
finished by [pixel_batch.hpp](../include/pixel_batch.hpp), and
[interior_detector.hpp](../include/interior_detector.hpp) finds points inside the
set.

## Overview

The distance between two orbits that start close together is a polynomial in the
distance between their starting points, so we can approximate it using the first few
terms, as a series. One series gives the orbits of every point in a tile.

As the iterations progress, the higher terms grow, until the series is no longer
accurate for the whole tile. Older algorithms stopped there, and calculated the rest
of each orbit one pixel at a time. Instead, we split the tile into four and carry on.
A smaller tile needs a smaller range, so its series is accurate for more iterations.
The key step is that the series of a child can be calculated from the series of its
parent, without repeating any iterations.

Once a tile is very small, its remaining pixels are finished individually.

## Tiles

A tile is a rectangle of pixels. It has a fixed center $c + d$ and radius $r$, which is
the distance from its center to its furthest pixel. We give each point of the tile a
coordinate $u$, where

$$
\delta = d + ru, \qquad |u| \le 1
$$

The state of a tile is $(n, j, \varepsilon, a_1, \dots, a_K)$:

- $n$ is the number of iterations so far, and $j$ is the position in the reference
  orbit. These can be different because of [rebasing](theory.md#rebasing).
- $\varepsilon$ is the distance of the center's orbit from the reference orbit. The
  center's orbit is at $w = z_j + \varepsilon$.
- $a_1, \dots, a_K$ are the terms of a series $P(u) = \sum_{k=1}^K a_k u^k$, which is
  the distance of the orbit of $u$ from the orbit of the center. We use $K = 16$.

Because $|u| \le 1$, the sizes of the terms can be compared directly. We write

$$
S = \sum_{k=1}^K |a_k|
$$

so that $|P(u)| \le S$ everywhere in the tile.

The purpose of the state is to give the orbit of every point in the tile:

$$
z'_n = z_j + \varepsilon + P(u) + E(u), \qquad |E(u)| \le \rho \tag{1}
$$

$E(u)$ is the error from only having $K$ terms, and $\rho$ is a bound on it. The code
doesn't calculate $\rho$. We use it to prove what the algorithm does.

At the start, the tile is the whole image, and $n = j = 0$, $\varepsilon = 0$, all
$a_k = 0$. Then (1) is true with $\rho = 0$, because $z'_0 = z_0 = 0$.

Only the current state is stored, so the memory needed for tiles doesn't depend on
the number of iterations. The only orbit in memory is the reference orbit.

## Iterating

Given $w = z_j + \varepsilon$, one iteration of a tile is

$$
\varepsilon \leftarrow d + \sum_{m=1}^N \binom{N}{m} z_j^{N-m} \varepsilon^m \tag{2}
$$

$$
a_k \leftarrow \sum_{m=1}^{\min(N,k)} \binom{N}{m} w^{N-m} p_{m,k} + \begin{cases} r & k = 1 \newline 0 & k > 1 \end{cases} \tag{3}
$$

$$
n \leftarrow n+1, \qquad j \leftarrow j+1
$$

where everything on the right is an old value, and $p_{m,k}$ is the coefficient of $u^k$ in $P(u)^m$:

$$
p_{1,k} = a_k, \qquad p_{m,k} = \sum_{i=1}^{k-1} a_i p_{m-1,k-i}
$$

For the usual Mandelbrot set, $N = 2$, this is just

$$
\varepsilon \leftarrow 2z_j\varepsilon + \varepsilon^2 + d
$$

$$
a_1 \leftarrow 2wa_1 + r, \qquad a_k \leftarrow 2wa_k + \sum_{i=1}^{k-1} a_i a_{k-i} \quad (k > 1)
$$

**Theorem 1.** If (1) is true before an iteration, then it's true afterwards, where the new bound is

$$
\rho \leftarrow (|w| + S + \rho)^N - (|w| + S)^N + T
$$

and $T$ is the sum of the sizes of the terms beyond $u^K$, which we discarded. For $N = 2$ this is

$$
\rho \leftarrow 2(|w| + S)\rho + \rho^2 + \sum_{i+j>K} |a_i||a_j|
$$

*Proof.* From (1), $z'_{n+1} = (w + P + E)^N + c + d + ru$. We split this into

$$
z'_{n+1} = \left[ w^N + c + d \right] + \left[ (w+P)^N - w^N + ru \right] + \left[ (w+P+E)^N - (w+P)^N \right]
$$

Since $c = z_{j+1} - z_j^N$, the first part is $z_{j+1} + (z_j + \varepsilon)^N - z_j^N + d$. Expanding this using the binomial theorem gives $z_{j+1}$ plus the new $\varepsilon$ in (2).

The second part is $\sum_{m=1}^N \binom{N}{m} w^{N-m} P^m + ru$. The coefficient of $u^k$ is (3), because the lowest power of $u$ in $P^m$ is $u^m$. The terms up to $u^K$ are the new $P$. The others are at most $T$, because $|u| \le 1$.

In the third part, let $x = w + P$. This is $\sum_{m=1}^N \binom{N}{m} x^{N-m}E^m$, so its size is at most $(|x| + |E|)^N - |x|^N$. That increases with both $|x| \le |w| + S$ and $|E| \le \rho$, which gives the rest of the bound. $\square$

The coefficient of $u^k$ in (3) only uses terms up to $a_k$. Therefore discarding the terms after $a_K$ doesn't affect the terms that we keep, and until a tile is split (or [skips iterations](#skipping-iterations)) they are the exact coefficients.

After each iteration, a tile is rebased in the same way as a single point, by testing
its center:

$$
\text{if } j = L \text{ or } |z_j + \varepsilon| < |\varepsilon| \text{ then } \varepsilon \leftarrow z_j + \varepsilon, \quad j \leftarrow 0 \tag{4}
$$

This preserves (1), with the same $P$ and $\rho$, because the value of
$z_j + \varepsilon$ is unchanged, and $P$ is relative to the center of the tile.

## When to split

After each iteration, we check that the last two terms are small compared with the whole series:

$$
|a_{K-1}| + |a_K| \le \tau S \tag{5}
$$

If this is false, or if it can't be evaluated because of an overflow, then we discard the iteration, go back to the previous state, and split the tile. The tolerance is $\tau = 2^{-40}$. Two terms are needed because one of them could be 0 by symmetry.

**Theorem 2.** Let $a_{K+1}, a_{K+2}, ...$ be the discarded terms. If there is a $q < 1$ such that $|a_{k+2}| \le q|a_k|$ for all $k \ge K-1$, then (5) implies

$$
\sum_{k>K} |a_k| \le \frac{q}{1-q} \tau S
$$

*Proof.* The terms $a_{K+1}, a_{K+3}, ...$ are at most $q|a_{K-1}|, q^2|a_{K-1}|, ...$, which sum to at most $\frac{q}{1-q}|a_{K-1}|$. Similarly, $a_{K+2}, a_{K+4}, ...$ sum to at most $\frac{q}{1-q}|a_K|$. Add these and use (5). $\square$

This is the one step of the algorithm that isn't proved, because the condition on $q$ is an assumption about terms that we haven't calculated. In practice it works well. To have a guarantee, calculate $\rho$ using Theorem 1, and split when $\rho > \tau S$ instead of using (5). This costs more, because it needs the products that (3) discards.

## Splitting

Let a child tile have center $c + d'$ and radius $r'$, and let

$$
\Delta = \frac{d' - d}{r}, \qquad s = \frac{r'}{r}
$$

$\Delta$ is the center of the child, in the coordinates of its parent. The state of the child has the same $n$ and $j$, and

$$
\varepsilon' = \varepsilon + P(\Delta) \tag{6}
$$

$$
a'_k = s^k \sum_{m=k}^K \binom{m}{k} a_m \Delta^{m-k} \tag{7}
$$

For example, with $K = 4$:

$$
\begin{aligned}
a'_1 &= s(a_1 + 2a_2\Delta + 3a_3\Delta^2 + 4a_4\Delta^3) \newline
a'_2 &= s^2(a_2 + 3a_3\Delta + 6a_4\Delta^2) \newline
a'_3 &= s^3(a_3 + 4a_4\Delta) \newline
a'_4 &= s^4 a_4
\end{aligned}
$$

**Theorem 3.** If (1) is true for the parent, then it's true for the child, with the same $\rho$.

*Proof.* A point with coordinate $v$ in the child has $\delta = d' + r'v = d + r(\Delta + sv)$, so its coordinate in the parent is $u = \Delta + sv$. By the binomial theorem,

$$
P(\Delta + sv) = \sum_{m=1}^K a_m \sum_{k=0}^m \binom{m}{k} \Delta^{m-k} s^k v^k = P(\Delta) + \sum_{k=1}^K a'_k v^k
$$

where the $k = 0$ terms are $P(\Delta)$. Substituting this into (1) gives $z'_n = z_j + \varepsilon' + P'(v) + E(\Delta + sv)$, where $P'(v) = \sum a'_k v^k$. Every point of the child is also a point of the parent, so $|E(\Delta + sv)| \le \rho$. $\square$

Splitting therefore adds no error of its own. However, the $a'_k$ aren't exactly the terms that we would get by starting again at the child's center, because the terms after $a_K$ would have contributed to them. This difference is already included in $\rho$.

The cost of (7) is $O(K^2)$, which doesn't depend on the number of iterations. It can be calculated in place without binomial coefficients, by repeating

$$
a_k \leftarrow a_k + \Delta a_{k+1} \quad \text{for } k = K-1, K-2, ..., \max(p, 1)
$$

for each $p = 0, 1, ..., K-1$ in turn, and then multiplying each $a_k$ by $s^k$.

*Proof.* This is Horner's method, repeated. If we also had $a_0$, and $k$ went down to $p$, then pass $p$ would divide the polynomial with coefficients $a_p, ..., a_K$ by $(u - \Delta)$, leaving the remainder in $a_p$ and the quotient in $a_{p+1}, ..., a_K$. The remainders are the coefficients of the polynomial in powers of $(u - \Delta)$, which are the sums in (7). No other term depends on $a_0$, so we can leave it out. $\square$

**Theorem 4.** If a tile is split into quarters, so $s = |\Delta| = \frac{1}{2}$, then

$$
|a'_{K-1}| + |a'_K| \le \frac{K+1}{2^K} \left( |a_{K-1}| + |a_K| \right)
$$

*Proof.* From (7), $a'_K = 2^{-K}a_K$ and $a'_{K-1} = 2^{-(K-1)}(a_{K-1} + Ka_K\Delta)$. Therefore the left side is at most $2^{-(K-1)}\left(|a_{K-1}| + \frac{K}{2}|a_K| + \frac{1}{2}|a_K|\right)$, and $1 \le \frac{K+1}{2}$. $\square$

With 16 terms, this makes the last terms at least 3855 times smaller. (Tiles are whole numbers of pixels, so real splits are only approximately into quarters.) This is why the children can usually carry on for many more iterations.

**Choosing the tiles.** Let $h$ be the distance between neighbouring pixels. For a tile of $W \times H$ pixels, the center is the average position of its pixels, and

$$
r = \frac{h}{2} \sqrt{\max(1, W-1)^2 + \max(1, H-1)^2}
$$

which is the distance to the corner pixels, except that it's never 0. Divide $W$ by 2 if $2W > H$, and divide $H$ by 2 if $2H > W$. This gives 4 children, or 2 if the tile is long and thin. Calculate $d'$ from the position of the child in the image, and not from its parent, so that rounding errors don't accumulate.

## Finishing the pixels

A point can't escape while $|w| + S + \rho \le R$, because
$|z'_n| \le |w| + S + \rho$ from (1). So before each iteration we check for

$$
|w| + S \ge R \tag{8}
$$

and if it's true, some of the points might be about to escape. ($\rho$ is negligible
here, because $S$ is far larger.) There is no need to search for the iteration where a
point escaped, because the tile always stops first.

A pixel at $u$ is then finished on its own, as in the [theory](theory.md#perturbation).
It continues from the $n$ and $j$ of the tile, and starts with

$$
\varepsilon \leftarrow \varepsilon + P(u) \tag{9}
$$

This is correct because iterating a point is the same as iterating a tile whose center
is that point. The only error is the initial $E(u)$.

The derivative $v_n$, which is needed for the [slope](theory.md#slope), starts with the
derivative of (1). This is approximate because it leaves out $E$:

$$
v_n \approx \frac{1}{r}\sum_{k=1}^K k a_k u^{k-1}
$$

### Using SIMD

Most of the time is spent on finishing pixels. Each iteration of a pixel depends on
the previous one, so a processor spends most of its time waiting for results. So we
collect pixels from many tiles, and iterate 4 of them at once. There are two ways:

- **Together.** Neighbouring pixels usually start from the same tile, and stay at the
  same $n$ and $j$ for a long time. While they do, a group of 2x2 pixels uses the same
  $z_j$, and the same bilinear steps.
- **Independently.** After they separate, each lane has its own position in the
  reference orbit. When a pixel escapes, it's replaced by the next one.

In shallow views, a `double` is precise enough to calculate $z \leftarrow z^N + c$
directly. This is done if pixels are at least $2^{-33}$ apart, and is faster because it
doesn't need to load the reference orbit or to test for rebasing. The result is also a
valid state for perturbation with $j = 0$ and $\varepsilon = z'_n$, so everything else
is the same.

## Skipping iterations

A [bilinear step](bilinear.md) applies to a whole tile:

$$
\varepsilon \leftarrow A\varepsilon + Bd, \qquad a_1 \leftarrow Aa_1 + Br, \qquad a_k \leftarrow Aa_k \quad (k > 1) \tag{10}
$$

It can be used if it's valid for every point in the tile, which is true if

$$
|\varepsilon| + S \le e, \qquad |d| + r \le b, \qquad n + l \le M
$$

This is the same as applying the step to each point, because
$A(\varepsilon + P(u)) + B(d + ru) = (A\varepsilon + Bd) + (AP(u) + Bru)$. So
[Theorem 1 of bilinear approximation](bilinear.md#accuracy) gives the error, which is
in addition to $\rho$.

## Points inside the set

Points inside the set never escape, so otherwise they need all $M$ iterations. If an
orbit is close to an attracting cycle of period $p$, then we can prove that it's inside
the set, or that a whole tile is.

Look for a cycle whenever $w$ returns close to the smallest value it has had recently,
and let $p$ be the number of iterations between them. An orbit can linger for a long
time near a cycle that isn't attracting, so if this fails, wait for a while before
trying again. Improve $\zeta = w$ using Newton's method,

$$
\zeta \leftarrow \zeta + \frac{f^p(\zeta) - \zeta}{1 - \lambda}, \qquad \lambda = (f^p)'(\zeta) = \prod_{i=0}^{p-1} N\zeta_i^{N-1}
$$

where $f(z) = z^N + c + d$, $\zeta_0 = \zeta$ and $\zeta_{i+1} = f(\zeta_i)$. If this
converges with $|\lambda| < 1$, choose a radius $q_0 > 0$, and calculate

$$
q_{i+1} = (|\zeta_i| + q_i)^N - |\zeta_i|^N + r \tag{11}
$$

For a single point, $r = 0$.

**Theorem 5.** If $|\zeta_p - \zeta_0| + q_p \le q_0$, then every point of the tile is
inside the set.

*Proof.* Let $g(z) = z^N + c + \delta$ for any point in the tile, so
$|\delta - d| \le r$. If $|z - \zeta_i| \le q_i$ then

$$
|g(z) - \zeta_{i+1}| \le |z^N - \zeta_i^N| + |\delta - d| \le (|\zeta_i| + q_i)^N - |\zeta_i|^N + r = q_{i+1}
$$

as in the proof of Theorem 1. So $g^p$ maps the disc $|z - \zeta_0| \le q_0$ to within
$q_p$ of $\zeta_p$, which is inside the original disc. The orbits of all points in this
disc are therefore bounded, so the filled Julia set of $g$ contains a disc. If the
orbit of 0 escaped, then the filled Julia set would be a Cantor set (a theorem of Fatou
and Julia), which can't contain a disc. So the orbit of 0 is bounded. $\square$

The search for $p$ is only a guess, but this doesn't matter, because nothing is assumed
to be inside the set without satisfying Theorem 5. If there is a cycle but the theorem
doesn't apply to the whole tile, then the tile is split, because parts of it could be
outside.

In deep views, nearly all iterations are skipped, and calculating a whole cycle could
take longer than skipping to the end. So for single points, the same bilinear steps are
used to find $\lambda$ and $q_p$: a step multiplies $\lambda$ by $A$ and $q$ by $|A|$, and
a bound on its error is added to $q$. This bound isn't completely rigorous, because it
assumes that the terms of $B$ don't mostly cancel.

## The algorithm

1. Calculate the reference orbit using high precision, and the [table of steps](bilinear.md#the-table).
2. Make a tile for the whole image, with $n = j = 0$, $\varepsilon = 0$ and all $a_k = 0$. Put it on a stack.
3. Take a tile from the stack, and repeat:
    1. If (8) is true, stop: some of its points could escape.
    2. If $n = M$, or Theorem 5 applies, then none of its points escape. The tile is finished. If there is a cycle but Theorem 5 doesn't apply, stop in the same way as for (5).
    3. Find the next state, using (10) if there is a step that can be used, and otherwise (2) and (3).
    4. If (5) is false for the next state, stop, and keep the current state.
    5. Move to the next state, and rebase using (4).
4. If the tile stopped because of (8) and has at most 1024 pixels, or because of (5) and has at most 64 pixels, then finish each pixel, starting with (9). Otherwise, put its children on the stack, using (6) and (7).
5. Continue from step 3 until the stack is empty.

**Theorem 6.** This always finishes, and gives every pixel a result.

*Proof.* Each repeat of step 3 increases $n$, which can't exceed $M$. Splitting divides the pixels of a tile between smaller tiles, and none of these are empty, because a side is only divided if it's at least 2 pixels long: a tile with more than 64 pixels has a longer side of at least 9, and if the shorter side is 1 then it isn't divided. So tiles can't be split forever, and each pixel is always in exactly one tile until it's finished. $\square$

The limits of 64 and 1024 pixels are a matter of speed and not of correctness. The second limit only shares out the work between threads, because (8) isn't solved by splitting.

A tile's children replace it on the stack, so the stack never has more than 3 tiles for each level of splitting, plus one. Each split halves the longer side of the tile, so the number of levels is only logarithmic in the size of the image. Different tiles don't depend on each other, so each thread can have its own stack.

### Extended exponents

In very deep images, $d$, $r$, $\varepsilon$ and $a_k$ start off too small for a
`double`, so they have [an extended exponent](theory.md#the-range-of-a-double) until
$S$ is large enough. Pixels in groups use a cheaper method: $\varepsilon$ is divided by a
power of 2 that is the same for the whole group, until it's large enough.

## Limits

The tree can't help when:

- most of the time is spent on the reference orbit and its table, in views with many
  iterations but few pixels to share them.
- neighbouring pixels have unrelated orbits for much of their length. In the bookmark
  *Blackstar*, only 56% of the iterations could be shared.

The image appears one tile at a time, instead of getting gradually sharper. If a
calculation is interrupted, for example when zooming continuously, then the tiles that
weren't reached stay blurred.

## Using it

It's on by default. To calculate individual points instead, so that the image gets
gradually sharper, call `enable_orbit_tree(false)` in `AnimatedRenderer` or `view`. To
calculate an image without a `view`, call `fractal_calculation::calculate_tiles()`. This is implemented by
all of the Mandelbrot sets, and other fractals carry on calculating individual points.

## Origins

Calum Grant found and proved how to split a series in January 2025, see the
[original description](drafts/orbit_tree_idea.md). We later learned that Hastings Greer
had [already published this](references.md#hastings-greer-rendering-the-mandelbrot-set)
in 2021, without using perturbation. We haven't found an earlier finished implementation
that combines it with perturbation, rebasing and bilinear approximation, although we
haven't searched thoroughly.

This version was mostly implemented by Claude, which also wrote most of these proofs.
