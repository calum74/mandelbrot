*This document is a work in progress.*

Current status: working, and used by default in `mandelbrot-qt`. See [below](#prototype-and-results).

# Idea #1: The orbit-tree algorithm for rendering the Mandelbrot set

Original work by Calum Grant, January 2025

## Overview

*Orbit-tree* is an experimental algorithm for rendering the Mandelbrot set, that builds upon perturbation theory and Taylor series expansion. Recall that we can calculate terms for $\epsilon_i = A_i\delta + B_i\delta^2+C_i\delta^3 + ...$ that allow us to approximate the distance of any orbit in the Mandelbrot set at a distance $\delta$ from a *reference orbit*. This provides a significant speedup since it avoids iterating each point.

The main problem with the Taylor series expansion is that if the reference orbit is too far away from the point being calculated, then the terms of the Taylor series diverge. This is particularly a problem for very complex images that have a very large range of iterations.

The orbit-splitting algorithm makes it efficient to create reference orbits arbitarily close to any point in the image, which means that the Taylor series is always optimal. 

The innovation is that we can branch a reference orbit as soon as it loses precision for its region. This creates 4 sub-orbits of higher precision, and we carry on branching reference orbits until we reach a minimum size.
The contribution is that we can branch not just the relative orbit, but also the terms in the Taylor series, in O(1) time without needing to recompute the entire series.

Once constructed, the orbit-splitting ensures that all Taylor series are valid for all points in the region.

## Mathematical foundations

**Definition 1:** Let $z,z',\Delta \in \mathbb{C}$ be reference orbits, such that $z'=z+\Delta$, and $z_i$ and $z'_i$ are the $i^{th}$ iteration of $z$ and $z'$ of their respective orbits. 

Here we mean an *orbit* to be the sequence of numbers defined by $z_{i+1}=z_i^n+z$, or similar, used to compute the Mandelbrot set.

**Definition 2:** Let $\delta \in \mathbb{C}$ be the distance of a point $z''$ from $z$, and $\delta' \in \mathbb{C}$ be the distance of $z''$ from $z'$. 

It follows that $z+\delta=z'+\delta'$, therefore $z+\delta=z+\Delta+\delta'$, therefore $\delta=\Delta+\delta'$.

**Definition 3:** $\epsilon_i \in \mathbb{C} = z''_i - z_i$, and $\epsilon'_i \in \mathbb{C} = z''_i - z'_i$ 

$\epsilon_i$ represents the distance of orbit $z''$ from the reference orbit $z$, and $\epsilon'_i$ is the distance of orbit $z''$ from $z'$.

**Definition 4:** Let $\Epsilon_i \in \mathbb{C}$ be the distance between the reference orbits, so $\Epsilon_i = \epsilon_i - \epsilon'_i$

**Definition 5:** For terms $A_i,B_i,C_i,D_i \in \mathbb{C}$, $\epsilon_i = A_i\delta + B_i\delta^2 + C_i\delta^3 + D_i\delta^4 + O(\delta^5)$

**Definition 6:** For terms $A'_i,B'_i,C'_i,D'_i \in \mathbb{C}$, $\epsilon'_i = A'_i\delta' + B'_i\delta'^2 + C'_i\delta'^3 + D'_i\delta'^4 + O(\delta'^5)$

These are the familiar Taylor series expansions for $\epsilon_i, \epsilon'_i$ which we can use to skip iterations when computing the escape iteration in a Mandelbrot set.

**Theorem 1:** (Translating a Taylor series by $\Delta$)

$A'_i = A_i + 2B_i\Delta + 3C_i\Delta^2 + 4D_i\Delta^3$

$B'_i = B_i + 3C_i\Delta + 6D_i\Delta^2$

$C'_i = C_i + 4D_i\Delta$

$D'_i = D_i$

*Proof:*

$\Epsilon_i = A_i\Delta + B_i\Delta^2 + C_i\Delta^3 + D_i\Delta^4 + O(\Delta^5)$

$\epsilon'_i = A'_i\delta' + B'_i\delta'^2 + C'_i\delta'^3 + D'_i\delta'^4 + O(\delta'^5)$ (from Definition 6)

$= \epsilon_i - \Epsilon_i$ (from Definition 4)

$=  A_i\delta + B_i\delta^2 + C_i\delta^3 + D_i\delta^4 + O(\delta^5) - (A_i\Delta + B_i\Delta^2 + C_i\Delta^3 + D'_i\Delta^4 + O(\Delta^5))$

$= A_i(\delta'+\Delta) + B_i(\delta'+\Delta)^2 + C_i(\delta'+\Delta)^3 + D_i(\delta'+\Delta)^4 + O((\delta'+\Delta)^5) - (A_i\Delta + B_i\Delta^2 + C_i\Delta^3 + D_i\Delta^4 + O(\Delta^5))$

$= A_i\delta'+A_i\Delta + B_i(\delta'^2 + 2\delta'\Delta + \Delta^2) + C_i(\delta'^3+3\delta^2\Delta + 3\delta'\Delta^2 + \Delta^3) + D_i(\delta'^4+4\delta'\Delta^3 + 6\delta'^2\Delta^2 + 4\delta'\Delta^3 + \Delta^4) + O((\delta'+\Delta)^5) - (A_i\Delta + B_i\Delta^2 + C_i\Delta^3 + D_i\Delta^4 + O(\Delta^5))$

$= A_i\delta'+A_i\Delta + B_i\delta'^2 + 2B_i\delta\Delta + B_i\Delta^2 + C_i\delta^3 + 3C_i\delta^2\Delta + 3C_i\delta'\Delta^2 + C_i\Delta^3 + D_i\delta'^4+4D_i\delta'\Delta^3 + 6D_i\delta'^2\Delta^2 + 4D_i\delta'\Delta^3 + D_i\Delta^4 + O((\delta'+\Delta)^5) - A_i\Delta - B_i\Delta^2 - C_i\Delta^3 - D_i\Delta^4 - O(\Delta^5)$

$= A_i\delta'+A_i\Delta + B_i\delta'^2 + 2B_i\delta'\Delta + B_i\Delta^2 + C_i\delta^3 + 3C_i\delta'^2\Delta + 3C_i\delta\Delta^2 + C_i\Delta^3 + D_i\delta'^4+4D_i\delta'\Delta^3 + 6D_i\delta'^2\Delta^2 + 4D_i\delta'\Delta^3 + D_i\Delta^4 + O((\delta'+\Delta)^5) - A_i\Delta - B_i\Delta^2 - C_i\Delta^3 - D_i\Delta^4 - O(\Delta^5)$

$= (A_i+ 2B_i\Delta + 3C_i\Delta^2+ 4D_i\Delta^3)\delta' + (B_i + 3C_i\Delta+ 6D_i\Delta^2)\delta'^2  + (C_i +4D_i\Delta)\delta'^3 + D_i\delta'^4 + O((\delta'+\Delta)^5)$

Equating terms in $\delta'$, $\delta'^2$, $\delta'^3$ and $\delta'^4$, we get Theorem 1. $\square$

What this means is that we can translate any Taylor series expansion of $\epsilon_i$ to a new orbit without recomputing the entire series. If we have $A_i,B_i,C_i,D_i$ from one reference orbit, we can compute $A'_i,B'_i,C'_i,D'_i$ for a second reference orbit at a distance $\Delta$.

We can generalise Theorem 1 to any power of $\delta$, and the terms are from Pascal's triangle. (Exercise for the reader.)

**Theorem 2:** (Translating a relative orbit by $\Delta$ and $\Epsilon_i$)

For a relative orbit $z' = z + \delta, z'_i = z_i + \epsilon_i$, an orbit $z'' = z'+\Delta, z''_i = z'_i+\Epsilon_i$, then $z'' = z+(\delta+\Delta), z''_i = z_i + (\epsilon_i + \Epsilon_i)$.

Proof: $z'' = z'+\Delta = (z + \delta)+\Delta = z+(\delta+\Delta)$. $z''_i = z'_i+\Epsilon_i = (z_i + \epsilon_i) + \Epsilon_i = z_i + (\epsilon_i + \Epsilon_i)$. $\square$

This just says that relative orbits can be easily translated simply by adding $\Delta$ and $\Epsilon_i$.

Theorem 1 and Theorem 2 together allow us to translate a Taylor series reference orbit by $\Delta$ and $\Epsilon_i$, assuming we can accurately calculate $\Epsilon_i$, which we do by checking that the terms in the Taylor series don't diverge too much.

## Algorithm outline

### Orbit-trees

An orbit-tree consists of a *root*, *branches*, and *leaves*. The root is an orbit at the center of the image, starting at iteration 0.

All branches have one parent and 4 children, except for the root which has no parent, and leaves which have no children.

Branches represent a range of iterations, where the last iteration of its parent is the first iteration of the child.

Branches store $z'_i$ and terms $A_i,B_i,C_i,D_i$ for each iteration $i$ in an array. The range of a branch represents the iterations for which the Taylor series is valid within its radius $r \in \mathbb{R}$. A branch has a $\Delta$ to its parent branch.

### Creating the orbit-tree

Starting at the root, compute each iteration in the branch, using the well-known equations, see [Wikipedia](https://en.wikipedia.org/wiki/Plotting_algorithms_for_the_Mandelbrot_set).

We iterate until:

* The terms $A_i, B_i, C_i, D_i$ diverge for radius $r$
* $i$ exceeds the iteration limit
* $z'_i$ escapes

We will then either:

1. Create child branches, and repeat
2. Compute all pixels in a leaf branch

### Creating child branches

Compute deltas $\Delta_a, \Delta_b,\Delta_c,\Delta_d$ representing the relative delta to the center of each branch, of length $r/2$.

For each branch, compute the new terms $A_i, B_i, C_i, D_i, \epsilon_i$ using the formulae

$A'_i = A_i + 2B_i\Delta + 3C_i\Delta^2 + 4D_i\Delta^3$

$B'_i = B_i + 3C_i\Delta + 6D_i\Delta^2$

$C'_i = C_i + 4D_i\Delta$

$D'_i = D_i$

$\epsilon'_i = \epsilon_i + A_i\Delta + B_i\Delta^2 + C_i\Delta^3 + D_i\Delta^4$

(If using 3 terms, $D_i$ will be 0).

### Computing the escape iteration

Compute $\delta'$ of each pixel $z''$ to its branch.

We can use a binary search in the branch to see if the orbit has escaped at that iteration. Evaluate the orbit value $z''_i = z'_i + A_i\delta' + B_i\delta'^2 + C_i\delta'^3 + D_i\delta'^4$ using the terms from the branch and test if it has escaped.

If a branch is fully escaped at $\delta'$, we need to check the *parent* branch, which involves subtracting the relevant $\Delta$ from $\delta'$ each time we transition branches. Since the height of the orbit-tree is $O(ln(n))$, it should take at most $O(ln(n))$ steps to calculate each point, and we can use the previous iteration count as a starting point.

If may also be that a pixel is not escaped even at the leaf branch. In that case, we need to carry on iterating the pixel $z''_i$ until it escapes or we reach the iteration limit.

# Prototype and results

*Written by Claude (Claude Opus 5.6, Anthropic), 29th December 2026.*

The orbit tree is competitive. At 500x500, it calculates the 105 bookmarks of `mandelbrot-qt` in 34s instead of 114s, with the same accuracy. It's in [orbit_tree.hpp](../include/orbit_tree.hpp). [orbit_tree_fractal.cpp](../test/orbit_tree_fractal.cpp) is a version with adjustable parameters, for these measurements.

## What is stored

The orbits don't need to be stored. A tile only consists of its current iteration:

- its position $d$ relative to the reference orbit, and its radius $r$
- $\epsilon$, the distance of its center from the reference orbit
- the scaled terms $a_k = A_k r^k$, for $k = 1...K$.

If $u = \delta/r$ is the position of a point in the tile, so $|u| \le 1$, then its orbit is at $Z_j + \epsilon + P(u)$, where $P(u) = \sum a_k u^k$. Scaling the terms means that they fit into a `double`, and that their sizes can be compared directly.

A parent can be discarded once it's split. There is no search for the escape iteration, because each tile stops just before any of its points could escape, and those points are then finished individually.

It isn't necessary to iterate the tiles in lock step either. They are independent, so each thread works depth first, and only keeps a short stack of tiles. The one thing that is stored is the high precision reference orbit. Strict lock step could only avoid this if tiles never went back to the start of the reference orbit (*rebasing*), but they do, and that is what prevents glitches. The reference orbit is also needed for bilinear approximation. It's small: one complex number per iteration.

## Equations

**Iterating:** if $z = Z_j + \epsilon$ is the center of the tile, then for $z \to z^2 + c$

$\epsilon' = 2Z_j\epsilon + \epsilon^2 + d$

$a'_1 = 2za_1 + r$

$a'_k = 2za_k + \sum_{i+j=k} a_i a_j$

For $z^N + c$, we find the first $K$ terms of $(z+P)^N$ by repeated squaring. Rebasing changes $\epsilon$ and $j$, but not $P$, because $P$ is relative to the center of the tile.

**Skipping iterations:** a step $\epsilon' = A\epsilon + Bd$ from the [bilinear table](../include/bilinear_table.hpp) applies to the whole tile, if it's valid for $|\epsilon| + \sum|a_k|$ and $|d| + r$. Then $a'_1 = Aa_1 + Br$ and $a'_k = Aa_k$.

**Splitting:** Theorem 1 for any number of terms. If the center of the child is at $u = \Delta$, and its radius is $s$ times the radius of its parent, then

$\epsilon' = \epsilon + P(\Delta)$

$a'_k = s^k \sum_{m=k}^K \binom{m}{k} a_m \Delta^{m-k}$

**Radius of convergence:** a tile is split when $|a_{K-1}| + |a_K| > 2^{-40}\sum|a_k|$. This compares the last terms with the whole series, instead of with $a_1$, because $a_1$ is nearly 0 at the center of symmetrical images.

**Finishing:** when a tile of at most 64 pixels needs to be split, its pixels are iterated separately, starting from $\epsilon + P(u)$. The slope starts from $P'(u)$. A tile is known to be inside the set if there is a disc that every $c$ in the tile maps into itself, see [interior_detector.hpp](../include/interior_detector.hpp).

## Speed

Measured on an Apple M4 with 10 threads, using all 105 bookmarks at 500x500. This includes the reference orbit and calculating slopes.

| Views | Usual calculation | Orbit tree | Average speedup |
|---|---|---|---|
| All 105 | 114.2s | 33.6s | 4.0 |
| 87 of power 2 | 49.5s | 14.3s | 4.5 |
| 18 of powers 3-7 | 64.7s | 19.3s | 2.4 |

The average speedup is the geometric mean over the views, so isn't dominated by the slowest ones. The tree was faster in 104 views. The best was 65 times faster, and the worst was 3% slower.

As a control, the same code took 116.9s when the tolerance was 0, which stops it from using the series. So the improvement comes from the series, and not from dividing up the work differently.

The speedup increases with the size of the image, because more pixels share each tile. This is for the 30 views with up to 9000 iterations:

| Size | 125 | 250 | 500 | 1000 |
|---|---|---|---|---|
| Average speedup | 3.1 | 4.1 | 5.2 | 6.2 |

## Accuracy

Compared with orbits at full precision, for 300 random pixels in each of 85 views (up to 142,000 iterations, 200x200). A pixel is wrong if it differs by more than 0.01 iterations.

| | Wrong |
|---|---|
| Usual calculation | 1.03% |
| Orbit tree | 0.98% |

This difference is too small to be significant. In the views with the most wrong pixels, both calculations get a similar number wrong, which suggests that those pixels are chaotic, so are sensitive to any rounding.

## Choosing the parameters

Total time and geometric mean for the 67 views with up to 60,000 iterations, at 500x500. The first table splits down to 16 pixels, and the second uses 16 terms. This was before higher powers were made faster.

| Terms | 4 | 8 | 12 | **16** | 24 |
|---|---|---|---|---|---|
| Total | 23.4s | 15.1s | 11.3s | 10.6s | 10.1s |
| Mean | 181ms | 84ms | 58ms | 55ms | 54ms |

| Smallest tile (pixels) | 2 | 4 | 8 | 16 | **32** | 64 |
|---|---|---|---|---|---|---|
| Total | 17.1s | 15.0s | 15.0s | 10.6s | 10.5s | 10.7s |
| Mean | 93ms | 68ms | 68ms | 55ms | 51ms | 55ms |

Four terms, as in the original idea, aren't enough. A step with 16 terms takes 37ns, compared with about 7ns to iterate one pixel, so it's worthwhile for tiles of more than about 5 to 10 pixels.

Splitting into 2 instead of 4 made no significant difference. Neither did a tolerance of $2^{-30}$ or $2^{-48}$: these were 8% faster and 9% slower than $2^{-40}$, with 0.52% and 0.43% of pixels wrong instead of 0.44%.

## Finishing pixels using SIMD

*Added on 30th December 2026. The measurements above are from before this, when tiles were split down to 32 pixels.*

About 85% of the time was spent on finishing the individual pixels. Each iteration depends on the previous one, so most of that was spent waiting. [pixel_batch.hpp](../include/pixel_batch.hpp) collects the pixels from many tiles, and iterates 4 of them at once. The pixels don't need to be related, because each one has its own position in the reference orbit. When one escapes, it's replaced by the next.

An iteration takes about a third of the time (2.7ns instead of 8.3ns). The improvement to whole images is smaller, because each pixel has only about 110 iterations left, and is interrupted several times. For this reason, we don't look for cycles in the first 256 iterations of a pixel. As pixels are now cheaper, it's better to stop splitting tiles at 64 pixels.

Total time, and the geometric mean of the speedups, at 500x500 relative to the tree without SIMD. The computer was slower than when the measurements above were made, so only compare the ratios.

| Views | Without | With | Total speedup | Average speedup |
|---|---|---|---|---|
| Up to 150,000 iterations (84 views, best of 3) | 44.4s | 23.0s | 1.9 | 1.6 |
| All (one run, which was noisy) | 60.1s | 38.0s | 1.6 | 1.4 |

The accuracy is unchanged: 0.53% of pixels were wrong with and without SIMD, for 200 random pixels in each of 57 views.

One of the 84 views was slower: *Flake*, by about 20%. Splitting down to 32 pixels avoids this, but the total speedup is then 1.7 instead of 1.9. *Cerebral Spin*, which has 500,000 iterations, was also about 15% slower, although most of its time is spent on the reference orbit.

These didn't help:

- **More lanes.** 8 to 24 lanes were slower than 4.
- **Fewer terms for small tiles.** Continuing below 32 pixels with 4, 8 or 12 terms was 24% to 42% slower on average. When 16 terms aren't enough, 8 are only enough for a much smaller tile.
- **BLA relative to the center of each tile.** Only 0.4% of the remaining pixel iterations were in runs of at least 8 that would be linear, so there's almost nothing to skip.
- **Reusing the tree when zooming.** Tiles were only 15% of the time before SIMD, and the root was less than 1%. A zoom of 2 would only keep about a quarter of them.

### Keeping the lanes busy

*Added on 31st December 2026.*

An iteration using perturbation took 30 cycles, which is twice as long as its arithmetic. There were two reasons:

- A mask was used to go back to the start of the reference orbit. So the position in the reference orbit depended on the entire iteration, and the next value couldn't be loaded until it had finished. Now this is a branch, which is rarely taken (0.8% of iterations in *Voyage*) so is predicted correctly.
- The values of the reference orbit were stored in an array one at a time, and then loaded as a vector, which stalls. Now the lanes use explicit vector types, and stay in registers. Neither change helps much without the other.

An iteration now takes 14 cycles, and the results are identical. The total time of 85 views of up to 150,000 iterations at 500x500 fell from 15.2s to 13.0s. Splitting down to 128 pixels instead of 64 made no difference, and 256 was slower.

### Stopping for bilinear approximation

*Added on 31st December 2026.*

The loop stops all of the lanes when one of them could use a step from the `bilinear_table`. In *Deep e-244* 81% of calls only did one iteration, for two reasons:

- Often there was no step, because steps only start at every 4th iteration, or $\epsilon$ was too large. Now `bilinear_table::has_step()` is tested before stopping.
- A step often ends by going back to the start of the reference orbit, where the next step is one iteration away. Now `check()` does that iteration itself.

This only saves 3% in *Deep e-244* (335ms to 324ms using one thread), and about 9% in a cubic Julia set. The results are identical.

Imagina takes 189ms in the same place. It isn't due to these:

| Tried | Result |
|---|---|
| A tolerance of $2^{-24}$ like Imagina, instead of $2^{-40}$ | 7% faster, but 0.53% of pixels are wrong by more than an iteration, instead of 0.03% |
| Not calculating the derivative in the loop | 2% faster |
| Flushing denormal numbers to 0 | 3% faster |
| Keeping neighbouring pixels together in the lanes | Slower |
| Imagina without its "AT", which iterates an entire period as $z^2+c$ | Imagina takes the same time |

Imagina does more vector iterations and steps for each pixel (39.5 instead of 28), but all 4 lanes are at the same position in the reference orbit, so steps are also vectorized, and nothing is done one lane at a time. Here the lanes are independent, and about half of the time is spent outside the loop. Independent lanes are much better when there are few steps.

Vectorizing the steps doesn't help, because independent lanes are hardly ever ready at the same time. The branch `simd-skips` has a prototype that uses steps without leaving the loop. Using one thread:

| | Lanes for each step | *Deep e-244* | *Magnum Opus Ex* | Cubic Julia set | *Voyage* |
|---|---|---|---|---|---|
| One lane at a time, using `check()` | 1 | 325ms | 817ms | 1319ms | 610ms |
| A different step for each lane | 1.1 | 405ms | 885ms | 1580ms | 608ms |
| The same step for all lanes at the same position | 1.1 | 391ms | 859ms | 1497ms | 613ms |
| Also starting 4 pixels at the same time (not on the branch) | 2.2 | 329ms | 786ms | 1609ms | 837ms |

Starting 4 pixels together makes lanes wait for the slowest one, which costs more than it saves nearly everywhere.

## Shallow views

*Added on 31st December 2026.*

In shallow views, a `double` is accurate enough to calculate $z \rightarrow z^N + c$ without a reference orbit, and BLA skips almost nothing. So `pixel_lanes::iterate_directly()` does this instead, if pixels are at least $2^{-33}$ apart. An iteration takes 8 cycles instead of 30 (or 14 since the change below), because it doesn't need to load the reference orbit, or test whether to go back to its start. The tiles still use perturbation. The state of a pixel is also a valid perturbation from the start of the reference orbit, where $Z=0$, so looking for cycles and calculating slopes is the same as before.

Milliseconds at 800x600 using 8 threads, measured using `mandelbrot-bench`:

| View | Radius | With perturbation | Directly |
|---|---|---|---|
| Whole set | 1.25 | 23 | 15 |
| Seahorse | 4.7e-4 | 38 | 24 |
| Voyage | 4.1e-6 | 250 | 126 |

The limit is due to accuracy, not speed. In 33 places, with 400 random pixels in each, and without using series so that entire orbits are calculated directly:

| Distance between pixels | Wrong with perturbation | Wrong directly |
|---|---|---|
| $2^{-30}$ | 320 | 302 |
| $2^{-32}$ | 361 | 348 |
| $2^{-34}$ | 579 | 577 |
| $2^{-35}$ | 25 | 697 |

Above a radius of 2.2e-9, the reference orbit is also calculated using a `double`, so perturbation isn't any more accurate. The last row is below this. When using series, the difference is smaller (28 and 73 in the last row) because the tiles calculate the first part of each orbit.

## Comparison with optimized BLA

*Added on 1st January 2027.*

The comparisons above are with the usual calculation, which doesn't use SIMD, so they exaggerate how much is due to the
tree. `calculate_tiles()` can now calculate every pixel separately, using `tile_method::separate`. It uses the same
threads, SIMD, table and derivatives, and the only difference is that pixels don't share iterations. (A tolerance of 0
isn't the same, because tiles still share iterations while the higher terms are exactly 0.)

These changes made separate pixels up to 2.8 times faster than only using independent lanes:

- **Starting together.** `pixel_lanes::iterate_together()` keeps 2x2 pixels at the same position in the reference orbit
  until they separate, and then they use independent lanes. Steps from the `bilinear_table` are vectorized. This also
  helps the tree, by up to 24% in the cubic Julia set.
- **Scaled starts.** In deep views, epsilon is divided by a power of 2 until it's large enough for a `double`, instead of
  using `high_exponent_real`. Previously, pixels that started or became too small were finished without SIMD.
- **Flushing denormal numbers to 0**, see [flush_denormals.hpp](../include/flush_denormals.hpp). This saves about 35% (excluding the reference orbit) in
  *Magnum Opus Ex* and 20% in *Deep e-244*, or 13% in *Deep e-244* when using the tree.

Milliseconds using `mandelbrot-bench` with 8 threads, on an Intel Core i5-1240P at 1900x1200:

| View | Separate | Tree | Speedup |
|---|---|---|---|
| Whole set | 64 | 59 | 1.1 |
| Seahorse | 185 | 126 | 1.5 |
| Voyage | 732 | 572 | 1.3 |
| Flare | 161 | 56 | 2.9 |
| Just Julia | 1626 | 242 | 6.7 |
| Another cartwheel | 2556 | 705 | 3.6 |
| Flower | 816 | 101 | 8.1 |
| Tick Tock | 1468 | 349 | 4.2 |
| Deep e-244 | 483 | 297 | 1.6 |
| Cornflowers | 351 | 79 | 4.4 |
| Magnum Opus Ex | 1210 | 532 | 2.3 |
| Cubic Julia 2 | 1501 | 866 | 1.7 |

The average is 2.7, or 2.2 at 800x600. The accuracy is the same: for 200 random pixels in each of 48 views of up to
20,000 iterations, 0.56% were wrong using separate pixels, 0.52% using the tree and 0.53% using the usual calculation.

## Limits

The tree can't help when:

- The time is spent on the reference orbit and its table, for example *Mandelbrot 5*, *Magnum Opus Ex* and other views with many iterations but few pixels to share them.
- Neighbouring pixels have unrelated orbits for much of their length. In *Blackstar*, only 56% of the iterations could be shared.

## Using it in the applications

Call `AnimatedRenderer::enable_orbit_tree()`. In `mandelbrot-qt`, this is *Orbit tree* in the *Rendering* menu, and is on by default. It's off by default in the library.

`fractal_calculation::calculate_tiles()` calculates an image in tiles, and is implemented for all of the Mandelbrot sets. Other fractals carry on calculating points. The tree uses the same reference orbit as the usual calculation, including when it's reused from the previous view. Pixels that are already known, or that can be copied using a symmetry, are skipped.

The image appears in tiles, instead of getting gradually sharper. If a calculation is interrupted, for example when zooming continuously, then the parts that weren't reached stay blurred. The slowest parts of the image are often the last to appear.

*Use symmetry* is off by default in `mandelbrot-qt`, because finding a symmetry often takes longer than the tree needs to calculate the whole image. In a spot check of 35 bookmarks at 1100x760 with 10 threads, the tree took 19.2s without symmetry and 28.9s with it. It was over 10% slower in 12 views (*Magnum Opus Ex* took 3.6s instead of 1.4s), and over 10% faster in 7 (*Wireframe* took 1.1s instead of 2.1s).

To repeat the measurements, run `bench_orbit_tree` with the path of `bookmarks.json`. It also accepts options such as `size=1000 terms=8 samples=300`. The tests are in [orbit_tree_tests.cpp](../test/orbit_tree_tests.cpp).
