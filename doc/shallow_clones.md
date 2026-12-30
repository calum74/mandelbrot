# Shallow clones: finding the same view with fewer iterations

Claude (Claude Opus 5.6, Anthropic), 28th December 2026

Given a view of the Mandelbrot set, is there a *similar but shallower* view, whose orbits are one iteration shorter? Such a view would be scaled and rotated, but would otherwise look the same.

The answer is *yes, approximately, and often*. This article explains why these "shallow clones" exist, how to find them, and how to calculate the scale and rotation that superimpose a clone onto the original. The method is implemented in [shallow_clone_impl.hpp](../src/shallow_clone_impl.hpp).

![Three similar images of the Mandelbrot set](shallow_clones.jpg)

*Figure 1: A view (left), its clone (middle), and the clone of its clone (right). They are different places, with radii of 3.0e-61, 5.3e-61 and 1.8e-60. Each has been rotated to line up with the first.*

The article mixes three kinds of statement: established theorems, which are cited; short derivations, which are given in full; and approximations that are justified by argument and by numerical tests, but not proved. The last kind are identified as they arise.

## Notation

We use the generalised Mandelbrot set $z \rightarrow z^N + c$, where $N=2$ is the usual case. The orbit of the critical point is

$$z_0 = 0, \qquad z_{n+1} = z_n^N + c$$

and we write $z_n(c)$ when we need to say which $c$ we mean. We need two derivatives:

- $B_n = dz_n/dc$, which says how far $z_n$ moves when we move $c$. It satisfies $B_0=0$ and $B_{n+1} = Nz_n^{N-1}B_n + 1$.
- $A_n = dz_n/dz_1 = \prod_{i=1}^{n-1} N z_i^{N-1}$, which says how far $z_n$ moves when we move the start of the orbit but keep $c$ fixed.

A *nucleus* is the centre of a minibrot (a small copy of the Mandelbrot set). If the minibrot has period $P$ then its nucleus $c_0$ is a solution of $z_P(c_0) = 0$. For a nucleus, we write $A = A_P$ and $B = B_P$.

## The idea

The picture around a nucleus $c_0$ is determined by its orbit. So we look for a second nucleus $c_1$, whose orbit is the same except that $p$ iterations have been skipped at step $j$:

$$
z_n(c_1) \approx
\begin{cases}
z_n(c_0) & n < j \newline
z_{n+p}(c_0) & n \ge j
\end{cases}
$$

Then $c_1$ has period $P-p$. Ideally $p=1$.

Skipping iterations does no harm if $z_{j+p} \approx z_j$, because then the orbit joins up again. This happens when the orbit *lingers* near a repelling fixed point (for $p=1$) or a repelling cycle of period $p$. An orbit can spend a long time there, spiralling slowly outwards, and those are the spirals that we see in the image. The clone simply spends one turn less.

### Clones are never exact

**Proposition.** If $z_n(c_1) = z_{n+p}(c_0)$ for two consecutive values of $n$, then $c_1 = c_0$.

Proof: Let these be $n$ and $n+1$. Then

$$c_1 = z_{n+1}(c_1) - z_n(c_1)^N = z_{n+p+1}(c_0) - z_{n+p}(c_0)^N = c_0. \qquad \square$$

So the only exact clones are places that are clones of themselves. These have $z_n(c_0) = z_{n+p}(c_0)$ where the orbit isn't initially periodic, which is the definition of a *Misiurewicz point*. Tan Lei [1] proved that the Mandelbrot set is asymptotically self-similar about every Misiurewicz point: magnifying by the right factor leaves the picture unchanged, except for a rotation. The same paper proves that it is asymptotically similar to the Julia set at the same point.

Every other clone is an approximation, whose quality depends on how close $c_1$ is to $c_0$.

## Why clones exist

Take $p=1$, and let $M$ be a Misiurewicz point whose orbit lands on a repelling fixed point $\alpha$ at step $q$. The multiplier of the fixed point is

$$\rho = N\alpha^{N-1}, \qquad |\rho| > 1$$

meaning that nearby points move away from $\alpha$ by a factor of $\rho$ with each iteration. For $c$ close to $M$, the fixed point moves to $\alpha(c)$, and the distance of the orbit from it is, to first order,

$$z_{q+k}(c) - \alpha(c) \approx \rho^k (B_q - \alpha')(c - M), \qquad \alpha' = \frac{d\alpha}{dc} = \frac{1}{1-\rho}. \tag{1}$$

Here we assume that $B_q \ne \alpha'$, that is, that $M$ is a simple solution.

Suppose that a nucleus lingers near $\alpha$ for $k$ iterations and then leaves by a particular route to return to 0. Whatever $k$ is, it must leave $\alpha$ through nearly the same point, so (1) must have nearly the same value. Therefore there is a sequence of nuclei with

$$c^{(k)} - M \approx \kappa\rho^{-k} \tag{2}$$

for some constant $\kappa$, whose periods increase by 1 each time. Consecutive members of this sequence are each other's clones, and so

$$\boxed{c_1 - M \approx \rho\,(c_0 - M)} \tag{3}$$

The clone is found by moving outwards from $M$ by a factor of $|\rho|$ and rotating by $\arg\rho$. The accumulation of minibrots at Misiurewicz points, and the convergence of their shapes, was studied by Eckmann and Epstein [2].

The two orbits then stay close together. Let $D = c_1 - c_0$, and let $e_n$ be the difference between corresponding points after the skip. Since $e_{n+1} \approx N z_n^{N-1} e_n + D$, we can solve *backwards* from the end, where both orbits are 0:

$$e_n \approx \frac{e_{n+1} - D}{N z_n^{N-1}}$$

Going backwards, errors shrink wherever the orbit is expanding. So $e_n$ is typically of the order of $|D|$ all the way along the orbit, however long it is. By (2), $D$ shrinks exponentially with $k$, so the longer an orbit lingers, the better its clone.

## The scale and rotation

Finding $c_1$ tells us where to look, but not how much to magnify. A single number isn't quite enough, because *different features scale by different amounts*.

### Returns to zero

Consider a point $c_0 + d$ close to the nucleus. When its orbit first returns to the neighbourhood of 0, it's at $w_1 \approx Bd$. The next lap raises this to the power of $N$, then multiplies it by $A$, giving

$$w_{k+1} \approx A w_k^N + Bd. \tag{4}$$

If we substitute $w = A^{-1/(N-1)}x$ then this becomes $x_{k+1} = x_k^N + \gamma$, where

$$\gamma = d/s, \qquad s = \frac{1}{B A^{1/(N-1)}}.$$

This is the original Mandelbrot iteration again. It explains why there is a minibrot here, and shows that its size and orientation are given by the complex number $s$. This argument is known as renormalisation, and is made rigorous by Douady and Hubbard's theory of polynomial-like mappings [3]. For $N=2$, $s = 1/(AB)$ is the same as the size estimate $1/(\beta\Lambda^2)$ that is widely used in fractal software [4, 5], because $\Lambda = A$ and $\beta = B/A$.

### Matching the returns

Outside the minibrot, where $|\gamma|$ is large, the first term of (4) dominates after the first return. Then

$$w_m \approx A^{\frac{N^{m-1}-1}{N-1}}(Bd)^{N^{m-1}}. \tag{5}$$

A feature of the image is created when the orbits of nearby points finally separate, during some lap $m$. For that feature to look the same in both images, $w_m$ must be the same. Writing $A, B$ for the original, $\hat A, \hat B$ for the clone, and solving (5) for the ratio of the displacements $d_1$ and $d_0$:

$$\boxed{f_m = \frac{d_1}{d_0} = \frac{B}{\hat B}\left(\frac{A}{\hat A}\right)^{e_m}, \qquad e_m = \frac{1-N^{1-m}}{N-1}} \tag{6}$$

This is a complex number. The clone is larger by a factor of $|f_m|$, and rotated anticlockwise by $\arg f_m$.

Taking a fractional power gives a choice of $N^{m-1}$ roots. This is harmless: they differ by rotations of $1/N^{m-1}$ of a turn, and (5) shows that $w_m$, and so the feature itself, is symmetrical under exactly those rotations.

### The exponents 1, 3/2, 7/4 ... 2

In the situation of (2), the clone's orbit misses one step near $\alpha$, so both $A/\hat A$ and $B/\hat B$ tend to $\rho$. For $N=2$, (6) becomes

$$f_m \approx \rho^{\,2 - 2^{1-m}}$$

| $m$ | Feature | Scale |
|---|---|---|
| 1 | Position relative to $M$, and the surrounding spirals | $\rho$ |
| 2 | First embedded Julia set, with 2-fold symmetry | $\rho^{3/2}$ |
| 3 | The next one, with 4-fold symmetry | $\rho^{7/4}$ |
| $\infty$ | The minibrot | $\rho^2$ |

Deep zoomers will recognise these numbers. Dinkydau's rule [6] says that after moving off-centre at a zoom level of $n$, the shape is doubled at a level of $1.5n$, then has 4-fold symmetry at $1.75n$, and that the minibrot is at a depth of $2n$. Equation (5) is one way to see where that rule comes from.

It also means that iterations aren't uniformly "one fewer". A point whose orbit makes $m$ laps before separating skips $p$ iterations in each of the laps in which it reaches the skip.

### Why the rest of the image matches

Once the orbits in the view have separated, they behave like points in the Julia set of $c_0$. In effect, each feature is a distorted copy of part of that Julia set. The clone shows a copy of the same part of the Julia set of $c_1$, which is almost identical because $c_1 \approx c_0$. That Julia sets do appear in the Mandelbrot set in this way has been proved, in a precise sense, by Kawahira and Kisaka [7].

This is the main step that I have argued but not proved. A proof would need to bound the difference between the two copies.

## The algorithm

### 1. Find the nucleus

Iterate from the centre of the view, and calculate $B_n$. A small view of radius $r$ is mapped to approximately a disc of radius $r|B_n|$ around $z_n$. When that disc contains 0,

$$|z_n| < r|B_n|$$

we expect a nucleus of period $n$ in the view. Find it using Newton's method on $z_n(c) = 0$ [8]. If this doesn't lead to a clone, carry on to the next candidate.

### 2. Find where to skip

For $p = 1, 2, 3...$ look for steps $j$ where $|z_{j+p} - z_j|$ is small, and is a local minimum. Start with the smallest $p$.

Often $p=1$ isn't possible. For example, near a minibrot of period 3, an orbit can spend a long time visiting three separate regions in turn. During that time $z_{j+1}$ is nowhere near $z_j$, and the least that we can skip is a whole cycle of 3.

If the view is close to another minibrot of lower period, then the orbit repeats nearly the same lap several times before it reaches 0. The same iterations should then be skipped in every lap, so we also look for repetitions of step $j$.

### 3. Predict the clone

We could find $M$ and use (3), but there is no need. We want $z_j(c_1) \approx z_{j+p}(c_0)$, and to first order this is

$$c_1 \approx c_0 + \frac{z_{j+p} - z_j}{B_j}. \tag{7}$$

This also works where there is no obvious Misiurewicz point to use.

To compare it with (3), use (1) with $p=1$. The numerator is $(\rho-1)(B_j - \alpha')(c_0 - M)$, so

$$c_1 - c_0 \approx (\rho - 1)\left(1 - \frac{\alpha'}{B_j}\right)(c_0 - M).$$

This is (3), with a relative error of $|\alpha'/B_j|$. The error arises because the fixed point moves with $c$. It's small if $j$ isn't too close to the start of the orbit, and is removed by the next step.

### 4. Refine the clone

Finally we need to solve $z_{P-p}(c_1) = 0$. Applying Newton's method directly to (7) usually fails for deep views, because the last iterations are so sensitive to $c$ that the prediction is outside the region where Newton's method converges.

Instead, extend the match in stages. First solve $z_n(c_1) = z_{n+p}(c_0)$ for $n = j$, and then for larger and larger $n$. After solving for step $n$, the remaining error in $c_1$ is about $|D|/|B_n|$. Newton's method converges at a later step $i$ if this error, multiplied by $|B_i|$, is less than about 1. So each stage can go as far as

$$|B_i| \lesssim |B_n| / |D|.$$

This needs high precision, because $c_1$ can be a long way from $c_0$ compared with the size of the view.

Then check that the whole orbit of $c_1$ really does follow the orbit of $c_0$, apart from the skip.

### 5. Choose the scale

Estimate $m$ by following the size of the view, starting from $|w_1| = r|B|$ and applying (4), and counting how many times it passes the skip while still small.

This is only an estimate. So calculate $f_{m-1}$, $f_m$ and $f_{m+1}$ using (6), and test each of them: pick 150 points in the original view, transform them by $f$, and compare the escape times in the two views. The points are iterated relative to the two nuclei, going back to the start of the reference orbit when necessary (see [orbit resetting](orbit_resetting.md) and [9]). The best rank correlation wins. If it's less than 0.6 then the clone is rejected, and the search continues.

### 6. Transform the view

If the original view has centre $v$, radius $r$ and rotation $\theta$, then the clone has

$$v' = c_1 + f(v - c_0), \qquad r' = |f|r, \qquad \theta' = \theta + \arg f$$

and the two images are superimposed.

### 7. Match the colours

The clone is shallower, so if colours are chosen by depth (the number of iterations) then they are slightly different. In a good clone, almost every point is shallower by *the same amount*. So we add a constant offset to the depth when choosing its colour, without affecting the calculation. The offset accumulates when finding clones of clones.

For the offset, we use the median difference between the escape times that were calculated in step 5. This is usually the number of iterations skipped, but is larger if the orbits skip iterations more than once.

| View | Iterations skipped | Offset | Pixels within 0.5 of the median difference |
|---|---|---|---|
| Untitled 5 | 3, 3, 3 | 3, 3, 3 | 99%, 99%, 99% |
| Myosis 2 | 1, 2, 2 | 1, 2, 2 | 95%, 90%, 92% |
| Nested Julias | 2, 16, 16 | 4, 16, 16 | 15%, 40%, 39% |
| Hairball | 10, 2, 12 | 39, 9, 53 | 2%, 3%, 1% |

In the last two views the depths are noisy, and the offset only matches the colours on average.

## Numerical checks

### A simple example

Listing 1 finds a sequence of clones around the Misiurewicz point $M \approx -0.22816 + 1.11514i$, which has $z_4 = z_3$ and $|\rho| \approx 3.0874$. It uses ordinary double precision, and doesn't need the refinement in stages because the views are shallow.

```py
# Listing 1
def orbit(c, period):
    z, A, B, points = 0, 1, 0, [0]
    for n in range(period):
        if n > 0:
            A *= 2 * z
        z, B = z * z + c, 2 * z * B + 1
        points.append(z)
    return points, A, B

def nucleus(c, period):
    for _ in range(50):
        points, A, B = orbit(c, period)
        c -= points[-1] / B
    return c

def clone(c, period):
    z, _, _ = orbit(c, period)
    j = min(range(1, period - 1), key=lambda j: abs(z[j + 1] - z[j]))
    _, _, B = orbit(c, j)
    return nucleus(c + (z[j + 1] - z[j]) / B, period - 1)

def size(c, period):
    _, A, B = orbit(c, period)
    return 1 / (A * B)

M = -0.22815549365396182 + 1.1151425080399374j
c, period = nucleus(-0.228167 + 1.115138j, 12), 12

while period > 7:
    c1 = clone(c, period)
    print(period, "->", period - 1,
          "position x%.4f" % abs((c1 - M) / (c - M)),
          "size x%.4f" % abs(size(c1, period - 1) / size(c, period)))
    c, period = c1, period - 1
```

```
12 -> 11 position x3.0872 size x9.5297
11 -> 10 position x3.0869 size x9.5271
10 -> 9 position x3.0867 size x9.5247
9 -> 8 position x3.0874 size x9.5314
8 -> 7 position x3.0919 size x9.5812
```

As predicted, the distance from $M$ grows by a factor close to $|\rho| \approx 3.0874$ each time, and the size of the minibrot by a factor close to $|\rho|^2 \approx 9.5319$.

Using higher precision, the same sequence confirms the other formulas:

- **The exponents in (6).** For the nuclei of periods 24 and 23, I solved $w_m = 10^{-3}$ in both images and compared the displacements. $\log|d_1/d_0| / \log|\rho|$ is 1.0000, 1.5000 and 1.7512 for $m = 1, 2, 3$, compared with the predicted 1, 3/2 and 7/4. The ratio $d_1/d_0$ agrees with (6) to within 0.2%.
- **The error in (7).** For $j = 3, 5, 7$ the relative error is 0.06944, 0.007705 and 0.000814, which are the same as $|\alpha'/B_j|$ to all of the digits shown.

### Real views

These are from [clone_tests.cpp](../test/clone_tests.cpp), which finds three successive clones of each view. The last column is the correlation between the depths of the superimposed images, averaged over 5x5 pixels.

| View | Iterations skipped | Scale | Correlation |
|---|---|---|---|
| Untitled 5 | 3, 3, 3 | 2.86, 2.86, 2.86 | 0.9997, 0.9997, 0.9998 |
| Myosis 2 | 1, 2, 2 | 1.76, 3.47, 3.02 | 0.999, 0.998, 0.998 |
| Hairball | 10, 2, 12 | 69.8, 23.4, 18.9 | 0.961, 0.960, 0.969 |
| Nested Julias | 2, 16, 16 | 6.48, 1.08, 1.07 | 0.731, 0.968, 0.966 |

"Iterations skipped" is the difference between the periods of the nuclei.

In a test of 87 bookmarked views with $N=2$, a clone was found for 64. No clone was found for 16, and the other 7 were abandoned after 10 seconds.

## Limitations

- **Orbits that don't linger.** If there's no $j$ where $z_{j+p} \approx z_j$, then there is no reason to expect a good clone.
- **Running out of steps.** Each clone lingers for less time than the last, so $D$ grows and repeated clones become less accurate.
- **Views very close to another minibrot.** Step 4 assumes that the two orbits agree closely at every step. But by (6), corresponding points return to 0 at slightly different distances, $\hat B d_1 = (A/\hat A)^{e_m} B d_0$ instead of $Bd_0$. When the nucleus itself makes close returns to 0 during its orbit, this difference is amplified by the next lap, and the match fails. A solution would be to clone the lower period minibrot first, then rescale each return accordingly. This hasn't been implemented.
- **Parabolic points.** Near the cusp of a minibrot, $\rho \approx 1$ and the approximation (1) is poor. Equation (7) can still be used, but this case hasn't been studied.
- **It isn't a rendering shortcut.** The images are similar, not identical.

## What is new here?

The ingredients are known: self-similarity at Misiurewicz points, the size estimate, renormalisation, and the 3/2 and 7/4 rule. I'm not aware of a previous description of the whole method, that is, removing iterations from the orbit of a nucleus in order to find a clone, refining it in stages, and using (6) to superimpose the images. However, I haven't made an exhaustive search, and would not be surprised if it has been done before.

The question was posed by Calum Grant.

## References

1. Tan Lei, [Similarity between the Mandelbrot set and Julia sets](https://math.univ-angers.fr/~tanlei/papers/similarityMJ.pdf), *Communications in Mathematical Physics* 134, 587-617 (1990).
2. J.-P. Eckmann and H. Epstein, [Scaling of Mandelbrot sets generated by critical point preperiodicity](https://projecteuclid.org/journals/communications-in-mathematical-physics/volume-101/issue-2/Scaling-of-Mandelbrot-sets-generated-by-critical-point-preperiodicity/cmp/1104114126.pdf), *Communications in Mathematical Physics* 101, 283-289 (1985).
3. A. Douady and J. H. Hubbard, [On the dynamics of polynomial-like mappings](https://www.numdam.org/articles/10.24033/asens.1491/), *Annales scientifiques de l'École Normale Supérieure* (4) 18, 287-343 (1985).
4. [Windows of periodicity scaling](https://ibiblio.org/e-notes/MSet/windows.htm), MSet e-notes (2013). This follows J. A. Yorke, C. Grebogi, E. Ott and L. Tedeschini-Lalli, *Scaling behavior of windows in dissipative dynamical systems*, *Physical Review Letters* 54, 1095 (1985), and B. R. Hunt and E. Ott, *Structure in the parameter dependence of order and chaos for the quadratic map*, *Journal of Physics A* 30, 7067 (1997).
5. Claude Heiland-Allen, [Size estimate](https://mathr.co.uk/web/m-size-estimate.html), mathr.co.uk (2022).
6. Dinkydau, quoted in [Fractals/Iterations in the complex plane/sculpt](https://en.wikibooks.org/wiki/Fractals/Iterations_in_the_complex_plane/sculpt), Wikibooks. The quotation notes that the rule is unproven and has exceptions.
7. T. Kawahira and M. Kisaka, [Julia sets appear quasiconformally in the Mandelbrot set](https://arxiv.org/abs/1804.00176), arXiv:1804.00176 (2018, revised 2024).
8. Claude Heiland-Allen, [Nucleus](https://mathr.co.uk/web/m-nucleus.html), mathr.co.uk.
9. Zhuoran, [Another solution to perturbation glitches](https://fractalforums.org/fractal-mathematics-and-new-theories/28/another-solution-to-perturbation-glitches/4360), fractalforums.org (2021).

I consulted 1 (the introduction), 4, 5, 6 and 8 directly, and 7 through its abstract. I cite 2, 3, 9 and the two papers named in 4 from bibliographic records and secondary sources.
