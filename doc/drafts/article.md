*Work in progress*

# So you want to view the Mandelbrot set?

The Mandelbrot set is a simple yet beautiful mathematical object, illustrating how even simple mathematical rules can yield infinite complexity. The Mandelbrot set is a view of the complex plane, where each point on the plane represents a complex number composed of a "real" component along the x axis, and its "imaginary" component along the y axis.

To draw the Mandelbrot set, repeatedly move each point $c$ in the plane according to the rule

$$
    z \rightarrow z^2 + c
$$

where $z$ and $c$ are points in the plane. Something strange will happen. The sequence of points $z$, called an "orbit", will jiggle around the origin, and will either "escape" to infinity, or carry on jiggling forever. The reason this happens is because the operation $z^2$ will square the length and double the angle of the vector $z$, and the $+$ operation will join the vectors like sides of a triangle. Figure 1 shows the visual interpretation of these two complex number operations. Together, these two operations can pull the point $z$ back towards the origin, perhaps an infinite number of times.

Figure 1: Geometric interpretation of squaring and adding complex numbers

Figure 1 shows two different orbits. Figure 1a shows an orbit that escapes, but a point close by in Figure 1b does not escape. Figure 1c shows a much more chaotic orbit, which is often the case. We can't generally predict what any point $c$ will do without simulating it, which we do using a loop. Listing 1 shows a complete Python program for drawing a Mandelbrot set.

Figure 2: An orbit (a) escaping, (b) not escaping (c) chaotic

```py
# Listing 1
import matplotlib.pyplot as plt

def mandelbrot(c: complex, max_iter=100):
    z: complex = 0
    for n in range(max_iter):
        z = z * z + c
        if abs(z) > 2:
            return n
    return max_iter

W, H = 600, 400
image = [[mandelbrot(complex(-2 + 3 * x / W, -1 + 2 * y / H)) for x in range(W)]
         for y in range(H)]

plt.imshow(image, extent=(-2, 1, -1, 1), origin="lower", cmap="inferno")
plt.show()
```

Figure 3 shows the output of Listing 1. The colour at each point represents the number of iterations (times around the loop) taken by `mandelbrot`, rather than the simple yes/no of whether the point escaped or not.

Figure 3: The Mandelbrot set drawn by Listing 1.

The parameter `max_iter` is needed to prevent the function `mandelbrot` going into an infinite loop, because we don't generally know how many iterations a point will need before it escapes. The condition `abs(z) > 2` guarantees that a point will escape. Setting `max_iter` too high makes the algorithm very slow, but setting it too low will miss important detail. This parameter is sometimes called a "bailout".

Python, like most programming languages, supports complex numbers, so the expression `z = z * z + c` is actually performing arithmetic on complex numbers. Since we are mainly interesting in visualisation, we can do away with complex numbers entirely and consider the `mandelbrot` function as a function over two float variables `x` and `y` - the result is the same. The real-number version of the `mandelbrot` function is shown in Listing 2.

```py
# Listing 2
def mandelbrot(x: float, y: float, max_iter: int = 100) -> int:
    zx = zy = 0.0
    for n in range(max_iter):
        zx, zy = zx * zx - zy * zy + x, 2 * zx * zy + y
        if zx * zx + zy * zy > 4:
            return n
    return max_iter
```

## Going deeper

As you zoom deeper and deeper into the Mandelbrot set, revealing ever more detailed structures, you will quickly hit some limits. 

Firstly you will run out of arithmetic precision at around 1e-14, so the output becomes blocky and pixellated. The `double` datatype only holds 53 bits of precision, so is actually not precise


Naturally the Mandelbrot set goes much deeper, infinitely deeper, and we want to see it! Secondly, the number of iterations can get very high, which slows things down even more and requires to user to keep on upping the number of iterations.

Numerical precision can be improved using 128-bit floating point values, and then by using a bespoke arbitrary precision fixed point numerical library. But 128-bit numbers only get you so far, and arbitrary-precision numbers no longer benefit from hardware floating point implementations in your CPU/FPU.

*Perturbation theory* is a way to regain precision without using arbitrary fixed point arithmetic at every point. Firstly, a *reference orbit* is calculated at a single point, typically the center of the image. The reference orbit is calculated with a full precision numerical library, but each $z$ value in the orbit can be mapped to a pair of `double`s at a much lower precision. The remaining calculation can be done using `double`s, which is much faster.

Suppose we have computed a reference orbit $z_i \in \Complex$, and we want to compute a new orbit $z'_i$. Let the distance between the two orbits $\delta_i = z'_i - z_i = {z'_{i-1}}^2 + c' - z_{i-1}^2 - c = (z_{i-1} + \delta_{i-1})^2 - z_{i-1}^2 + c' - c = 2z_{i-1}\delta_{i-1} + \delta_{i-1}^2 + \delta$. This gives is a way to calculate $\delta_i$, the distance from the reference orbit, using only the previous distance from the reference orbit, and this keeps the entire calculation on the order of $\delta$, and vastly extends the precision of our calculation using machine floating point hardware.

There's a very small detail needed for an implementation, which is that the reference orbit might be shorter than the orbit we need to calculate. In this case, surprisingly we can actually wrap the reference orbit, by going back to its start and replacing $\delta_i$ by the whole value $z_i + \delta_i$. See [Rebasing](#rebasing).

This has now extended our radius down to about 1e-300, but this is still not enough. `double`s contain 11 bits of exponent. To go even deeper, we need to implement a new type of number implemented as a `(double, int)` with an additional 32 bits of exponent. This is a bit of extra bookkeeping per number but can still exploit floating point hardware.

## Series approximation

Perturbation theory gives us extra precision, but does not reduce the number of iterations per pixel, meaning that at high depth, each point is still slow to calculate.

To address this, we can approximate $\delta_i$ using a series of the form $\delta_i = A_i\delta + B_i\delta^2 + C_i\delta^3 + ...$. Since $\delta$, our distance to the reference orbit, is extremely small at high zoom levels, $C_i\delta^3$ might be too small to affect the calculation. This gives us a way approximate the distance $\delta_i$ from the reference orbit at each iteration $i$ without iterating the entire orbit.

$$
\delta_i = A_i\delta + B_i\delta^2 + O(\delta^3)
$$
$$
\delta_i = 2z_{i-1}\delta_{i-1} + \delta_{i-1}^2 + \delta
$$
$$
         = 2z_{i-1}(A_{i-1}\delta + B_{i-1}\delta^2 + O(\delta^3)) + (A_{i-1}\delta + B_{i-1}\delta^2+ O(\delta^3))^2 + \delta$$

$$
         = 2z_{i-1}A_{i-1}\delta + 2z_{i-1}B_{i-1}\delta^2 + A_{i-1}^2\delta^2 + \delta + O(\delta^3)
$$
$$
         = (2z_{i-1}A_{i-1}+1)\delta + (A_{i-1}^2 + 2z_{i-1}B_{i-1})\delta^2 + O(\delta^3)
$$

Equating terms in $\delta$ and $\delta^2$, we get $A_i = 2z_{i-1}A_{i-1} + 1, B_i = A_{i-1}^2 + 2z_{i-1}B_{i-1}$. This gives us a method to compute the series $A_i$ and $B_i$ once per image, then use a binary search to determine for which $i$ $|z_i + \delta_i|>2$. The only snag is that this series does eventually diverge, because the terms also increase with each iteration, but it can still be used to skip large numbers of iterations at each pixel, and give us a starting $\delta_i$ for our perturbation sequence.

The idea of series expansion works for more terms, but we have shown just the first two terms in this example. Perturbation theory and series expansion also works for higher Mandelbrot powers, i.e. sequences of the form $z \rightarrow z^n + c$.

Exercise to the reader: Repeat this for three terms, deriving the equation for $C_i$.

## Orbit splitting

Every series has a "radius of convergence", giving the largest size of $\delta$ for which the series is accurate. (Strictly speaking, the full series converges everywhere, because $\delta_i$ is a polynomial in $\delta$. Here we mean the radius where the first few terms are accurate enough.) As the iterations progress, the terms $A_i...$ tend to get larger and larger, and the radius of convergence gets smaller and smaller. Eventually the radius of convergence is smaller than the region we want to calculate, and the series can no longer be used.

Previous series algorithms would have stopped at this point, and fallen back to the slow perturbation sequence, calculating the remainder of the sequence $\delta_i = 2z_{i-1}\delta_{i-1} + \delta_{i-1}^2 + \delta$ at each point.

Orbit splitting instead divides the region into 4 subregions, which each need a smaller radius of convergence, and therefore can be used for more iterations. The key step is that it is possible to translate the terms $A_i ...$ to the new orbit in constant time without recalculating the entire orbit.

Orbit splitting then resumes calculating the series in each subregion, and continues splitting regions to ensure that the radius of convergence is always larger than the region being calculated.

Once a region of at most 64 pixels would need to be split again, its pixels are calculated individually using the perturbation sequence. This also happens when some of the points in a region could be about to escape.

What is particularly nice with this algorithm is that there is no need to store terms for the entire orbit, and instead the storage is proportional to the number of pixels in the image, not the number of iterations, although the entire reference orbit still needs to be stored at `double` precision. The algorithm parallelises well because each split can be calculated independently.

The precise saving is not derived but experiments show this algorithm was on average 4x faster than our implementation of bilinear approximation (BLA).

## Equations for orbit splitting

This section contains everything needed to implement orbit splitting for $z \rightarrow z^N + c$, where $N \ge 2$. A tile (region) of the image is described by its current iteration only, so there are no orbits to store except for the reference orbit.

### Notation

The reference orbit is $z_0 = 0$, $z_{j+1} = z_j^N + c$, stored for $0 \le j \le L$. It ends at $L \ge 1$, which is the first iteration where $|z_L| \ge 2$, or the iteration limit $M$ if there isn't one.

A point $c + \delta$ has the orbit $z'_0 = 0$, $z'_{n+1} = z'^N_n + c + \delta$. The point escapes at the first iteration $n \le M$ where $|z'_n| > R$, for a constant $R \ge 2$. A larger $R$, such as 256, gives smoother colours.

A tile is a rectangle of pixels. It has a fixed center $c + d$ and radius $r$, which is the distance from its center to its furthest pixel. We give each point of the tile a coordinate $u$, where

$$
\delta = d + ru, \qquad |u| \le 1
$$

The state of a tile is $(n, j, \varepsilon, a_1, ..., a_K)$:

- $n$ is the number of iterations so far, and $j$ is the position in the reference orbit. These can be different, see [Rebasing](#rebasing).
- $\varepsilon$ is the distance of the center's orbit from the reference orbit. The center's orbit is at $w = z_j + \varepsilon$.
- $a_1, ..., a_K$ are the terms of a series $P(u) = \sum_{k=1}^K a_k u^k$, which is the distance of the orbit of $u$ from the orbit of the center.

These are the terms of the previous section, multiplied by a power of the radius: $a_1 = A_n r$, $a_2 = B_n r^2$, $a_3 = C_n r^3$ and so on. Scaling them means that their sizes can be compared directly, because $|u| \le 1$. We write

$$
S = \sum_{k=1}^K |a_k|
$$

so that $|P(u)| \le S$ everywhere in the tile.

The purpose of the state is to give the orbit of every point in the tile:

$$
z'_n = z_j + \varepsilon + P(u) + E(u), \qquad |E(u)| \le \rho \tag{1}
$$

$E(u)$ is the error from only having $K$ terms, and $\rho$ is a bound on it. An implementation doesn't need to calculate $\rho$. We use it to prove what the algorithm does. The proofs are for exact arithmetic, so they don't include rounding errors.

At the start, the tile is the whole image, and $n = j = 0$, $\varepsilon = 0$, all $a_k = 0$. Then (1) is true with $\rho = 0$, because $z'_0 = z_0 = 0$.

### Iterating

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

The coefficient of $u^k$ in (3) only uses terms up to $a_k$. Therefore discarding the terms after $a_K$ doesn't affect the terms that we keep, and until a tile is split (or [skips iterations](#skipping-iterations)) they are the exact coefficients. With $d = 0$ and $N = 2$, dividing by $r^k$ gives $A \leftarrow 2zA + 1$ and $B \leftarrow 2zB + A^2$ as before.

### Rebasing

The reference orbit ends at $z_L$, so we can't use (2) when $j = L$. Precision is also lost if $z_j$ and $\varepsilon$ almost cancel out. Both are solved by *rebasing* (Zhuoran, 2021), which goes back to the start of the reference orbit. After each iteration:

$$
\text{if } j = L \text{ or } |z_j + \varepsilon| < |\varepsilon| \text{ then } \varepsilon \leftarrow z_j + \varepsilon, \quad j \leftarrow 0 \tag{4}
$$

**Theorem 2.** Rebasing preserves (1), with the same $P$ and $\rho$.

*Proof.* The value of $z_j + \varepsilon$ is $w$ before rebasing, and $z_0 + w = w$ afterwards. $n$, $P$ and $E$ don't change. $\square$

**Theorem 3.** If (4) doesn't rebase, and the stored value of $z_j$ has a relative error of at most $\eta$, then this changes $w$ by at most $2\eta|w|$.

*Proof.* The change is at most $\eta|z_j| = \eta|w - \varepsilon| \le \eta(|w| + |\varepsilon|) \le 2\eta|w|$, because $|\varepsilon| \le |w|$. $\square$

So it's enough to store the reference orbit as `double`s, except that any $z_j$ that is too small for a `double` needs an extended exponent. Rounding it to 0 would be a relative error of 1.

### When to split

After each iteration, we check that the last two terms are small compared with the whole series:

$$
|a_{K-1}| + |a_K| \le \tau S \tag{5}
$$

If this is false, or if it can't be evaluated because of an overflow, then we discard the iteration, go back to the previous state, and split the tile. We use $K = 16$ and $\tau = 2^{-40}$. Two terms are needed because one of them could be 0 by symmetry.

**Theorem 4.** Let $a_{K+1}, a_{K+2}, ...$ be the discarded terms. If there is a $q < 1$ such that $|a_{k+2}| \le q|a_k|$ for all $k \ge K-1$, then (5) implies

$$
\sum_{k>K} |a_k| \le \frac{q}{1-q} \tau S
$$

*Proof.* The terms $a_{K+1}, a_{K+3}, ...$ are at most $q|a_{K-1}|, q^2|a_{K-1}|, ...$, which sum to at most $\frac{q}{1-q}|a_{K-1}|$. Similarly, $a_{K+2}, a_{K+4}, ...$ sum to at most $\frac{q}{1-q}|a_K|$. Add these and use (5). $\square$

This is the one step of the algorithm that isn't proved, because the condition on $q$ is an assumption about terms that we haven't calculated. In practice it works well. To have a guarantee, calculate $\rho$ using Theorem 1, and split when $\rho > \tau S$ instead of using (5). This costs more, because it needs the products that (3) discards.

### Splitting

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

**Theorem 5.** If (1) is true for the parent, then it's true for the child, with the same $\rho$.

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

**Theorem 6.** If a tile is split into quarters, so $s = |\Delta| = \frac{1}{2}$, then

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

### Finishing the pixels

A point can't escape while $|w| + S + \rho \le R$, because $|z'_n| \le |w| + S + \rho$ from (1). So before each iteration we check for

$$
|w| + S \ge R \tag{8}
$$

and if it's true, some of the points might be about to escape. ($\rho$ is negligible here, because $S$ is far larger.) There is no need to search for the iteration where a point escaped, because the tile always stops first.

A pixel at $u$ is then finished on its own, using the perturbation sequence. It continues from the $n$ and $j$ of the tile, starting with

$$
\delta_n = \varepsilon + P(u), \qquad \delta_{n+1} = \delta + \sum_{m=1}^N \binom{N}{m} z_j^{N-m}\delta_n^m \tag{9}
$$

and rebasing using (4), with $\delta_n$ instead of $\varepsilon$. It ends when $|z_j + \delta_n| > R$, or when $n = M$. This is correct because (9) is (2) for a tile whose center is the pixel. The only error is the initial $E(u)$.

To calculate the slope or the distance to the set, we also need the derivative $v_n = \frac{dz'_n}{d\delta}$. Differentiating $z'_{n+1} = z'^N_n + c + \delta$, and differentiating $P(u)$ with $u = (\delta - d)/r$, gives

$$
v_n \approx \frac{1}{r}\sum_{k=1}^K k a_k u^{k-1}, \qquad v_{n+1} = N(z_j + \delta_n)^{N-1}v_n + 1
$$

The first of these is approximate because it leaves out $E$. In deep images $v_n$ is too large for a `double`, so calculate $hv_n$ instead, by replacing $\frac{1}{r}$ with $\frac{h}{r}$, and $+1$ with $+h$.

### Skipping iterations

This step is optional, and is most useful in deep images. While a tile is very close to the reference orbit, only the linear part of (2) matters. *Bilinear approximation* (BLA) combines $l$ linear iterations into one step

$$
\varepsilon \leftarrow A\varepsilon + Bd, \qquad a_1 \leftarrow Aa_1 + Br, \qquad a_k \leftarrow Aa_k \quad (k > 1) \tag{10}
$$

$$
n \leftarrow n + l, \qquad j \leftarrow j + l
$$

Here $A$ and $B$ belong to the step, and aren't the terms of the series. A step can be used if

$$
|\varepsilon| + S \le e, \qquad |d| + r \le b, \qquad n + l \le M \tag{11}
$$

where $e$ and $b$ are the limits of the step. A single iteration from $z_j$ has

$$
A = Nz_j^{N-1}, \qquad B = 1, \qquad e = \frac{\tau|z_j|}{N-1}, \qquad b = \infty
$$

A step $(A_1, B_1, e_1, b_1)$ followed by a step $(A_2, B_2, e_2, b_2)$ is a step with

$$
A = A_2A_1, \qquad B = A_2B_1 + B_2, \qquad e = \min\left(e_1, \frac{e_2}{|A_1|}\right), \qquad b = \min\left(b_1, b_2, \frac{e_2}{|B_1|}\right) \tag{12}
$$

We calculate a table of these once per image. The shortest steps have 4 iterations, starting at $j = 1, 5, 9, ...$, and are made by appending one iteration at a time. Each level of the table then joins pairs of neighbouring steps from the level before, so it has steps of $l = 4 \cdot 2^i$ iterations that start at $j = 1, 1 + l, 1 + 2l, ...$. Only include steps that end at or before $z_L$, and discard any whose coefficients overflow or underflow. At each iteration, use the longest step that starts at $j$ and satisfies (11), or if there isn't one, use (2) and (3).

**Theorem 7.** Suppose that (11) is true, and that $\tau\log_2 l \le 1$. Then for every point in the tile, (10) is the same as performing $l$ iterations of (9), except that each iteration omits terms with a total size of at most $\tau\log_2 l$ relative to its linear term $Nz_j^{N-1}\delta_n$. Also, no point escapes before the last of these iterations.

*Proof.* Let $x_0 = \varepsilon + P(u)$, and let $x_{i+1} = Nz_{j+i}^{N-1}x_i + \delta$ be the linear part of (9). By (11), $|x_0| \le e$ and $|\delta| = |d + ru| \le b$.

*(i) The steps are correct.* $x_l = Ax_0 + B\delta$ is true for a single iteration. If it's true for two steps, then the result of both is $A_2(A_1x_0 + B_1\delta) + B_2\delta$, which is (12). Substituting $x_0$ and $\delta$ gives $(A\varepsilon + Bd) + (AP(u) + Bru)$, which is (10).

*(ii) The distance stays small.* Let $\hat{e}_i = \tau|z_{j+i}|/(N-1)$ be the limit for iteration $i$ by itself, and let $x_i = A^{(i)}x_0 + B^{(i)}\delta$, where $0 \le i < l$. We show by induction that

$$
|A^{(i)}|e \le \hat{e}_i, \qquad |B^{(i)}|b \le \kappa \hat{e}_i
$$

where $\kappa = 0$ for a single iteration, and $\kappa = \max(\kappa_1, 1 + \kappa_2)$ for a step made from two others. For a single iteration, $A^{(0)} = 1$, $B^{(0)} = 0$ and $e = \hat{e}_0$. (Here $0 \cdot \infty$ means 0, because $B^{(0)}\delta = 0$.) For two steps, the iterations of the first one still satisfy this, because $e \le e_1$ and $b \le b_1$. Iteration $i$ of the second has the coefficients $A_2^{(i)}A_1$ and $A_2^{(i)}B_1 + B_2^{(i)}$. Using (12), $|A_2^{(i)}||A_1|e \le |A_2^{(i)}|e_2 \le \hat{e}$, and $|A_2^{(i)}||B_1|b + |B_2^{(i)}|b \le |A_2^{(i)}|e_2 + |B_2^{(i)}|b_2 \le (1 + \kappa_2)\hat{e}$, where $\hat{e}$ is the limit for that iteration.

Appending single iterations gives $\kappa = 1$ when $l = 4$, and each level of the table adds 1. So $1 + \kappa = \log_2 l$, and $|x_i| \le |A^{(i)}|e + |B^{(i)}|b \le \hat{e}_i\log_2 l$.

*(iii) The omitted terms are small.* Let $y = (N-1)|x_i|/|z_{j+i}|$, so $y \le \tau\log_2 l \le 1$. Relative to the linear term, the omitted terms of (9) are at most

$$
\sum_{m=2}^N \frac{1}{N}\binom{N}{m}\left(\frac{y}{N-1}\right)^{m-1} \le \sum_{m=2}^\infty \frac{y^{m-1}}{m!} \le y(e_0 - 2) < y
$$

where $e_0 = 2.718...$. This uses $\frac{1}{N}\binom{N}{m} = \frac{1}{m}\binom{N-1}{m-1} \le \frac{(N-1)^{m-1}}{m!}$, and $y^{m-1} \le y$.

*(iv) Nothing escapes.* Each iteration starts from a value before the end of the reference orbit, so $|z_{j+i}| < 2$. Therefore $|z_{j+i} + x_i| < 2(1 + \tau\log_2 l)$, which is less than $R$ for any reasonable choice, such as $R = 256$. $\square$

The omitted terms in (iii) are errors in addition to $\rho$. The factor $\log_2 l$ is there because (12) allows both $\varepsilon$ and $\delta$ to be at their limits at the same time.

### Points inside the set

This step is also optional. Points inside the set never escape, so otherwise they need all $M$ iterations. If an orbit is close to a cycle of period $p$, then we can prove that a whole tile is inside the set.

Look for a cycle whenever $w$ returns close to the smallest value it has had recently, and let $p$ be the number of iterations between them. An orbit can linger for a long time near a cycle that isn't attracting, so if this fails, wait for a while before trying again. Improve $\zeta = w$ using Newton's method,

$$
\zeta \leftarrow \zeta + \frac{f^p(\zeta) - \zeta}{1 - \lambda}, \qquad \lambda = (f^p)'(\zeta) = \prod_{i=0}^{p-1} N\zeta_i^{N-1}
$$

where $f(z) = z^N + c + d$, $\zeta_0 = \zeta$ and $\zeta_{i+1} = f(\zeta_i)$. If this converges with $|\lambda| < 1$, choose a radius $q_0 > 0$, and calculate

$$
q_{i+1} = (|\zeta_i| + q_i)^N - |\zeta_i|^N + r \tag{13}
$$

**Theorem 8.** If $|\zeta_p - \zeta_0| + q_p \le q_0$, then every point of the tile is inside the Mandelbrot set.

*Proof.* Let $g(z) = z^N + c + \delta$ for any point in the tile, so $|\delta - d| \le r$. If $|z - \zeta_i| \le q_i$ then

$$
|g(z) - \zeta_{i+1}| \le |z^N - \zeta_i^N| + |\delta - d| \le (|\zeta_i| + q_i)^N - |\zeta_i|^N + r = q_{i+1}
$$

as in the proof of Theorem 1. So $g^p$ maps the disc $|z - \zeta_0| \le q_0$ to within $q_p$ of $\zeta_p$, which is inside the original disc. The orbits of all points in this disc are therefore bounded, so the filled Julia set of $g$ contains a disc. If the orbit of 0 escaped, then the filled Julia set would be a Cantor set (a theorem of Fatou and Julia), which can't contain a disc. So the orbit of 0 is bounded. $\square$

The search for $p$ is only a guess, but this doesn't matter, because nothing is assumed to be inside the set without satisfying Theorem 8. A good choice for the radius is $q_0 = 4(|\zeta_p - \zeta_0| + |\zeta'|r)/(1 - |\lambda|)$, where $\zeta'$ is the derivative of $\zeta_p$ with respect to $c$, given by $\zeta'_0 = 0$ and $\zeta'_{i+1} = N\zeta_i^{N-1}\zeta'_i + 1$. If there is a cycle but the theorem doesn't apply, then split the tile, because parts of it could be outside.

In deep views, nearly all iterations are skipped using bilinear approximation, and calculating a whole cycle could take longer than skipping to the end. So for single points, use the same steps to find $\lambda$ and $q_p$: a step multiplies $\lambda$ by $A$, and $q$ by $|A|$. It must be valid for the entire disc, and we add a bound on its error to $q$. The bound isn't completely rigorous, because it assumes that the terms of $B$ don't mostly cancel.

### The algorithm

1. Calculate the reference orbit using high precision, and optionally the table of steps (12).
2. Make a tile for the whole image, with $n = j = 0$, $\varepsilon = 0$ and all $a_k = 0$. Put it on a stack.
3. Take a tile from the stack, and repeat:
    1. If (8) is true, stop: some of its points could escape.
    2. If $n = M$, or Theorem 8 applies, then none of its points escape. The tile is finished. If there is a cycle but Theorem 8 doesn't apply, stop in the same way as for (5).
    3. Find the next state, using (10) if there is a step that satisfies (11), and otherwise (2) and (3).
    4. If (5) is false for the next state, stop, and keep the current state.
    5. Move to the next state, and rebase using (4).
4. If the tile stopped because of (8) and has at most 1024 pixels, or because of (5) and has at most 64 pixels, then finish each pixel using (9). Otherwise, put its children on the stack, using (6) and (7).
5. Continue from step 3 until the stack is empty.

**Theorem 9.** This always finishes, and gives every pixel a result.

*Proof.* Each repeat of step 3 increases $n$, which can't exceed $M$. Splitting divides the pixels of a tile between smaller tiles, and none of these are empty, because a side is only divided if it's at least 2 pixels long: a tile with more than 64 pixels has a longer side of at least 9, and if the shorter side is 1 then it isn't divided. So tiles can't be split forever, and each pixel is always in exactly one tile until it's finished. $\square$

The limits of 64 and 1024 pixels are a matter of speed and not of correctness. The second limit only shares out the work between threads, because (8) isn't solved by splitting.

A tile's children replace it on the stack, so the stack never has more than 3 tiles for each level of splitting, plus one. Each split halves the longer side of the tile, so the number of levels is only logarithmic in the size of the image. Different tiles don't depend on each other, so each thread can have its own stack.

**Extended exponents.** In very deep images, $d$, $r$, $\varepsilon$ and $a_k$ start off too small for a `double`. Store them with an extended exponent until $S > 2^{-800}$, then convert them to `double`s, and convert back if $S < 2^{-850}$. Anything that underflows a `double` is smaller than $2^{-1022}$, so while `double`s are in use it's less than $2^{-172}$ of the size of $S$.


## Implementation

The repo https://github.com/calum74/mandelbrot contains implementations in C++. These are used for "Mandelview" in the Apple App Store, as well as an open-source desktop application at https://github.com/calum74/mandelbrot-qt.

The implementation needs high precision fixed point arithmetic, implemented in ..., and high exponent doubles, implemented in .... 

## Further speedups

Of course, multiple threads can be used, for example by dividing the image up into N regions, where N is the number of threads to use. Another idea is to compute multiple reference orbits, for example 8 secondary reference orbits, as this makes the above Taylor series more precise. We can also identify the "center" of the image using Newton-Raphson to locate a fixed point, then exploit rotational symmetries in the image as we find them. (We later tried this, but it [wasn't worthwhile](../performance.md#copying-symmetrical-pixels).)


## Ergonomics

Fast computation is only half the problem. There will inevitably be images that are going to be very slow to compute even with the above speedups, where we should still aim for a fluid experience.

Computations should be done off the main GUI thread, and should quickly cancel when the user requests an action.

Smooth rendering is achieved by looking at the *magnitude* of the $z$ value as it escapes its orbit. Shading is achieved by calculating the normal vector of each point on the smooth distance surface, and using the scalar product with an imaginary light source in order to calculate the relative brightness at each point. The output is rendered as a pixmap which gives a high frame rate.

Figure: Shading off and on

Figure: Angle of incidence

When zooming in, we can start calculating the zoomed in view whilst still magnifying the original view, and this gives a smooth transition between the two views. 

Another common difficulty is automatically adjusting the colour gradient and the maximum number of iterations. Without this, the user must continously tweak these parameters to get a decent image.

Both of these can be adapted heuristically by looking at the actual depths in the image. The colour gradient is actually in segments in order to 

Figure: Linear segments

## Conclusion


## About the author

Calum Grant is the author of the open source projects `mandelbrot-qt`, `mandelbrot-ansi` and `mandelbrot`. He received a BA in Computer Science and Mathematics , and a PhD in computer science from the University of Cambridge.

## AI Declaration

Calum Grant ("the author") is the developer of this work. Claude Opus 5.6 ("AI") has been used to assist in the development of this work.

The `mandelbrot` and `mandelbrot-qt` project are substantially written by the author. Karatsuba multiplication was implemented by AI. The orbit splitting calculation was discovered and proved by the author, although Hastings has an earlier derivation that was not based on perturbation. Orbit splitting but was substantially implemented and extended by AI. AI has made countless improvements and bug fixes throughout the codebase. This article was written by the author, except for the section on Equations and proofs.

The iOS app was implemented entirely using AI. The desktop app was implemented by the author and improved by AI.

# Sources

See references.md.