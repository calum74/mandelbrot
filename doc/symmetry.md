# Symmetry

Images near a minibrot look the same after turning them by a half, a quarter or an
eighth of a turn. This page explains why, how to find the center of the symmetry, and
how to use it to avoid calculating every pixel. It uses the
[notation](theory.md#notation) of the theory page.

The approximations on this page are argued but not proved, so the code checks the
result by calculating points.

**Code:** [rotational_center.cpp](../src/rotational_center.cpp) finds the center, and
[pixel_symmetry.cpp](../src/pixel_symmetry.cpp) finds which pixels are the same.

## Nuclei

A *minibrot* is a small copy of the Mandelbrot set. Its center is called a *nucleus*,
and is a point $c_0$ whose orbit returns exactly to 0 after $P$ iterations. $P$ is its
period.

To find a nucleus in a view with radius $r$, iterate the center of the view, and its
derivative $v_n$, until

$$
|z_n| < r|v_n|
$$

The orbits of the points in the view are then spread over a disc that contains 0. So we
expect one of them to be at 0, which would make it a nucleus with period $n$. Solve
$z_n(c) = 0$ using Newton's method:

$$
c \leftarrow c - \frac{z_n(c)}{v_n(c)}
$$

If it converges to a point in the view then it's a nucleus. This is calculated relative
to the center of the view using perturbation, so only the first orbit needs high
precision.

## Returning to 0

Let $c_0$ be a nucleus with period $P$, and define two derivatives of its orbit:

$$
A = \frac{dz_P}{dz_1} = \prod_{i=1}^{P-1} N z_i^{N-1}, \qquad B = \frac{dz_P}{dc} = v_P
$$

$A$ says how far the end moves if only $z_1$ moves, and $B$ says how far the end moves
if $c$ moves, including its effect on $z_1$.

Consider a nearby point $c_0 + d$. Its orbit starts at 0, so after one period it's at
$w_1 \approx Bd$. Now suppose that it's at some small $w_k$. The next iteration gives
$w_k^N + c_0 + d$, which differs from $z_1$ by $w_k^N$ in addition to the effect of
moving $c$. After the whole period,

$$
w_{k+1} \approx A w_k^N + Bd \tag{1}
$$

This is a linear approximation of all iterations except for the first one, which is the
only one that is close to 0.

Let $w_k = A^{-1/(N-1)} x_k$. Then (1) becomes

$$
x_{k+1} = x_k^N + \gamma, \qquad \gamma = \frac{d}{s}, \qquad s = \frac{1}{B A^{1/(N-1)}} \tag{2}
$$

This is the original iteration again. So there is a copy of the Mandelbrot set here,
and $s$ is its size. It's a complex number, whose argument is the rotation of the copy.

## Why there is a symmetry

Outside of the minibrot, $|\gamma| > 2$, and $x_k$ grows like

$$
\gamma, \quad \gamma^N, \quad \gamma^{N^2}, \quad \dots
$$

Rotating $\gamma$ by $1/N$ of a turn doesn't change $\gamma^N$. So after the second
return, the orbits of the two points have merged, and the rest of the image is the
same. If the image depends on a later return, then rotations of $1/N^2$, $1/N^3$ and so
on are also symmetries. This is why the order of the symmetry increases towards the
minibrot.

### The center

More accurately, the returns are powers of the *Böttcher coordinate* of $\gamma$. This
is the limit of $x_k^{1/N^{k-1}}$, which from $x_2 = \gamma^N(1 + \gamma^{1-N})$ is

$$
\gamma(1 + \gamma^{1-N})^{1/N} \dots =
\begin{cases}
\gamma + \frac{1}{2} - \frac{1}{8\gamma} + \dots & N = 2 \newline
\gamma + \frac{1}{N}\gamma^{2-N} + \dots & N > 2
\end{cases}
$$

The symmetry is a rotation of this number around 0. For $N = 2$ there is a constant
term, so the center is at $\gamma = -\frac{1}{2}$. In the image, the center of
symmetry is

$$
\begin{cases}
c_0 - \frac{s}{2} & N = 2 \newline
c_0 & N > 2
\end{cases}
$$

The distance $s/2$ is much smaller than a pixel in most views, but not if the minibrot
is visible.

### Checking

A nucleus doesn't always have a visible symmetry. So the code takes points around the
center at three different distances, rotates each by $1/N$ of a turn, and iterates both
of them. It passes if the two orbits merge after the first period. The distance between
the two orbits, divided by the derivative, is the distance between a point and the
place with exactly the same value. This must be at most a tenth of the distance from
the center.

## Copying pixels

A rotation is only useful for copying pixels if it moves pixels onto other pixels. The
only ones that do are half turns and quarter turns, so $N$ must be even.

The center won't usually be exactly on a pixel. The symmetry would then move each pixel
to a place between pixels, so we move the whole grid of pixels by less than a pixel,
until the center is on a pixel or on a corner between pixels. This is the *grid shift*.
Half turns also work if the center is in the middle of an edge.

The symmetry is only approximate, and depends on the distance from the center. So we
divide the view into 18 rings, and test points in each of them, to find whether a
quarter turn or a half turn is accurate to within 0.1 pixels everywhere in the ring.

Each group of 2 or 4 pixels is then calculated once. The slope also needs to be rotated.

Finding the symmetry takes time, so this isn't always faster. See
[performance](performance.md#symmetry).
