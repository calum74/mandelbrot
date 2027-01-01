# Bilinear approximation

*Bilinear approximation* (BLA) replaces many iterations by a single step. It makes
deep views many times faster. The [references](references.md#bilinear-approximation-bla) say where it comes from.
This page uses the [notation](theory.md#notation) of the theory page.

**Code:** [bilinear_table.hpp](../include/bilinear_table.hpp), and
`perturbation_orbit::skip()` in [orbit.hpp](../include/orbit.hpp).

## The idea

Perturbation calculates

$$
\varepsilon \leftarrow N z_j^{N-1} \varepsilon + \binom{N}{2} z_j^{N-2} \varepsilon^2 + \dots + \varepsilon^N + \delta
$$

While $\varepsilon$ is much smaller than $z_j$, only the first term and $\delta$
matter. This leaves a function that's linear in both $\varepsilon$ and $\delta$.
Applying one linear function after another gives another linear function, so $l$
iterations can be combined into one step

$$
\varepsilon \leftarrow A\varepsilon + B\delta, \qquad n \leftarrow n + l, \qquad j \leftarrow j + l \tag{1}
$$

$A$ and $B$ only depend on the reference orbit, so are calculated once per image.

## Steps

Each step has two limits, $e$ and $b$. It can be used if

$$
|\varepsilon| \le e, \qquad |\delta| \le b, \qquad n + l \le M \tag{2}
$$

A single iteration from $z_j$ has

$$
A = Nz_j^{N-1}, \qquad B = 1, \qquad e = \frac{\tau|z_j|}{N-1}, \qquad b = \infty \tag{3}
$$

where $\tau = 2^{-40}$ is the *tolerance*. A step $(A_1, B_1, e_1, b_1)$ followed by
$(A_2, B_2, e_2, b_2)$ is a step with

$$
A = A_2A_1, \qquad B = A_2B_1 + B_2, \qquad e = \min\left(e_1, \frac{e_2}{|A_1|}\right), \qquad b = \min\left(b_1, b_2, \frac{e_2}{|B_1|}\right) \tag{4}
$$

Keeping separate limits for $\varepsilon$ and $\delta$ means that the table doesn't
depend on the size of the view, so it can be used again after zooming in.

## The table

The shortest steps have 4 iterations, starting at $j = 1, 5, 9, \dots$. They are made by
appending one iteration at a time. ($j = 0$ isn't possible, because $z_0 = 0$ so
$e = 0$.) Each level of the table joins pairs of neighbouring steps from the level
before, so has steps of $l = 4 \cdot 2^i$ iterations, starting at
$j = 1, 1 + l, 1 + 2l, \dots$. Steps never go beyond $z_L$. A step whose
coefficients would overflow or underflow is never used.

At each iteration, we use the longest step that starts at $j$ and satisfies (2). If
there isn't one, we use an ordinary iteration. Rebasing is checked after every step.

### Long steps

Near a minibrot, the reference orbit passes extremely close to 0. Steps can't cross
these iterations, because $e$ is tiny there. They divide the orbit into long pieces
that don't start at a multiple of a power of 2, so each piece needs many small
steps. The table therefore also has *long steps*, of any length, which start
immediately after the closest approaches to 0. Most views don't have any. See
[Performance](performance.md#long-steps) for the effect.

### Extended exponents

The table contains `double`s even if $\varepsilon$ is too small for a `double`. This
works because each step can multiply $\varepsilon$ by up to about $10^{300}$, so a
few steps are enough to bring it into range.

## Accuracy

**Theorem 1.** Suppose that a step from the levels of the table satisfies (2), and
that $\tau\log_2 l \le 1$. Then (1) is the same as performing $l$ iterations of
perturbation, except that each iteration omits terms with a total size of at most
$\tau\log_2 l$ relative to its linear term $Nz_j^{N-1}\varepsilon$. Also, the point
doesn't escape before the last of these iterations.

*Proof.* Let $x_0 = \varepsilon$, and let $x_{i+1} = Nz_{j+i}^{N-1}x_i + \delta$ be
the linear part of each iteration. By (2), $|x_0| \le e$ and $|\delta| \le b$.

*(i) The steps are correct.* $x_l = Ax_0 + B\delta$ is true for a single iteration.
If it's true for two steps, then the result of both is
$A_2(A_1x_0 + B_1\delta) + B_2\delta$, which is (4).

*(ii) The distance stays small.* Let $\hat{e}_i = \tau|z_{j+i}|/(N-1)$ be the limit
for iteration $i$ by itself, and let $x_i = A^{(i)}x_0 + B^{(i)}\delta$, where
$0 \le i < l$. We show by induction that

$$
|A^{(i)}|e \le \hat{e}_i, \qquad |B^{(i)}|b \le \kappa \hat{e}_i
$$

where $\kappa = 0$ for a single iteration, and $\kappa = \max(\kappa_1, 1 + \kappa_2)$
for a step made from two others. For a single iteration, $A^{(0)} = 1$,
$B^{(0)} = 0$ and $e = \hat{e}_0$. (Here $0 \cdot \infty$ means 0, because
$B^{(0)}\delta = 0$.) For two steps, the iterations of the first one still satisfy
this, because $e \le e_1$ and $b \le b_1$. Iteration $i$ of the second has the
coefficients $A_2^{(i)}A_1$ and $A_2^{(i)}B_1 + B_2^{(i)}$. Using (4),

$$
|A_2^{(i)}||A_1|e \le |A_2^{(i)}|e_2 \le \hat{e}
$$

$$
|A_2^{(i)}||B_1|b + |B_2^{(i)}|b \le |A_2^{(i)}|e_2 + |B_2^{(i)}|b_2 \le (1 + \kappa_2)\hat{e}
$$

where $\hat{e}$ is the limit for that iteration.

Appending single iterations gives $\kappa = 1$ when $l = 4$, and each level of the
table adds 1. So $1 + \kappa = \log_2 l$, and
$|x_i| \le |A^{(i)}|e + |B^{(i)}|b \le \hat{e}_i\log_2 l$.

*(iii) The omitted terms are small.* Let $y = (N-1)|x_i|/|z_{j+i}|$, so
$y \le \tau\log_2 l \le 1$. Relative to the linear term, the omitted terms are at
most

$$
\sum_{m=2}^N \frac{1}{N}\binom{N}{m}\left(\frac{y}{N-1}\right)^{m-1} \le \sum_{m=2}^\infty \frac{y^{m-1}}{m!} \le y(e_0 - 2) < y
$$

where $e_0 = 2.718\dots$. This uses
$\frac{1}{N}\binom{N}{m} = \frac{1}{m}\binom{N-1}{m-1} \le \frac{(N-1)^{m-1}}{m!}$,
and $y^{m-1} \le y$.

*(iv) Nothing escapes.* Each iteration starts from a value before the end of the
reference orbit, so $|z_{j+i}| < 2$. Therefore
$|z_{j+i} + x_i| < 2(1 + \tau\log_2 l)$, which is less than $R = 256$. $\square$

The factor $\log_2 l$ is there because (4) allows both $\varepsilon$ and $\delta$ to be
at their limits at the same time. Long steps are made by appending single
iterations, so for them $\kappa = 1$ and the factor is 2.

The theorem bounds the error of each iteration. The error of the final result also
depends on how sensitive the orbit is, which is why the tolerance was
[chosen by measurement](performance.md#the-tolerance-of-bilinear-approximation).
