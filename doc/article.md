# So you want to view the Mandelbrot set?

The Mandelbrot set is a simple yet beautiful mathematical object, illustrating how even simple mathematical rules can yield infinite complexity. The Mandlebrot set is a view of the complex plane, where each point on the plane represents a complex number composed of a "real" component along the x axis, and its "imaginary" component along the y axis.

To draw the Mandelbrot set, repeatedly move each point $c$ in the plane according to the rule

$$
    z \rightarrow z^2 + c
$$

where $z$ and $c$ are points in the plane. Something strange will happen. The sequence of points $z$, called an "orbit", will jiggle around the origin, and will either "escape" to infinity, or carry on jiggling forever. The reason this happens is because the operation $z^2$ will double the length and angle of the vector $z$, and the $+$ operation will join the vectors like sides of a triangle. Figure 1 shows the visual interpretation of these two complex number operations. Together, these two operations can pull the point $z$ back towards the origin, perhaps an infinite number of times.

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

Firstly you will run out of arithmetic precision at around 1e-14, so the output becomes blocky and pixellated. The `double` datatype only holds 52?? bits of precision, so is actually not precise


Naturally the Mandelbrot set goes much deeper, infinitely deeper, and we want to see it! Secondly, the number of iterations can get very high, which slows things down even more and requires to user to keep on upping the number of iterations.

Numerical precision can be improved using 128-bit floating point values, and then by using a bespoke arbitrary precision fixed point numerical library. But 128-bit numbers only get you so far, and arbitrary-precision numbers no longer benefit from hardware floating point implementations in your CPU/FPU.

*Perturbation theory* is a way to regain precision without using arbitrary fixed point arithmetic at every point. Firstly, a *reference orbit* is calculated at a single point, typically the center of the image. The reference orbit is calculated with a full precision numerical library, but each $z$ value in the orbit can be mapped to a pair of `double`s at a much lower precision. The remaining calculation can be done using `double`s, which is much faster.

Suppose we have computed a reference orbit $z_i \in \Complex$, and we want to compute a new orbit $z'_i$. Let the distance between the two orbits $\delta_i = z'_i - z_i = {z'_{i-1}}^2 + c' - z_{i-1}^2 - c = (z_{i-1} + \delta_{i-1})^2 - z_{i-1}^2 + c' - c = 2z_{i-1}\delta_{i-1} + \delta_{i-1}^2 + \delta$. This gives is a way to calculate $\delta_i$, the distance from the reference orbit, using only the previous distance from the reference orbit, and this keeps the entire calculation on the order of $\delta$ without any large numbers cancelling out (a classic cause of imprecision), and vastly extends the precision of our calculation using machine floating point hardware.

There's a very small detail needed for an implementation, which is that the reference orbit might be shorter than the orbit we need to calculate. In this case, we can actually wrap the reference orbit.

This has now extended our radius down to about 1e-300, but this is still not enough. `double`s contain 10 bits of exponent. To go even deeper, we need to implement a new type of number implemented as a `(double, int)` with an additional 32 bits of exponent. This is a bit of extra bookkeeping per number but can still exploit floating point hardware.

## Series approximation

Unfortunately, perturbation theory does not reduce the number of iterations per pixel, meaning that at high depth, each point is still slow to calculate.

To address this, we can approximate $\delta_i$ using a series of the form $\delta_i \approxeq \Delta_i = A_i\delta + B_i\delta^2 + C_i\delta^3 + ...$. Since $\delta$, our distance to the reference orbit, is extremely small at high zoom levels, $\delta^3$ might become vanishingly small.






, if we compute to 2 terms. Providing that $\delta^2$ remains small relative to $B_i$, higher terms vanish from the equation. This gives us a way approximate the distance $\delta_i$ from the reference orbit at each iteration $i$. All we need to do is to calculate $A_i$ and $B_i$ for each iteration $i$.

Exercise to the reader: Repeat this for three terms, giving an equation for $C_i$.


$$
\Delta_i = A_i\delta + B_i\delta^2 + O(\delta^3)
$$
$$
\Delta_i = 2z_{i-1}\delta_{i-1} + \delta_{i-1}^2 + \delta
$$
$$
         = 2z_{i-1}(A_{i-1}\delta + B_{i-1}\delta) + (A_{i-1}\delta^2 + B_{i-1}\delta)^2 + \delta
$$

$$
         = 2z_{i-1}A_{i-1}\delta^2 + 2z_{i-1}B_{i-1}\delta + B_{i-1}^2\delta^2 + \delta + O(\delta^3)
$$
$$
         = (2z_{i-1}A_{i-1} + B_{i-1})\delta^2 + (2z_{i-1}B_{i-1}+1)\delta + O(\delta^3)
$$

Equating $\Delta$ and $\Delta^2$ terms we get $A_i = 2z_{i-1}A_{i-1} + B_{i-1}, B_i = 2z_{i-1}B_{i-1}+1$. This gives us a method to compute the series $A_i$ and $B_i$ once per image, then use a binary search to determine for which $i$ $|z_i + \Delta_i|>2$. The only snag is that this series does eventually diverge, but it can still be used to skip large numbers of iterations at each pixel.

The idea of Taylor series expansion works for more terms, but we have shown just the first two terms in this example.

## Further speedups

Of course, multiple threads can be used, for example by dividing the image up into N regions, where N is the number of threads to use. Another idea is to compute multiple reference orbits, for example 8 secondary reference orbits, as this makes the above Taylor series more precise. We can also identify the "center" of the image using Newton-Raphson to locate a fixed point, then exploit rotational symmetries in the image as we find them.


## Ergonomics

Fast computation is only half the problem. There will inevitably be images that are going to be very slow to compute even with the above speedups, where we should still aim for a fluid experience.

Computations should be done off the main GUI thread, and should quickly cancel when the user requests an action.

Calculation should be done using a multi-resolution sequence, so the user can see large features first and finer detail last. When zooming in and out, the previous calculation can give an estimate of the value at a pixel, to give us a starting value at each pixel, rather than a blank square.

Smooth rendering is achieved by looking at the *magnitude* of the $z$ value as it escapes its orbit. Shading is achieved by calculating the normal vector of each point on the smooth distance surface, and using the scalar product with an imaginary light source in order to calculate the relative brightness at each point. The output is rendered as a pixmap which gives a high frame rate.

Figure: Shading off and on

Figure: Angle of incidence

When zooming in, we can start calculating the zoomed in view whilst still magnifying the original view, and this gives a smooth transition between the two views. 

Another common difficulty is automatically adjusting the colour gradient and the maximum number of iterations. Without this, the user must continously tweak these parameters to get a decent image.

Both of these can be adapted heuristically by looking at the actual depths in the image. The colour gradient is actually in segments in order to 

Figure: Linear segments


## Mandelbrot API

The Mandelbrot API is a generic C++ template library for the Mandelbrot set, containing these algorithms. Renderers like Mandelbrot-Qt or Mandelbrot-Ansi (a terminal-based renderer) are built on top of this.

Big numbers: Template classes for fixed size fixed-point arithmetic, and extended exponent floating point. A policy-based `mandelbrot::number<int FixedPointBits, int exponentBits>` selects the right numerical type for each resolution.

Perturbation theory:

Taylor expansion:

Orbit management:

Number policies:






The current code is enough to explore the Mandelbrot set up to a radiu

## More fractals

## Going faster

## Shading

## Conclusion

Everybody should . I hope I have shone some light on the brilliant

## About the author

Calum Grant is the author of the open source projects `mandelbrot-qt`, `mandelbrot-ansi` and `mandelbrot`. He received a BA in Computer Science and Mathematics , and a PhD in computer science from and the University of Cambridge.

# Sources

List of fractal viewers

Mandelbrot-Qt https://github.com/calum74/mandelbrot-qt

Listing 1 and 2 generated by Claude Opus 5.6 Medium.

Mandelbrot-ansi generated by Claude Opus 5.6 Medium.

List