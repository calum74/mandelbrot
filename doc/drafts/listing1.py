import matplotlib.pyplot as plt

def mandelbrot(c, max_iter=100):
    z = 0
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
