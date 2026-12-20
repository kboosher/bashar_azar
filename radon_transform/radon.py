import numpy as np
from matplotlib import pyplot as plt

M = 50
N = 3*M
K = 25
L = 2*np.pi*K
d = np.pi/L            # = 1/(2K)
t_grid = np.arange(-M, M+1)*d

def char(x, y, a, b, R):
    return (((x-a)**2 + (y-b)**2) < R**2).astype(float)

def f(x, y):
    return char(x, y, 0, 0, 1/8) - 0.5*char(x, y, 1/8, 0, 3/8)

# ---------------- Radon transform (vectorized over detector index) ----------------
def radon(func, ns=2001):
    rad_data = np.zeros((2*M+1, N))
    s = np.linspace(-1, 1, ns)
    t = t_grid[:, None]                       # (2M+1, 1)
    for k in range(N):
        th = k*np.pi/N
        x = t*np.cos(th) - s*np.sin(th)       # (2M+1, ns)
        y = t*np.sin(th) + s*np.cos(th)
        rad_data[:, k] = np.trapezoid(func(x, y), s, axis=1)
    return rad_data

# ---------------- Filters ----------------
def window(s):
    return (np.abs(s) <= L).astype(float)

def F_L(s, name="gaussian"):
    if name == "shepp-logan":
        return 2*L/np.pi*np.abs(np.sin(np.pi*s/(2*L)))*window(s)
    elif name == "cosine":
        return np.abs(s)*np.cos(np.pi*s/(2*L))*window(s)
    elif name == "gaussian":
        return np.abs(s)*np.exp(-(np.pi*s/L)**2)*window(s)
    raise ValueError("Unknown filter")

# ---------------- Discrete convolution ----------------
def FBP(rad_data, filt):
    Nk = 4*M + 1
    omega = 2*np.pi*np.fft.fftfreq(Nk, d)
    # k(n d) = ifft[n]/d, and the quadrature weight d cancels the 1/d
    kernel = np.fft.fftshift(np.fft.ifft(filt(omega))).real   # lag n at index n+2M
    h = np.zeros((2*M+1, N))
    for k in range(N):
        h[:, k] = np.convolve(rad_data[:, k], kernel, mode='valid')
    return h

# ---------------- Discrete back projection ----------------
def DBP(h, X, Y):
    out = np.zeros_like(X)
    for k in range(N):
        th = k*np.pi/N
        t = X*np.cos(th) + Y*np.sin(th)
        out += np.interp(t, t_grid, h[:, k], left=0.0, right=0.0)
    return out/(2*N)

# ---------------- Run ----------------
x = np.linspace(-0.5, 0.6, 256)
y = np.linspace(-0.5, 0.5, 256)
X, Y = np.meshgrid(x, y)

rad_data = radon(f)
h = FBP(rad_data, F_L)
f_FBP = DBP(h, X, Y)          # physical grid, same as the plot grid

fig, ax = plt.subplots(1, 2, figsize=(12, 5))
for a, Z, title in zip(ax, [f(X, Y), f_FBP], ["Phantom", "FBP reconstruction"]):
    im = a.imshow(Z, extent=[x[0], x[-1], y[0], y[-1]], origin='lower',
                  cmap='coolwarm', vmin=-0.5, vmax=0.5)
    a.set_title(title); a.set_xlabel('x'); a.set_ylabel('y')
    fig.colorbar(im, ax=a)
plt.show()