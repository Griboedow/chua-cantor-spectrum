"""Transverse slices of the two constructions in Section 15.

Sample a finite Hilbert approximation at cell midpoints. The two versions
have exactly the same discrete spectra up to floating point error. Positive
volume concerns the limiting continuous curve only.
"""
import numpy as np


def hilbert_cells(level):
    """Centers visited consecutively by the level-n polygon, in [0,1]^2."""
    if not isinstance(level, int) or level < 0:
        raise ValueError("level must be a nonnegative integer")
    a = np.array([[0.5, 0.5]])
    for _ in range(level):
        x, y = a.T
        a = np.column_stack((np.r_[y, x, x + 1, 2 - y],
                             np.r_[x, y + 1, y + 1, 1 - x])) / 2
    return a


def phase_pair(level=4, third_order=False):
    """Return two N by 2 arrays in (U,V) coordinates for the same r grid."""
    cells = hilbert_cells(level)
    path = np.vstack([cells, cells[::-1]])
    copies = 10 if third_order else 4
    n = 4 * len(path) * copies
    uv = np.zeros((n, 2))
    for j in range(copies):
        t = 2*np.pi*j/copies
        weights = ((np.cos(t), np.cos(3*t)) if third_order
                   else ((-1)**j, (1, 0, -1, 0)[j]))
        start = 4*j*len(path)
        uv[start:start+len(path)] = path * weights
    split = uv.copy()
    split[:, 1] = np.roll(uv[:, 1], 2*len(path))
    return split, uv


def jet_matrix():
    """Map the first coordinate and two time derivatives to (x,y,z)."""
    return np.array([[1., 0, 0], [1.12/1.4, 1/1.4, 0],
                     [-.28/1.4, 2.12/1.4, 1/1.4]])


def normalized_state(a, uv):
    """Equation (15.2) with the common scale divided out, for 0 <= a <= 1."""
    u, v = np.asarray(uv).T
    return np.column_stack([np.sin(a) + u + a*v, np.cos(a) + v,
                            np.full_like(u, -np.sin(a), dtype=float)]) @ jet_matrix().T


def spectra(uv):
    z = np.fft.fft(uv, axis=0)/len(uv)
    return z, z[:, :, None]*z[:, None, :].conj()


if __name__ == "__main__":
    for third_order in (False, True):
        a, b = phase_pair(third_order=third_order)
        fa, pa = spectra(a)
        fb, pb = spectra(b)
        order = 4 if third_order else 3

        def coefficient(z):
            if order == 4:
                return z[1, 0]**3*z[-3, 1]
            return z[1, 1]**2*z[-2, 0]

        print(f"Matched through order {order-1}. "
              f"Max spectral matrix error {np.max(abs(pa-pb)):.3g}.")
        print(f"Order {order} coefficient ratio A/B "
              f"{coefficient(fa)/coefficient(fb):.8f}.")
