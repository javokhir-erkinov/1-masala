import numpy as np


class Grid:
    """Rectangular (tensor-product) grid: spacings dx[i] along x and dy[j] along y.
    Arrays are stored with shape (ny, nx)."""

    def __init__(s, dx, dy, x0=0.0, y0=0.0):
        s.dx = np.asarray(dx, float)
        s.dy = np.asarray(dy, float)
        s.nx, s.ny = len(s.dx), len(s.dy)
        s.xc = x0 + np.cumsum(s.dx) - s.dx / 2
        s.yc = y0 + np.cumsum(s.dy) - s.dy / 2
        s.A = np.outer(s.dy, s.dx)          # cell area
        s.nc = s.nx * s.ny

    @staticmethod
    def telescopic(L, d0, q):
        """Central cell d0, spacings growing by factor q on both sides;
        the distance from the centre to the edge is at least L."""
        h, x, d = [], d0 / 2, d0
        while x < L:
            d *= q
            h.append(d)
            x += d
        h = np.array(h)
        return np.concatenate([h[::-1], [d0], h])

    def nearest_cell(s, x, y):
        return int(np.argmin(abs(s.yc - y))), int(np.argmin(abs(s.xc - x)))
