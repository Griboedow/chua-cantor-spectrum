"""Reproduce the finite-scale box counts in the paper's Example 3 audit.

Run from the repository root with python -m src.audit > data/example3.csv.
This samples the stationary response on a phase grid. The fitted slopes are
finite-scale statistics independent of the proof of dimension.
"""

import argparse
import csv
import sys

import numpy as np


B = np.array([[-1.12, 1.4, 0.0], [1.0, -1.0, 1.0], [0.0, -2.2, -4.8]])
PHI = (1 + np.sqrt(5)) / 2
LEVELS = np.arange(10, 15)
SCALES = 2.0 ** (LEVELS / 2)
OFFSETS = (0.0, 0.5)


def response_blocks(n, modes, block_rows=64):
    """Yield unscaled U(a,b) with shape (rows, n, 3) on the uniform phase grid."""
    if min(n, modes, block_rows) < 1:
        raise ValueError("n, modes and block_rows must be positive")
    angles = 2 * np.pi * np.arange(n) / n
    identity = np.eye(3)

    def transfer(omega, column):
        return np.linalg.solve(1j * omega * identity - B, identity[:, column])

    def phase(m):
        # Reduce the exponent on the grid only. The physical frequency in
        # the resolvent remains unreduced, including its sign.
        return np.exp(1j * (m % n) * angles)[:, None]

    fundamental = phase(1)
    a_only = np.zeros((n, 3))
    b_only = (fundamental * transfer(PHI, 1)).real / 25
    mixed = np.zeros((n, 3), complex)
    for k in range(1, modes + 1):
        m = 10**k
        c = m ** (-2 / 3) / 7
        a_only += c * (phase(m) * transfer(m, 1)).real
        # sin(a) cos(m b) = (sin(a+m b) + sin(a-m b)) / 2.
        for sign in (-1, 1):
            mixed += 0.5 * c * phase(sign * m) * transfer(1 + sign * m * PHI, 2)

    for start in range(0, n, block_rows):
        rows = slice(start, start + block_rows)
        yield (a_only[rows, None, :] + b_only[None, :, :]
               + (fundamental[rows, None, :] * mixed[None, :, :]).imag)


def box_counts(n, modes):
    """Count occupied cubes at the five published scales for each grid offset."""
    cells = [[set() for _ in LEVELS] for _ in OFFSETS]
    for block in response_blocks(n, modes):
        points = 25 * block.reshape(-1, 3)
        # On [-512, 511]^3 an integer triple has a unique base-1024 code.
        if not np.max(np.abs(points)) * SCALES[-1] < 511:
            raise ArithmeticError("cell coordinate outside encoding range")
        for k, scale in enumerate(SCALES):
            scaled = points * scale
            for offset, row in zip(OFFSETS, cells):
                x, y, z = np.floor(scaled + offset).astype(np.int64).T
                codes = (x * 1024 + y) * 1024 + z
                row[k].update(np.unique(codes).tolist())
    return [[len(bins) for bins in row] for row in cells]


def write_table(stream, n=3011, modes=10):
    """Write counts and ordinary least-squares slopes with a free intercept."""
    counts = box_counts(n, modes)
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["n", "modes", "offset", *(f"N_{k}" for k in LEVELS), "slope"])
    for offset, row in zip(OFFSETS, counts):
        slope = np.polyfit(np.log(SCALES), np.log(row), 1)[0]
        writer.writerow([n, modes, offset, *row, f"{slope:.7f}"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=3011, help="phase samples per axis")
    parser.add_argument("--modes", type=int, default=10, help="Weierstrass terms per series")
    options = parser.parse_args()
    if min(options.n, options.modes) < 1:
        parser.error("--n and --modes must be positive")
    write_table(sys.stdout, options.n, options.modes)
