"""Generate the manuscript and README figure with python -m scripts.figures."""
from itertools import product
from pathlib import Path
from fractions import Fraction

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.geometry import cylinder, koch, cantor_curve

ROOT = Path(__file__).resolve().parents[1]
INK = "#13344A"
TEAL = "#006F6C"
GOLD = "#CB501F"
mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":10.5, "text.color":INK,
                     "axes.labelcolor":INK, "xtick.color":INK, "ytick.color":INK,
                     "axes.edgecolor":"#9BB3B7", "axes.titleweight":"bold",
                     "axes.spines.right":False, "axes.spines.top":False,
                     "mathtext.fontset":"dejavusans", "axes.titlecolor":INK})


def draw():
    fig = plt.figure(figsize=(11.3, 3.95), facecolor="white")
    a = fig.add_axes([.036, .233, .482, .608])
    b = fig.add_axes([.615, .216, .355, .63])
    fig.text(.037, .913, "A    One exceptional fiber", size=14, weight="bold")
    fig.text(.615, .913, "B    Maximum common dimension", size=14, weight="bold")
    # Gap endpoints up to level 7 are dyadic of order at most 14.
    points = []
    level = 7
    for bits in product([0,1], repeat=level):
        left, right = cylinder(bits)
        points.extend(koch(Fraction(k, 2**14)) for k in
                      range(int(2**14 * left), int(2**14 * right)+1))
    z = np.array(points)
    a.plot(z.real, z.imag, color="#8BBEBB", lw=1.1)
    # Endpoints with address prefix bits at the square positions all zero
    # and tail all zero are actual members of E_phi.
    fiber = []
    for bits in product([0,1], repeat=10):
        if not (bits[0] or bits[3] or bits[8]):
            x = cylinder(bits)[0]
            fiber.append(cantor_curve(x))
    w = np.array(fiber)
    a.scatter(w.real, w.imag, s=6, color=GOLD, linewidths=0, zorder=5)
    a.set_aspect("equal")
    a.set_axis_off()
    a.text(.00, .90, r"$K(E_\varphi)$", color=GOLD, transform=a.transAxes, size=13)
    a.text(.85, .90, r"$K([0,1])$", color=TEAL, transform=a.transAxes, size=13)
    fig.text(.037,.055, "128 marked points on the transverse curve", size=11)
    x = np.linspace(0, 2/3, 800)
    y = 1+1/(2/3+x/2)
    b.set_xlim(-.025,.69)
    b.set_ylim(1.964,2.555)
    b.grid(True, color="#DCE6E7", zorder=-1, lw=.7)
    b.plot(x, y, color=TEAL, lw=2.3)
    b.scatter([0,1/3], [2.5,2.2], s=40, zorder=5, color=GOLD)
    b.scatter([2/3],[2],s=40, zorder=5, facecolor="white",edgecolor=TEAL,linewidth=1.7)
    b.text(.035,2.492, r"$5/2$", color=GOLD, fontsize=11)
    b.text(.354,2.218, r"$11/5$", color=GOLD, fontsize=11)
    b.text(.346,2.443, r"$1+(2/3+d/2)^{-1}$", fontsize=12)
    b.set_xticks([0,1/3,2/3],["0","1/3","2/3"])
    b.set_yticks([2,2.2,2.5],["2","2.2","2.5"])
    b.set_ylabel("Response dimension", labelpad=5)
    b.set_xlabel(r"Dimension $d$ of the slope set", labelpad=5)
    path = ROOT / "figures" / "spectrum.png"
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=185)
    plt.close(fig)


if __name__ == "__main__":
    draw()
