import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "strut_engine"), str(ROOT / "scripts")]
from gen import build_blockmesh, engine_geometry
from ignition_time import detailed, ignition_delay, one_step

INK, BLUE, COPPER, GREY, WASH = "#1B2530", "#1B5E9B", "#C4561B", "#8A949D", "#EAF0F5"
plt.rcParams.update({"font.family": ["Fira Sans", "DejaVu Sans"], "font.size": 11, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GREY,
                     "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8, "svg.fonttype": "none"})
ENGINES = [("Scramjet, Mach 5 at 25 km", "scram", 5.0), ("Ramjet, Mach 4 at 15 km", "ram", 4.0), ("Ramjet, Mach 2 at 15 km", "ram", 2.0)]


def shapes(out):
    fig, axes = plt.subplots(3, 1, figsize=(10, 7.4))
    for ax, (title, kind, mach) in zip(axes, ENGINES):
        g = engine_geometry(kind, mach, 1.0)
        points, blocks, patches, info = build_blockmesh(kind, mach, 1.0, g, 0.5)
        for q in blocks:
            ax.fill(*np.array([points[i] for i in q[:4]]).T, color=WASH, lw=0)
        for name in ("wall", "strut", "base"):
            for a, b in patches[name]:
                ax.plot(*np.array([points[a], points[b]]).T, color=INK, lw=2.2, solid_capstyle="round")
        for (x, y), a in zip(g["corners"], g["alphas"]):
            ax.plot([x, g["xL"]], [y, g["yL"]], color=BLUE, lw=1.1, ls=(0, (5, 3)))
        for a, b in patches["fuel"]:
            x, y = np.array([points[a], points[b]]).T
            ax.plot(x, y, color=COPPER, lw=3)
            ax.annotate("fuel", (x[0], y.mean()), (x[0] + 0.07, y.mean()), color=COPPER, fontsize=10, va="center", arrowprops=dict(arrowstyle="<-", color=COPPER, lw=1.2, shrinkA=1, shrinkB=2))
        ax.text(0, 0.40, title, fontsize=12.5, fontweight="medium")
        end = info["xe"]
        ax.text(end, 0.40, f"{end:.2f} m long, {1000 * g['h_lip']:.0f} mm duct", ha="right", fontsize=11, color="#5B6670")
        ax.plot(g["xL"], g["yL"], "o", color=BLUE, ms=5)
        ax.text(g["xL"], g["yL"] + 0.018, "cowl lip", ha="center", fontsize=10, color=BLUE)
        ax.set_xlim(-0.02, 2.2); ax.set_ylim(-0.02, 0.44); ax.set_aspect("equal"); ax.axis("off")
    axes[-1].plot([1.7, 2.2], [0.05, 0.05], color=INK, lw=1.5); axes[-1].text(1.95, 0.065, "0.5 m", ha="center", fontsize=10)
    fig.tight_layout(h_pad=0.3)
    for name in out:
        fig.savefig(name, dpi=170, bbox_inches="tight", facecolor="white")


def ignition(out):
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    T = np.arange(900, 1701, 25)
    for gas, color, label, at in ((one_step(), COPPER, "one-step reaction used here", (1305, 0.092)), (detailed(), BLUE, "detailed mechanism", (1035, 0.048))):
        t = np.array([1e6 * ignition_delay(gas, float(x)) for x in T])
        ok = np.isfinite(t) & (t < 3000)
        ax.semilogy(T[ok], t[ok], color=color, lw=2.2)
        ax.text(at[0], 1000 * at[1], label, color=color, fontsize=11)
    for t, label in ((0.030 / 1300 * 1e6, "full size: 23 µs in the hot zone"), (0.0075 / 1300 * 1e6, "quarter size: 6 µs in the hot zone")):
        ax.axhline(t, color=INK, lw=1, ls=(0, (5, 3)))
        ax.text(905, t * 1.08, label, fontsize=10.5)
    ax.axvline(1600, color=GREY, lw=0.8); ax.text(1606, 1900, "hot zone\n1600 K", fontsize=10, color="#5B6670", va="top")
    ax.set_xlim(900, 1700); ax.set_ylim(4, 3000); ax.set_yticks([10, 100, 1000]); ax.set_yticklabels(["10", "100", "1000"])
    ax.set_xlabel("Temperature (K)"); ax.set_ylabel("Time until ignition (µs)")
    ax.grid(axis="y", color="#E3E7EA", lw=0.8); ax.set_axisbelow(True)
    fig.tight_layout()
    for name in out:
        fig.savefig(name, dpi=170, facecolor="white")


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "images"
    kind = sys.argv[2] if len(sys.argv) > 2 else "png"
    shapes([folder / f"engine_shapes.{kind}"])
    ignition([folder / f"ignition_time.{kind}"])
